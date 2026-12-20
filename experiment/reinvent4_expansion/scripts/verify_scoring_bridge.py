"""Verify exact numerical parity and latency of the BACE1 GNN + ADMET-AI GPU scoring bridge.

Compares live ExternalProcess bridge outputs (score_bridge_client.py -> bace_gnn_daemon + admet_gpu_daemon)
against original offline predictions for all 185 Option C final candidates, plus invalid-SMILES safety checks.
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
EXP = ROOT / "experiment"
REINV_DIR = EXP / "reinvent4_expansion"
SCRIPTS = REINV_DIR / "scripts"
MANIFESTS = REINV_DIR / "manifests"
FINAL_185 = EXP / "final_candidates_optionC" / "final_candidates_optionC_185.tsv"

BACE_PY = ROOT / "bace-env" / "Scripts" / "python.exe"
ADMET_PY = ROOT / "admet-gpu-env" / "Scripts" / "python.exe"
CLIENT_PY = SCRIPTS / "score_bridge_client.py"


def wait_health(url: str, timeout_s: float = 120.0) -> dict:
    t0 = time.perf_counter()
    last_err = None
    while time.perf_counter() - t0 < timeout_s:
        try:
            with urllib.request.urlopen(url, timeout=3.0) as r:
                return json.loads(r.read().decode("utf-8"))
        except Exception as e:
            last_err = e
            time.sleep(0.5)
    raise RuntimeError(f"Timed out waiting for {url}: {last_err}")


def query_nvidia_vram_mib() -> int | None:
    try:
        out = subprocess.check_output(
            ["nvidia-smi", "--query-gpu=memory.used", "--format=csv,noheader,nounits"],
            text=True,
        ).strip()
        return int(out.splitlines()[0].strip())
    except Exception:
        return None


def run_client(smiles: list[str]) -> tuple[dict, float]:
    t0 = time.perf_counter()
    res = subprocess.run(
        [str(ADMET_PY), str(CLIENT_PY)],
        input="\n".join(smiles),
        capture_output=True,
        text=True,
        check=True,
    )
    dt = time.perf_counter() - t0
    return json.loads(res.stdout)["payload"], dt


def main() -> None:
    MANIFESTS.mkdir(parents=True, exist_ok=True)
    vram_before = query_nvidia_vram_mib()

    print("[1/4] Starting bace_gnn_daemon (bace-env) and admet_gpu_daemon (admet-gpu-env)...", flush=True)
    p_bace = subprocess.Popen(
        [str(BACE_PY), str(SCRIPTS / "bace_gnn_daemon.py"), "--port", "18101"],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    p_admet = subprocess.Popen(
        [str(ADMET_PY), str(SCRIPTS / "admet_gpu_daemon.py"), "--port", "18102"],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )

    try:
        h_bace = wait_health("http://127.0.0.1:18101/health")
        h_admet = wait_health("http://127.0.0.1:18102/health")
        vram_loaded = query_nvidia_vram_mib()
        print(f"  -> BACE daemon ready ({h_bace['load_seconds']}s), ADMET daemon ready ({h_admet['load_seconds']}s), VRAM={vram_loaded} MiB")

        df185 = pd.read_csv(FINAL_185, sep="\t")
        smiles185 = df185["canonical_smiles"].tolist()

        # Warmup call (16 mols)
        _, dt_warm = run_client(smiles185[:16])

        print("[2/4] Benchmarking ExternalProcess bridge on 64, 128, and all 185 Option C seeds...", flush=True)
        _, dt_64 = run_client(smiles185[:64])
        _, dt_128 = run_client(smiles185[:128])
        payload185, dt_185 = run_client(smiles185)
        vram_peak = query_nvidia_vram_mib()

        print("[3/4] Comparing live bridge scores vs original offline predictions (n=185)...", flush=True)
        compare_cols = [
            ("gcn_sigmoid_score", "gcn_sigmoid_score"),
            ("gat_sigmoid_score", "gat_sigmoid_score"),
            ("attentivefp_sigmoid_score", "attentivefp_sigmoid_score"),
            ("BBB_Martins", "BBB_Martins"),
            ("AMES", "AMES"),
            ("hERG", "hERG"),
            ("Solubility_AqSolDB", "Solubility_AqSolDB"),
            ("Caco2_Wang", "Caco2_Wang"),
            ("PAINS_alert", "PAINS_alert"),
            ("BRENK_alert", "BRENK_alert"),
            ("NIH_alert", "NIH_alert"),
        ]
        parity = {}
        all_ok = True
        for key_live, col_ref in compare_cols:
            live = np.asarray(payload185[key_live], dtype=np.float64)
            ref = np.asarray(df185[col_ref].values, dtype=np.float64)
            max_abs = float(np.max(np.abs(live - ref)))
            mean_abs = float(np.mean(np.abs(live - ref)))
            tol = 1e-4
            ok = bool(max_abs < tol)
            all_ok = bool(all_ok and ok)
            parity[key_live] = {
                "max_abs_diff": max_abs,
                "mean_abs_diff": mean_abs,
                "pass_tol_1e4": ok,
            }
            print(f"  {key_live:28s}: max_abs_diff={max_abs:.2e} | mean_abs_diff={mean_abs:.2e} | OK={ok}")

        # Exact vote parity
        live_votes = np.round(np.asarray(payload185["bace_vote_frac"]) * 3.0).astype(int)
        ref_votes = df185["positive_model_votes"].astype(int).values
        vote_exact_matches = int(np.sum(live_votes == ref_votes))
        print(f"  {'positive_model_votes':28s}: exact_match={vote_exact_matches}/185")
        if vote_exact_matches != len(df185):
            all_ok = False

        print("[4/4] Testing invalid/empty SMILES fault tolerance...", flush=True)
        test_mixed = [smiles185[0], "INVALID_SMILES(((", "", "C1CCC", smiles185[1]]
        mix_payload, dt_mix = run_client(test_mixed)
        mixed_ok = bool(
            len(mix_payload["BBB_Martins"]) == 5
            and mix_payload["BBB_Martins"][1] == 0.0
            and mix_payload["BBB_Martins"][2] == 0.0
            and mix_payload["AMES"][1] == 1.0
            and mix_payload["hERG"][2] == 1.0
            and abs(mix_payload["BBB_Martins"][0] - df185["BBB_Martins"].iloc[0]) < 1e-4
            and abs(mix_payload["BBB_Martins"][4] - df185["BBB_Martins"].iloc[1]) < 1e-4
        )
        print(f"  -> Mixed invalid-SMILES handling OK={mixed_ok} (elapsed={dt_mix:.3f}s)")
        all_ok = bool(all_ok and mixed_ok)

        report = {
            "verified_utc": datetime.now(timezone.utc).isoformat(),
            "all_checks_passed": all_ok,
            "bace_daemon_health": h_bace,
            "admet_daemon_health": h_admet,
            "latency_seconds": {
                "warmup_16": round(dt_warm, 3),
                "batch_64": round(dt_64, 3),
                "batch_128": round(dt_128, 3),
                "batch_185": round(dt_185, 3),
                "mixed_invalid_5": round(dt_mix, 3),
            },
            "gpu_vram_mib": {
                "before_daemons": vram_before,
                "after_daemons_loaded": vram_loaded,
                "after_inference": vram_peak,
            },
            "parity_vs_offline_185": parity,
            "positive_model_votes_exact_match": f"{vote_exact_matches}/185",
            "invalid_smiles_fault_tolerance_ok": mixed_ok,
        }
        out = MANIFESTS / "scoring_bridge_verification.json"
        out.write_text(json.dumps(report, indent=2), encoding="utf-8")
        print(f"[DONE] Scoring bridge verification saved to {out} (ALL_OK={all_ok})")
        if not all_ok:
            sys.exit(1)
    finally:
        p_bace.terminate()
        p_admet.terminate()
        p_bace.wait(timeout=10)
        p_admet.wait(timeout=10)


if __name__ == "__main__":
    main()
