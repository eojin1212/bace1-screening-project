"""Run reproducible small-scale pilots for Track A, Track B, and Track C (Track D excluded),
with live RTX 4060 GPU telemetry, 4-tier ChEMBL 37 novelty audit, exact original BACE1/ADMET
threshold evaluation, Applicability Domain (AD) analysis, and full-scale time projection.

Strictly read-only on all original research results. Does NOT run full RL generation.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import pickle
import platform
import subprocess
import sys
import threading
import time
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDConfig, rdBase
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold

sys.path.append(os.path.join(RDConfig.RDContribDir, "SA_Score"))
import sascorer  # type: ignore

rdBase.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[3]
EXP = ROOT / "experiment"
REINV_DIR = EXP / "reinvent4_expansion"
SCRIPTS = REINV_DIR / "scripts"
PRIORS = REINV_DIR / "priors"
INPUTS = REINV_DIR / "inputs"
CONFIGS = REINV_DIR / "configs" / "pilots"
RUNS = REINV_DIR / "runs" / "pilots"
MANIFESTS = REINV_DIR / "manifests"
EVAL_DIR = REINV_DIR / "evaluation"
FIG_DIR = REINV_DIR / "figures"

REINV_GPU_PY = ROOT / "reinvent4-gpu-env" / "Scripts" / "python.exe"
REINV_GPU_EXE = ROOT / "reinvent4-gpu-env" / "Scripts" / "reinvent.exe"
BACE_PY = ROOT / "bace-env" / "Scripts" / "python.exe"
ADMET_PY = ROOT / "admet-gpu-env" / "Scripts" / "python.exe"
BRIDGE_CLIENT = SCRIPTS / "score_bridge_client.py"

BACE_VAL_JSON = EXP / "chembl_bace_external_validation_summary.json"
ADMET_TIER_JSON = EXP / "bace_admet_tier_selection_summary.json"
FINAL_185 = EXP / "final_candidates_optionC" / "final_candidates_optionC_185.tsv"
CNS_STATS_TSV = EXP / "admet_52_distribution_analysis" / "admet_52_filtering_shifts_and_boundaries.tsv"

PILOT_SEEDS = {
    "trackA1_m2m_scaffold": 20261214,
    "trackA2_m2m_scafgen": 20261215,
    "trackB1_m2m_mmp": 20261216,
    "trackB2_m2m_medsim": 20261217,
    "trackC_tl": 20261218,
    "trackC_rl": 20261219,
}


def posix(p: Path) -> str:
    return str(p.resolve()).replace("\\", "/")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for blk in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(blk)
    return h.hexdigest()


def digest16(s: str) -> bytes:
    return hashlib.blake2b(s.encode("utf-8"), digest_size=16).digest()


def wait_health(url: str, timeout_s: float = 120.0) -> dict:
    t0 = time.perf_counter()
    last = None
    while time.perf_counter() - t0 < timeout_s:
        try:
            with urllib.request.urlopen(url, timeout=3.0) as r:
                return json.loads(r.read().decode("utf-8"))
        except Exception as e:
            last = e
            time.sleep(0.5)
    raise RuntimeError(f"Timeout waiting for {url}: {last}")


def post_json(url: str, payload: dict, timeout: float = 300.0) -> dict:
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        url, data=data, headers={"Content-Type": "application/json"}, method="POST"
    )
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))


class GPUMonitor:
    def __init__(self, interval: float = 1.0) -> None:
        self.interval = interval
        self.stop_event = threading.Event()
        self.vram_samples: list[int] = []
        self.util_samples: list[int] = []
        self.thread: threading.Thread | None = None

    def _loop(self) -> None:
        while not self.stop_event.is_set():
            try:
                out = subprocess.check_output(
                    [
                        "nvidia-smi",
                        "--query-gpu=memory.used,utilization.gpu",
                        "--format=csv,noheader,nounits",
                    ],
                    text=True,
                ).strip()
                parts = [p.strip() for p in out.splitlines()[0].split(",")]
                self.vram_samples.append(int(parts[0]))
                self.util_samples.append(int(parts[1]))
            except Exception:
                pass
            self.stop_event.wait(self.interval)

    def start(self) -> None:
        self.vram_samples.clear()
        self.util_samples.clear()
        self.stop_event.clear()
        self.thread = threading.Thread(target=self._loop, daemon=True)
        self.thread.start()

    def stop(self) -> dict:
        self.stop_event.set()
        if self.thread is not None:
            self.thread.join(timeout=3.0)
        if not self.vram_samples:
            return {"samples": 0, "peak_vram_mib": None, "mean_vram_mib": None, "peak_gpu_util_pct": None, "mean_gpu_util_pct": None}
        return {
            "samples": len(self.vram_samples),
            "peak_vram_mib": int(max(self.vram_samples)),
            "mean_vram_mib": round(float(np.mean(self.vram_samples)), 1),
            "peak_gpu_util_pct": int(max(self.util_samples)),
            "mean_gpu_util_pct": round(float(np.mean(self.util_samples)), 1),
        }


def load_exact_original_thresholds() -> dict:
    bace_val = json.loads(BACE_VAL_JSON.read_text(encoding="utf-8"))
    admet_tier = json.loads(ADMET_TIER_JSON.read_text(encoding="utf-8"))
    return {
        "bace_youden_exact": {
            k: float(bace_val["scaffold_holdout"]["results"][k]["calibration_youden_threshold_sigmoid_score"])
            for k in ("gcn", "gat", "attentivefp")
        },
        "admet_mandatory": admet_tier["criteria_final"]["mandatory_all_qualified"],
        "admet_tier1": admet_tier["criteria_final"]["tier1_additional_criteria"],
    }


def save_env_and_seed_manifest(thresholds: dict) -> None:
    MANIFESTS.mkdir(parents=True, exist_ok=True)
    for label, py in [
        ("reinvent4_gpu", REINV_GPU_PY),
        ("bace", BACE_PY),
        ("admet_gpu", ADMET_PY),
    ]:
        out = subprocess.check_output([str(py), "-m", "pip", "freeze"], text=True)
        (MANIFESTS / f"freeze_{label}.txt").write_text(out, encoding="utf-8")

    bace_ckpts = {
        k: sha256_file(ROOT / "models" / "bace" / f"{k}_canonical_bace.pth")
        for k in ("gcn", "gat", "attentivefp")
    }
    priors_manifest = json.loads((MANIFESTS / "priors_sha256_manifest.json").read_text(encoding="utf-8"))

    reinv_ver = subprocess.check_output(
        [
            str(REINV_GPU_PY),
            "-c",
            "import sys, torch, rdkit, reinvent; import json; "
            "print(json.dumps({'python': sys.version.split()[0], 'torch': torch.__version__, "
            "'cuda': torch.cuda.is_available(), 'gpu': torch.cuda.get_device_name(0), "
            "'rdkit': rdkit.__version__, 'reinvent': reinvent.__version__}))",
        ],
        text=True,
    ).strip()

    manifest = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "os": platform.platform(),
        "reinvent4_gpu_env": json.loads(reinv_ver),
        "pilot_seeds": PILOT_SEEDS,
        "exact_original_thresholds": thresholds,
        "bace_checkpoint_sha256": bace_ckpts,
        "priors_manifest": priors_manifest,
        "original_data_modified": False,
        "full_rl_executed": False,
    }
    (MANIFESTS / "env_and_seeds_manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8"
    )


def build_scoring_block_toml() -> str:
    py_exe = posix(REINV_GPU_PY)
    client_py = posix(BRIDGE_CLIENT)
    return f"""[stage.scoring]
type = "geometric_mean"
parallel = 1

[[stage.scoring.component]]
[stage.scoring.component.ExternalProcess]

[[stage.scoring.component.ExternalProcess.endpoint]]
name = "BACE1_Mean_Sigmoid"
weight = 2.0
params.executable = "{py_exe}"
params.args = "{client_py}"
params.property = "bace_mean_sigmoid"
transform.type = "sigmoid"
transform.low = 0.20
transform.high = 0.65
transform.k = 0.40

[[stage.scoring.component.ExternalProcess.endpoint]]
name = "BACE1_Vote_Frac"
weight = 1.5
params.executable = "{py_exe}"
params.args = "{client_py}"
params.property = "bace_vote_frac"
transform.type = "sigmoid"
transform.low = 0.30
transform.high = 0.95
transform.k = 0.40

[[stage.scoring.component.ExternalProcess.endpoint]]
name = "BBB_Martins"
weight = 1.5
params.executable = "{py_exe}"
params.args = "{client_py}"
params.property = "BBB_Martins"
transform.type = "sigmoid"
transform.low = 0.55
transform.high = 0.85
transform.k = 0.40

[[stage.scoring.component.ExternalProcess.endpoint]]
name = "AMES"
weight = 1.2
params.executable = "{py_exe}"
params.args = "{client_py}"
params.property = "AMES"
transform.type = "reverse_sigmoid"
transform.low = 0.20
transform.high = 0.52
transform.k = 0.40

[[stage.scoring.component.ExternalProcess.endpoint]]
name = "hERG"
weight = 1.2
params.executable = "{py_exe}"
params.args = "{client_py}"
params.property = "hERG"
transform.type = "reverse_sigmoid"
transform.low = 0.35
transform.high = 0.75
transform.k = 0.40

[[stage.scoring.component.ExternalProcess.endpoint]]
name = "Solubility_AqSolDB"
weight = 0.8
params.executable = "{py_exe}"
params.args = "{client_py}"
params.property = "Solubility_AqSolDB"
transform.type = "sigmoid"
transform.low = -5.5
transform.high = -3.5
transform.k = 0.40

[[stage.scoring.component.ExternalProcess.endpoint]]
name = "Caco2_Wang"
weight = 0.8
params.executable = "{py_exe}"
params.args = "{client_py}"
params.property = "Caco2_Wang"
transform.type = "sigmoid"
transform.low = -5.35
transform.high = -4.65
transform.k = 0.40

[[stage.scoring.component.ExternalProcess.endpoint]]
name = "ADMET_Alert_Clean"
weight = 1.0
params.executable = "{py_exe}"
params.args = "{client_py}"
params.property = "admet_alert_pass"
transform.type = "sigmoid"
transform.low = 0.10
transform.high = 0.90
transform.k = 0.50

[[stage.scoring.component]]
[stage.scoring.component.MolecularWeight]
[[stage.scoring.component.MolecularWeight.endpoint]]
name = "MW"
weight = 0.7
transform.type = "double_sigmoid"
transform.low = 280.0
transform.high = 490.0
transform.coef_div = 500.0
transform.coef_si = 25.0
transform.coef_se = 25.0

[[stage.scoring.component]]
[stage.scoring.component.TPSA]
[[stage.scoring.component.TPSA.endpoint]]
name = "TPSA"
weight = 0.7
transform.type = "double_sigmoid"
transform.low = 45.0
transform.high = 88.0
transform.coef_div = 100.0
transform.coef_si = 20.0
transform.coef_se = 20.0

[[stage.scoring.component]]
[stage.scoring.component.SlogP]
[[stage.scoring.component.SlogP.endpoint]]
name = "SlogP"
weight = 0.6
transform.type = "double_sigmoid"
transform.low = 1.0
transform.high = 4.6
transform.coef_div = 5.0
transform.coef_si = 15.0
transform.coef_se = 15.0

[[stage.scoring.component]]
[stage.scoring.component.HBondDonors]
[[stage.scoring.component.HBondDonors.endpoint]]
name = "HBD"
weight = 0.6
transform.type = "reverse_sigmoid"
transform.low = 2.0
transform.high = 3.5
transform.k = 0.50

[[stage.scoring.component]]
[stage.scoring.component.QED]
[[stage.scoring.component.QED.endpoint]]
name = "QED"
weight = 0.8
transform.type = "sigmoid"
transform.low = 0.45
transform.high = 0.75
transform.k = 0.40

[[stage.scoring.component]]
[stage.scoring.component.SAScore]
[[stage.scoring.component.SAScore.endpoint]]
name = "SAScore"
weight = 0.8
transform.type = "reverse_sigmoid"
transform.low = 2.5
transform.high = 4.8
transform.k = 0.40

[[stage.scoring.component]]
[stage.scoring.component.custom_alerts]
[[stage.scoring.component.custom_alerts.endpoint]]
name = "Reactive_SMARTS"
params.smarts = [
    "[*;r{{8-17}}]",
    "[#8][#8]",
    "[#6;+]",
    "[#16][#16]",
    "[#7;!n][S;!$(S(=O)=O)]",
    "C#C"
]
"""


def write_pilot_configs() -> dict[str, Path]:
    CONFIGS.mkdir(parents=True, exist_ok=True)
    RUNS.mkdir(parents=True, exist_ok=True)
    scoring_toml = build_scoring_block_toml()
    cfgs: dict[str, Path] = {}

    mol2mol_specs = [
        ("trackA1_m2m_scaffold", "mol2mol_scaffold.prior", "seeds_tierC1_43_canonical.smi", 2, 15, 15),
        ("trackA2_m2m_scafgen", "mol2mol_scaffold_generic.prior", "seeds_tierC1_43_canonical.smi", 2, 15, 15),
        ("trackB1_m2m_mmp", "mol2mol_mmp.prior", "seeds_optionC_185_canonical.smi", 1, 10, 10),
        ("trackB2_m2m_medsim", "mol2mol_medium_similarity.prior", "seeds_optionC_185_canonical.smi", 1, 10, 10),
    ]
    for name, prior_fn, smi_fn, bsz, max_steps, bucket in mol2mol_specs:
        rdir = RUNS / name
        rdir.mkdir(parents=True, exist_ok=True)
        txt = f"""run_type = "staged_learning"
device = "cuda:0"
tb_logdir = "{posix(rdir / 'tb')}"
json_out_config = "{posix(CONFIGS / f'{name}_resolved.json')}"

[parameters]
summary_csv_prefix = "{posix(rdir / 'summary')}"
use_checkpoint = false
purge_memories = false
prior_file = "{posix(PRIORS / prior_fn)}"
agent_file = "{posix(PRIORS / prior_fn)}"
smiles_file = "{posix(INPUTS / smi_fn)}"
sample_strategy = "multinomial"
temperature = 1.0
distance_threshold = 100
batch_size = {bsz}
randomize_smiles = true

[learning_strategy]
type = "dap"
sigma = 128
rate = 0.0001

[diversity_filter]
type = "IdenticalMurckoScaffold"
bucket_size = {bucket}
minscore = 0.4

[[stage]]
chkpt_file = "{posix(rdir / 'stage1.chkpt')}"
termination = "simple"
max_score = 0.99
min_steps = {max_steps}
max_steps = {max_steps}

{scoring_toml}
"""
        p = CONFIGS / f"{name}.toml"
        p.write_text(txt, encoding="utf-8")
        cfgs[name] = p

    # Track C TL pilot (6 epochs)
    rdir_c = RUNS / "trackC_denovo"
    rdir_c.mkdir(parents=True, exist_ok=True)
    tl_model = rdir_c / "tl_bace1_pilot.model"
    tl_txt = f"""run_type = "transfer_learning"
device = "cuda:0"
tb_logdir = "{posix(rdir_c / 'tb_tl')}"
json_out_config = "{posix(CONFIGS / 'trackC_tl_resolved.json')}"

[parameters]
num_epochs = 6
save_every_n_epochs = 6
batch_size = 32
sample_batch_size = 100
num_refs = 0
tb_isim = false
shuffle_each_epoch = true
randomize_smiles = true
standardize_smiles = true
isomeric_smiles = false
input_model_file = "{posix(PRIORS / 'reinvent.prior')}"
output_model_file = "{posix(tl_model)}"
smiles_file = "{posix(INPUTS / 'trackC_tl_train.smi')}"
validation_smiles_file = "{posix(INPUTS / 'trackC_tl_val.smi')}"
"""
    p_tl = CONFIGS / "trackC_tl.toml"
    p_tl.write_text(tl_txt, encoding="utf-8")
    cfgs["trackC_tl"] = p_tl

    # Track C RL pilot (20 steps, batch_size=64, with inception on Tier C1 43)
    rl_txt = f"""run_type = "staged_learning"
device = "cuda:0"
tb_logdir = "{posix(rdir_c / 'tb_rl')}"
json_out_config = "{posix(CONFIGS / 'trackC_rl_resolved.json')}"

[parameters]
summary_csv_prefix = "{posix(rdir_c / 'summary')}"
use_checkpoint = false
purge_memories = false
prior_file = "{posix(PRIORS / 'reinvent.prior')}"
agent_file = "{posix(tl_model)}"
batch_size = 64
randomize_smiles = true

[learning_strategy]
type = "dap"
sigma = 128
rate = 0.0001

[diversity_filter]
type = "IdenticalMurckoScaffold"
bucket_size = 15
minscore = 0.4

[inception]
smiles_file = "{posix(INPUTS / 'seeds_tierC1_43_canonical.smi')}"
memory_size = 50
sample_size = 10

[[stage]]
chkpt_file = "{posix(rdir_c / 'stage1.chkpt')}"
termination = "simple"
max_score = 0.99
min_steps = 20
max_steps = 20

{scoring_toml}
"""
    p_rl = CONFIGS / "trackC_rl.toml"
    p_rl.write_text(rl_txt, encoding="utf-8")
    cfgs["trackC_rl"] = p_rl
    return cfgs


def run_reinvent(name: str, cfg: Path, seed: int) -> dict:
    meta_path = cfg.parent / f"{name}_run_meta.json"
    if meta_path.exists():
        print(f"[SKIP-CACHED] {name} (using saved pilot output & telemetry)", flush=True)
        return json.loads(meta_path.read_text(encoding="utf-8"))
    log_file = cfg.parent / f"{name}.log"
    mon = GPUMonitor(interval=1.0)
    mon.start()
    t0 = time.perf_counter()
    cmd = [
        str(REINV_GPU_EXE),
        "-s",
        str(seed),
        "-d",
        "cuda",
        "-l",
        str(log_file),
        str(cfg),
    ]
    print(f"[RUN] {name} (seed={seed}) ...", flush=True)
    res = subprocess.run(cmd, capture_output=True, text=True)
    wall = time.perf_counter() - t0
    gpu_stats = mon.stop()
    if res.returncode != 0:
        print(f"  [ERROR] {name} failed (rc={res.returncode}):\n{res.stderr[-1000:]}")
        if log_file.exists():
            print("  [LOG TAIL]:\n" + log_file.read_text(encoding="utf-8", errors="ignore")[-1500:])
        raise RuntimeError(f"REINVENT4 pilot failed for {name}")
    print(
        f"  -> OK in {wall:.1f}s | peak_vram={gpu_stats['peak_vram_mib']} MiB | "
        f"mean_gpu_util={gpu_stats['mean_gpu_util_pct']}%",
        flush=True,
    )
    rec = {
        "name": name,
        "seed": seed,
        "config": str(cfg),
        "log_file": str(log_file),
        "wall_seconds": round(wall, 2),
        "gpu_stats": gpu_stats,
    }
    meta_path.write_text(json.dumps(rec, indent=2), encoding="utf-8")
    return rec


def standardize_mol(smi: str, uncharger):
    mol = Chem.MolFromSmiles(smi) if isinstance(smi, str) and smi else None
    if mol is None or mol.GetNumAtoms() == 0:
        return None
    try:
        can_iso = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
        parent = rdMolStandardize.Cleanup(Chem.Mol(mol))
        parent = rdMolStandardize.FragmentParent(parent)
        parent = uncharger.uncharge(parent)
        par_iso = Chem.MolToSmiles(parent, canonical=True, isomericSmiles=True)
        ik = Chem.MolToInchiKey(parent)
        ik14 = ik[:14] if ik and len(ik) >= 14 else ""
        sc = MurckoScaffold.GetScaffoldForMol(parent)
        sc_smi = Chem.MolToSmiles(sc, canonical=True, isomericSmiles=False) if sc and sc.GetNumAtoms() > 0 else ""
        gsc_smi = (
            Chem.MolToSmiles(MurckoScaffold.MakeScaffoldGeneric(sc), canonical=True, isomericSmiles=False)
            if sc and sc.GetNumAtoms() > 0
            else ""
        )
        sa = float(sascorer.calculateScore(parent))
        n_frags = len(Chem.GetMolFrags(mol))
        elems = {a.GetSymbol() for a in parent.GetAtoms()}
        organic7 = elems.issubset({"C", "N", "O", "F", "S", "Cl", "Br"})
        return {
            "mol": parent,
            "can_iso": can_iso,
            "par_iso": par_iso,
            "ik14": ik14,
            "murcko": sc_smi,
            "generic": gsc_smi,
            "sa_score": sa,
            "single_frag": n_frags == 1,
            "organic7": organic7,
        }
    except Exception:
        return None


def max_tanimoto_to_ref(fps_query: list, fps_ref: list) -> np.ndarray:
    out = np.zeros(len(fps_query), dtype=np.float32)
    for i, fp in enumerate(fps_query):
        sims = DataStructs.BulkTanimotoSimilarity(fp, fps_ref)
        out[i] = max(sims) if sims else 0.0
    return out


def compute_intdiv1(fps: list, max_sample: int = 500, seed: int = 20261214) -> float:
    if len(fps) < 2:
        return 0.0
    if len(fps) > max_sample:
        rng = np.random.default_rng(seed)
        idx = rng.choice(len(fps), size=max_sample, replace=False)
        fps = [fps[i] for i in idx]
    n = len(fps)
    total_sim = 0.0
    pairs = 0
    for i in range(n - 1):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[i + 1 :])
        total_sim += float(sum(sims))
        pairs += len(sims)
    return round(1.0 - (total_sim / max(1, pairs)), 4)


def main() -> None:
    EVAL_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    t_all0 = time.perf_counter()

    thresholds = load_exact_original_thresholds()
    save_env_and_seed_manifest(thresholds)
    cfgs = write_pilot_configs()

    # Start persistent BACE1 GNN + ADMET-AI GPU scoring daemons
    print("[1/4] Starting persistent BACE1 GNN + ADMET-AI GPU scoring daemons...", flush=True)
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

    run_records: dict[str, dict] = {}
    try:
        wait_health("http://127.0.0.1:18101/health")
        wait_health("http://127.0.0.1:18102/health")

        # Run pilots sequentially (clean GPU telemetry per track)
        print("[2/4] Executing small-scale pilots for Track A, Track B, and Track C...", flush=True)
        for name in [
            "trackA1_m2m_scaffold",
            "trackA2_m2m_scafgen",
            "trackB1_m2m_mmp",
            "trackB2_m2m_medsim",
            "trackC_tl",
            "trackC_rl",
        ]:
            run_records[name] = run_reinvent(name, cfgs[name], PILOT_SEEDS[name])

        # Load ChEMBL 37 novelty index + AD reference fingerprints
        print("[3/4] Running 4-tier ChEMBL 37 novelty audit, exact Tier 1 evaluation & AD analysis...", flush=True)
        with gzip.open(INPUTS / "chembl37_novelty_index.pkl.gz", "rb") as f:
            idx_obj = pickle.load(f)

        def _bytes_to_fps(blist):
            return [DataStructs.ExplicitBitVect(b) for b in blist]

        fps_185 = _bytes_to_fps(idx_obj["fp_optionC185"])
        fps_bench = _bytes_to_fps(idx_obj["fp_bace_bench"])
        fps_extval = _bytes_to_fps(idx_obj["fp_bace_extval"])
        fps_bace_all = fps_bench + fps_extval
        mfpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

        # Compute Option C 185 own AD baseline (vs BACE bench+extval)
        opt185_ad_sim = max_tanimoto_to_ref(fps_185, fps_bace_all)
        df185 = pd.read_csv(FINAL_185, sep="\t")
        opt185_sa = [float(sascorer.calculateScore(Chem.MolFromSmiles(s))) for s in df185["canonical_smiles"]]

        # Load CNS Approved P10-P90 envelope for ADMET AD check
        cns_df = pd.read_csv(CNS_STATS_TSV, sep="\t").set_index("endpoint")
        cns_env = {
            ep: (float(cns_df.loc[ep, "CNS_P10"]), float(cns_df.loc[ep, "CNS_P90"]))
            for ep in ["molecular_weight", "logP", "tpsa", "hydrogen_bond_donors", "QED", "BBB_Martins", "AMES", "hERG", "Solubility_AqSolDB", "Caco2_Wang"]
        }

        uncharger = rdMolStandardize.Uncharger()
        track_csv_map = {
            "trackA1_m2m_scaffold": RUNS / "trackA1_m2m_scaffold" / "summary_1.csv",
            "trackA2_m2m_scafgen": RUNS / "trackA2_m2m_scafgen" / "summary_1.csv",
            "trackB1_m2m_mmp": RUNS / "trackB1_m2m_mmp" / "summary_1.csv",
            "trackB2_m2m_medsim": RUNS / "trackB2_m2m_medsim" / "summary_1.csv",
            "trackC_rl": RUNS / "trackC_denovo" / "summary_1.csv",
        }

        track_summaries: dict[str, dict] = {}
        reward_curves: dict[str, dict] = {}
        all_novel_rows = []
        global_seen_par: set[str] = set()

        for tname, csv_path in track_csv_map.items():
            df_raw = pd.read_csv(csv_path)
            smi_col = "SMILES" if "SMILES" in df_raw.columns else df_raw.columns[1]
            step_col = "step" if "step" in df_raw.columns else ("Step" if "Step" in df_raw.columns else None)
            score_col = "Score" if "Score" in df_raw.columns else ("total_score" if "total_score" in df_raw.columns else None)

            n_total = len(df_raw)
            steps = sorted(df_raw[step_col].unique().tolist()) if step_col else [0]
            if step_col and score_col:
                grp = df_raw.groupby(step_col)[score_col].agg(["mean", "median", "max"])
                reward_curves[tname] = {
                    "steps": [int(s) for s in grp.index.tolist()],
                    "mean_score": [round(float(v), 4) for v in grp["mean"].tolist()],
                    "max_score": [round(float(v), 4) for v in grp["max"].tolist()],
                }
                score_start = float(grp["mean"].iloc[0])
                score_end = float(grp["mean"].iloc[-1])
                score_max = float(grp["max"].max())
            else:
                score_start = score_end = score_max = float("nan")

            # Deduplicate & standardize
            n_valid = 0
            unique_par: dict[str, dict] = {}
            for smi in df_raw[smi_col].tolist():
                info = standardize_mol(smi, uncharger)
                if info is None:
                    continue
                n_valid += 1
                if info["par_iso"] not in unique_par:
                    unique_par[info["par_iso"]] = info

            n_unique = len(unique_par)
            # 4-tier novelty check
            novel_items = []
            dup_counts = Counter()
            for par_iso, info in unique_par.items():
                d_can = digest16(info["can_iso"])
                d_par = digest16(par_iso)
                ik14 = info["ik14"]
                in_ch_can = d_can in idx_obj["chembl37_can_digests"]
                in_ch_par = d_par in idx_obj["chembl37_par_digests"]
                in_ch_ik = ik14 in idx_obj["chembl37_ik14"]
                in_bench = (d_par in idx_obj["bace_bench_par_digests"]) or (ik14 in idx_obj["bace_bench_ik14"])
                in_ext = (d_par in idx_obj["bace_extval_par_digests"]) or (ik14 in idx_obj["bace_extval_ik14"])
                in_db = (d_par in idx_obj["drugbank_par_digests"]) or (ik14 in idx_obj["drugbank_ik14"])
                in_185 = (d_par in idx_obj["optionC185_par_digests"]) or (ik14 in idx_obj["optionC185_ik14"])

                if in_ch_can or in_ch_par or in_ch_ik:
                    dup_counts["in_chembl37_any"] += 1
                if in_ch_par:
                    dup_counts["in_chembl37_parent"] += 1
                if in_ch_ik:
                    dup_counts["in_chembl37_ik14"] += 1
                if in_bench:
                    dup_counts["in_bace_bench"] += 1
                if in_ext:
                    dup_counts["in_bace_extval"] += 1
                if in_db:
                    dup_counts["in_drugbank"] += 1
                if in_185:
                    dup_counts["in_optionC185"] += 1

                is_strict_novel = not (in_ch_can or in_ch_par or in_ch_ik or in_bench or in_ext or in_db or in_185)
                if is_strict_novel and info["single_frag"]:
                    novel_items.append(info)

            # Evaluate ALL strict-novel single-fragment molecules with exact BACE1 3-GNN + full ADMET-AI
            novel_smiles = [it["par_iso"] for it in novel_items]
            if novel_smiles:
                bace_res = post_json("http://127.0.0.1:18101/predict", {"smiles": novel_smiles})
                admet_res = post_json("http://127.0.0.1:18102/predict_full", {"smiles": novel_smiles})
                q_fps = [mfpgen.GetFingerprint(it["mol"]) for it in novel_items]
                sim_185 = max_tanimoto_to_ref(q_fps, fps_185)
                sim_bace = max_tanimoto_to_ref(q_fps, fps_bace_all)
                intdiv1 = compute_intdiv1(q_fps)
            else:
                bace_res = {}
                admet_res = {}
                q_fps = []
                sim_185 = np.array([])
                sim_bace = np.array([])
                intdiv1 = 0.0

            mand = thresholds["admet_mandatory"]
            t1c = thresholds["admet_tier1"]
            bth = thresholds["bace_youden_exact"]

            n_gnn2 = n_gnn3 = n_mand = n_tier1 = n_tier1_gnn3 = 0
            murcko_set = set()
            generic_set = set()
            novel_scaf_vs185 = set()
            novel_scaf_vsro5 = set()
            tier1_scafs = set()
            sa_vals = []
            gnn_stds = []
            cns_in_rates = []

            for i, it in enumerate(novel_items):
                gcn_s = float(bace_res["gcn_sigmoid_score"][i])
                gat_s = float(bace_res["gat_sigmoid_score"][i])
                afp_s = float(bace_res["attentivefp_sigmoid_score"][i])
                votes = int(gcn_s >= bth["gcn"]) + int(gat_s >= bth["gat"]) + int(afp_s >= bth["attentivefp"])
                gnn_std = float(np.std([gcn_s, gat_s, afp_s]))
                gnn_stds.append(gnn_std)

                mw = float(admet_res["molecular_weight"][i])
                lp = float(admet_res["logP"][i])
                tpsa = float(admet_res["tpsa"][i])
                hbd = float(admet_res["hydrogen_bond_donors"][i])
                qed_v = float(admet_res["QED"][i])
                pains = int(admet_res["PAINS_alert"][i])
                brenk = int(admet_res["BRENK_alert"][i])
                nih = int(admet_res["NIH_alert"][i])
                bbb = float(admet_res["BBB_Martins"][i])
                ames = float(admet_res["AMES"][i])
                herg = float(admet_res["hERG"][i])
                sol = float(admet_res["Solubility_AqSolDB"][i])
                caco2 = float(admet_res["Caco2_Wang"][i])
                dili = float(admet_res["DILI"][i])

                pass_gnn2 = votes >= 2
                pass_gnn3 = votes == 3
                pass_mand = (
                    pass_gnn2
                    and bbb >= mand["BBB_Martins_min_exact"]
                    and ames < mand["AMES_max_exclusive_exact"]
                    and pains == mand["PAINS_alert_eq"]
                    and nih == mand["NIH_alert_eq"]
                    and sol >= mand["Solubility_AqSolDB_min"]
                    and mw <= mand["molecular_weight_max"]
                    and tpsa <= mand["tpsa_max"]
                    and hbd <= mand["hydrogen_bond_donors_max"]
                    and lp <= mand["logP_max"]
                )
                pass_t1 = (
                    pass_mand
                    and herg < t1c["hERG_max_exclusive_exact"]
                    and brenk == t1c["BRENK_alert_eq"]
                    and qed_v >= t1c["QED_min"]
                    and caco2 >= t1c["Caco2_Wang_min_log10_cm_per_s"]
                )

                n_gnn2 += int(pass_gnn2)
                n_gnn3 += int(pass_gnn3)
                n_mand += int(pass_mand)
                n_tier1 += int(pass_t1)
                n_tier1_gnn3 += int(pass_t1 and pass_gnn3)

                if it["murcko"]:
                    murcko_set.add(it["murcko"])
                    if it["murcko"] not in idx_obj["optionC185_scaffolds_murcko"]:
                        novel_scaf_vs185.add(it["murcko"])
                    if it["murcko"] not in idx_obj["chembl_ro5_scaffolds"]:
                        novel_scaf_vsro5.add(it["murcko"])
                    if pass_t1:
                        tier1_scafs.add(it["murcko"])
                if it["generic"]:
                    generic_set.add(it["generic"])
                sa_vals.append(it["sa_score"])

                # CNS P10-P90 AD fraction across 10 core properties
                vals10 = {
                    "molecular_weight": mw, "logP": lp, "tpsa": tpsa, "hydrogen_bond_donors": hbd,
                    "QED": qed_v, "BBB_Martins": bbb, "AMES": ames, "hERG": herg,
                    "Solubility_AqSolDB": sol, "Caco2_Wang": caco2,
                }
                cns_in = sum(cns_env[k][0] <= v <= cns_env[k][1] for k, v in vals10.items()) / len(vals10)
                cns_in_rates.append(cns_in)

                all_novel_rows.append({
                    "track": tname,
                    "parent_smiles": it["par_iso"],
                    "inchikey14": it["ik14"],
                    "murcko_scaffold": it["murcko"],
                    "novel_scaf_vs_185": int(it["murcko"] not in idx_obj["optionC185_scaffolds_murcko"]),
                    "novel_scaf_vs_chembl_ro5": int(it["murcko"] not in idx_obj["chembl_ro5_scaffolds"]),
                    "sa_score": round(it["sa_score"], 3),
                    "organic7": int(it["organic7"]),
                    "nn_tan_optionC185": round(float(sim_185[i]), 4),
                    "nn_tan_bace_train_extval": round(float(sim_bace[i]), 4),
                    "gcn_sigmoid_score": round(gcn_s, 6),
                    "gat_sigmoid_score": round(gat_s, 6),
                    "attentivefp_sigmoid_score": round(afp_s, 6),
                    "bace_gnn_std": round(gnn_std, 4),
                    "positive_model_votes": votes,
                    "pass_gnn2": int(pass_gnn2),
                    "pass_gnn3": int(pass_gnn3),
                    "pass_admet_mandatory": int(pass_mand),
                    "pass_admet_tier1": int(pass_t1),
                    "molecular_weight": round(mw, 3),
                    "logP": round(lp, 4),
                    "tpsa": round(tpsa, 2),
                    "HBD": int(hbd),
                    "QED": round(qed_v, 4),
                    "BBB_Martins": round(bbb, 5),
                    "AMES": round(ames, 5),
                    "hERG": round(herg, 5),
                    "Solubility_AqSolDB": round(sol, 4),
                    "Caco2_Wang": round(caco2, 4),
                    "DILI": round(dili, 5),
                    "PAINS_alert": pains,
                    "BRENK_alert": brenk,
                    "NIH_alert": nih,
                    "cns_p10_p90_core10_frac": round(cns_in, 3),
                    "first_seen_globally": int(it["par_iso"] not in global_seen_par),
                })
                global_seen_par.add(it["par_iso"])

            n_steps = len(steps)
            wall_s = run_records[tname]["wall_seconds"]
            n_novel = len(novel_items)
            ad_high = float(np.mean(sim_bace >= 0.40) * 100.0) if n_novel else 0.0
            ad_mod = float(np.mean((sim_bace >= 0.25) & (sim_bace < 0.40)) * 100.0) if n_novel else 0.0
            ad_low = float(np.mean(sim_bace < 0.25) * 100.0) if n_novel else 0.0

            track_summaries[tname] = {
                "seed": PILOT_SEEDS[tname],
                "steps": n_steps,
                "wall_seconds": wall_s,
                "sec_per_step": round(wall_s / max(1, n_steps), 3),
                "gpu_stats": run_records[tname]["gpu_stats"],
                "raw_generated": n_total,
                "valid_count": n_valid,
                "validity_pct": round(100.0 * n_valid / max(1, n_total), 2),
                "unique_count": n_unique,
                "uniqueness_pct": round(100.0 * n_unique / max(1, n_valid), 2),
                "dup_breakdown": dict(dup_counts),
                "strict_novel_count": n_novel,
                "strict_novelty_pct_of_unique": round(100.0 * n_novel / max(1, n_unique), 2),
                "reward_step1_mean": round(score_start, 4),
                "reward_last_mean": round(score_end, 4),
                "reward_delta": round(score_end - score_start, 4),
                "reward_max": round(score_max, 4),
                "unique_murcko_scaffolds": len(murcko_set),
                "unique_generic_scaffolds": len(generic_set),
                "novel_scaffolds_vs_185": len(novel_scaf_vs185),
                "novel_scaffolds_vs_chembl_ro5": len(novel_scaf_vsro5),
                "intdiv1": intdiv1,
                "sa_score_median": round(float(np.median(sa_vals)), 3) if sa_vals else None,
                "sa_le_4_5_pct": round(float(np.mean(np.array(sa_vals) <= 4.5) * 100.0), 1) if sa_vals else None,
                "pass_gnn2_count": n_gnn2,
                "pass_gnn2_pct": round(100.0 * n_gnn2 / max(1, n_novel), 1),
                "pass_gnn3_count": n_gnn3,
                "pass_gnn3_pct": round(100.0 * n_gnn3 / max(1, n_novel), 1),
                "pass_admet_mandatory_count": n_mand,
                "pass_admet_mandatory_pct": round(100.0 * n_mand / max(1, n_novel), 1),
                "pass_admet_tier1_count": n_tier1,
                "pass_admet_tier1_pct": round(100.0 * n_tier1 / max(1, n_novel), 1),
                "pass_tier1_and_gnn3_count": n_tier1_gnn3,
                "tier1_unique_scaffolds": len(tier1_scafs),
                "ad_metrics": {
                    "nn_tan_to_185_median": round(float(np.median(sim_185)), 4) if n_novel else None,
                    "nn_tan_to_bace_ref_median": round(float(np.median(sim_bace)), 4) if n_novel else None,
                    "ad_high_ge040_pct": round(ad_high, 1),
                    "ad_moderate_025_040_pct": round(ad_mod, 1),
                    "ad_low_lt025_pct": round(ad_low, 1),
                    "gnn_intermodel_std_median": round(float(np.median(gnn_stds)), 4) if gnn_stds else None,
                    "cns_p10_p90_core10_mean_pct": round(float(np.mean(cns_in_rates) * 100.0), 1) if cns_in_rates else None,
                },
            }
            print(
                f"  [{tname}] raw={n_total}, valid={n_valid} ({track_summaries[tname]['validity_pct']}%), "
                f"uniq={n_unique}, strict_novel={n_novel} ({track_summaries[tname]['strict_novelty_pct_of_unique']}%), "
                f"Tier1={n_tier1} (GNN3/3={n_tier1_gnn3}), reward={score_start:.3f}->{score_end:.3f}",
                flush=True,
            )

        df_novel = pd.DataFrame(all_novel_rows)
        df_novel.to_csv(EVAL_DIR / "pilot_novel_candidates.tsv.gz", sep="\t", index=False, compression="gzip")

        # Deduplicated global union summary across all 5 pilot runs
        df_u = df_novel[df_novel["first_seen_globally"] == 1].copy()
        df_u_t1 = df_u[df_u["pass_admet_tier1"] == 1]
        global_union = {
            "total_unique_strict_novel": int(len(df_u)),
            "unique_murcko_scaffolds": int(df_u["murcko_scaffold"].replace("", np.nan).nunique()),
            "novel_scaffolds_vs_185": int(df_u[df_u["novel_scaf_vs_185"] == 1]["murcko_scaffold"].replace("", np.nan).nunique()),
            "novel_scaffolds_vs_chembl_ro5": int(df_u[df_u["novel_scaf_vs_chembl_ro5"] == 1]["murcko_scaffold"].replace("", np.nan).nunique()),
            "pass_gnn2": int(df_u["pass_gnn2"].sum()),
            "pass_gnn3": int(df_u["pass_gnn3"].sum()),
            "pass_admet_mandatory": int(df_u["pass_admet_mandatory"].sum()),
            "pass_admet_tier1": int(len(df_u_t1)),
            "pass_tier1_and_gnn3": int(df_u_t1["pass_gnn3"].sum()),
            "tier1_unique_scaffolds": int(df_u_t1["murcko_scaffold"].replace("", np.nan).nunique()),
            "tier1_novel_scaffolds_vs_185": int(df_u_t1[df_u_t1["novel_scaf_vs_185"] == 1]["murcko_scaffold"].replace("", np.nan).nunique()),
            "tier1_sa_median": round(float(df_u_t1["sa_score"].median()), 3) if len(df_u_t1) else None,
            "tier1_herg_lt05_pct": round(float((df_u_t1["hERG"] < 0.50).mean() * 100.0), 1) if len(df_u_t1) else None,
            "tier1_nn_tan_bace_median": round(float(df_u_t1["nn_tan_bace_train_extval"].median()), 4) if len(df_u_t1) else None,
            "tier1_nn_tan_185_median": round(float(df_u_t1["nn_tan_optionC185"].median()), 4) if len(df_u_t1) else None,
        }

        # Full-scale runtime & yield projection (based on exact measured pilot speeds)
        full_plan_steps = {
            "trackA1_m2m_scaffold": 120,
            "trackA2_m2m_scafgen": 120,
            "trackB1_m2m_mmp": 80,
            "trackB2_m2m_medsim": 80,
            "trackC_rl": 200,
        }
        proj_rl_sec = 0.0
        proj_tier1_low = 0
        proj_tier1_high = 0
        per_track_proj = {}
        for k, fsteps in full_plan_steps.items():
            ts = track_summaries[k]
            scale = fsteps / max(1, ts["steps"])
            est_sec = ts["sec_per_step"] * fsteps
            proj_rl_sec += est_sec
            # Sublinear unique Tier 1 yield factor (0.55x - 0.85x of linear scaling due to diversity/dedup)
            est_t1_lo = int(round(ts["pass_admet_tier1_count"] * scale * 0.55))
            est_t1_hi = int(round(ts["pass_admet_tier1_count"] * scale * 0.85))
            proj_tier1_low += est_t1_lo
            proj_tier1_high += est_t1_hi
            per_track_proj[k] = {
                "full_steps": fsteps,
                "est_rl_minutes": round(est_sec / 60.0, 1),
                "est_tier1_range": [est_t1_lo, est_t1_hi],
            }

        # Add Track C TL (10 epochs)
        tl_sec_per_ep = run_records["trackC_tl"]["wall_seconds"] / 6.0
        est_tl_min = round((tl_sec_per_ep * 10.0) / 60.0, 2)
        # GNINA docking projection using exact measured 5.60 s/cpd (5.06 GPU + 0.54 prep) for 5HU1
        est_5hu1_min_per_1000 = round(1000 * 5.60 / 60.0, 1)

        summary_out = {
            "completed_utc": datetime.now(timezone.utc).isoformat(),
            "total_pilot_wall_seconds": round(time.perf_counter() - t_all0, 2),
            "trackC_tl_pilot": run_records["trackC_tl"],
            "track_summaries": track_summaries,
            "reward_curves": reward_curves,
            "global_pilot_union": global_union,
            "optionC_185_baseline": {
                "nn_tan_to_bace_ref_median": round(float(np.median(opt185_ad_sim)), 4),
                "ad_high_ge040_pct": round(float(np.mean(opt185_ad_sim >= 0.40) * 100.0), 1),
                "ad_moderate_025_040_pct": round(float(np.mean((opt185_ad_sim >= 0.25) & (opt185_ad_sim < 0.40)) * 100.0), 1),
                "ad_low_lt025_pct": round(float(np.mean(opt185_ad_sim < 0.25) * 100.0), 1),
                "sa_score_median": round(float(np.median(opt185_sa)), 3),
                "sa_le_4_5_pct": round(float(np.mean(np.array(opt185_sa) <= 4.5) * 100.0), 1),
            },
            "full_scale_projection": {
                "trackC_tl_10ep_minutes": est_tl_min,
                "total_rl_minutes": round(proj_rl_sec / 60.0, 1),
                "per_track": per_track_proj,
                "est_total_novel_tier1_range": [proj_tier1_low, proj_tier1_high],
                "gnina_5hu1_minutes_per_1000_cpds": est_5hu1_min_per_1000,
                "est_5hu1_docking_minutes_range": [
                    round(proj_tier1_low * 5.60 / 60.0, 1),
                    round(proj_tier1_high * 5.60 / 60.0, 1),
                ],
            },
        }
        (EVAL_DIR / "pilot_metrics_summary.json").write_text(
            json.dumps(summary_out, indent=2), encoding="utf-8"
        )

        # Render 300 DPI 4-panel pilot diagnostic figure
        print("[4/4] Rendering 300 DPI pilot diagnostic figure...", flush=True)
        fig, axes = plt.subplots(2, 2, figsize=(14.5, 10.2), dpi=300)
        fig.suptitle(
            "REINVENT4 BACE1 Chemical Space Expansion: Small-Scale Pilot Diagnostics (Tracks A, B, C)",
            fontsize=14,
            fontweight="bold",
            y=0.98,
        )
        labels_nice = {
            "trackA1_m2m_scaffold": "A1: Mol2Mol-Scaffold",
            "trackA2_m2m_scafgen": "A2: Mol2Mol-ScafGen",
            "trackB1_m2m_mmp": "B1: Mol2Mol-MMP",
            "trackB2_m2m_medsim": "B2: Mol2Mol-MedSim",
            "trackC_rl": "C: Reinvent TL->RL",
        }
        colors = {
            "trackA1_m2m_scaffold": "#1f77b4",
            "trackA2_m2m_scafgen": "#17becf",
            "trackB1_m2m_mmp": "#ff7f0e",
            "trackB2_m2m_medsim": "#d62728",
            "trackC_rl": "#2ca02c",
        }

        # Panel A: RL Reward curves
        ax = axes[0, 0]
        for k, rc in reward_curves.items():
            ax.plot(rc["steps"], rc["mean_score"], marker="o", ms=3.5, lw=2.0, color=colors[k], label=labels_nice[k])
        ax.set_title("A. RL Mean Composite Reward Trajectory", fontweight="bold")
        ax.set_xlabel("RL Step")
        ax.set_ylabel("Mean Geometric Score [0-1]")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8.5, frameon=True, loc="lower right")

        # Panel B: Validity, Strict Novelty, GNN 2/3, Tier 1 pass rate (%)
        ax = axes[0, 1]
        tkeys = list(track_csv_map.keys())
        x = np.arange(len(tkeys))
        w = 0.20
        m_val = [track_summaries[k]["validity_pct"] for k in tkeys]
        m_nov = [track_summaries[k]["strict_novelty_pct_of_unique"] for k in tkeys]
        m_g2 = [track_summaries[k]["pass_gnn2_pct"] for k in tkeys]
        m_t1 = [track_summaries[k]["pass_admet_tier1_pct"] for k in tkeys]
        ax.bar(x - 1.5 * w, m_val, w, label="Validity (% raw)", color="#4c72b0")
        ax.bar(x - 0.5 * w, m_nov, w, label="Strict Novelty (% uniq)", color="#55a868")
        ax.bar(x + 0.5 * w, m_g2, w, label="BACE1 GNN 2/3 (% novel)", color="#dd8452")
        ax.bar(x + 1.5 * w, m_t1, w, label="ADMET Tier 1 (% novel)", color="#c44e52")
        ax.set_xticks(x)
        ax.set_xticklabels([labels_nice[k].split(": ")[0] + "\n" + labels_nice[k].split(": ")[1] for k in tkeys], fontsize=8)
        ax.set_ylim(0, 112)
        ax.set_ylabel("Percentage (%)")
        ax.set_title("B. Generation Validity, ChEMBL 37 Novelty & Exact Tier 1 Pass Rate", fontweight="bold")
        ax.grid(axis="y", alpha=0.25)
        ax.legend(fontsize=8, ncol=2, loc="upper right")

        # Panel C: Applicability Domain (NN-Tanimoto to BACE Train+ExtVal vs Option C 185)
        ax = axes[1, 0]
        box_data = [opt185_ad_sim] + [
            df_novel[df_novel["track"] == k]["nn_tan_bace_train_extval"].values for k in tkeys
        ]
        box_labels = ["Option C\n(185 Ref)"] + [labels_nice[k].split(": ")[0] for k in tkeys]
        bp = ax.boxplot(box_data, tick_labels=box_labels, patch_artist=True, showfliers=False)
        bcols = ["#7f7f7f"] + [colors[k] for k in tkeys]
        for patch, c in zip(bp["boxes"], bcols):
            patch.set_facecolor(c)
            patch.set_alpha(0.65)
        ax.axhline(0.40, color="#2ca02c", ls="--", lw=1.2, label="High AD (>=0.40)")
        ax.axhline(0.25, color="#d62728", ls=":", lw=1.2, label="Low AD / OOD (<0.25)")
        ax.set_ylabel("Max Tanimoto to BACE1 Train+ExtVal")
        ax.set_title("C. Applicability Domain vs BACE1 Reference Space (n=4,454)", fontweight="bold")
        ax.grid(axis="y", alpha=0.25)
        ax.legend(fontsize=8.5, loc="upper right")

        # Panel D: Sec/Step & Peak VRAM Telemetry
        ax = axes[1, 1]
        sps = [track_summaries[k]["sec_per_step"] for k in tkeys]
        vrams = [track_summaries[k]["gpu_stats"]["peak_vram_mib"] or 0 for k in tkeys]
        bars = ax.bar(x - 0.18, sps, 0.35, color="#3b75af", label="Time / RL Step (s)")
        ax.set_ylabel("Seconds / RL Step", color="#3b75af")
        ax.set_xticks(x)
        ax.set_xticklabels([labels_nice[k].split(": ")[0] for k in tkeys], fontsize=8.5)
        ax.set_title("D. RTX 4060 Compute Speed & Peak VRAM Telemetry", fontweight="bold")
        ax.grid(axis="y", alpha=0.25)
        for b in bars:
            ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.08, f"{b.get_height():.2f}s", ha="center", va="bottom", fontsize=8)
        ax2 = ax.twinx()
        bars2 = ax2.bar(x + 0.18, [v / 1024.0 for v in vrams], 0.35, color="#e07b39", alpha=0.85, label="Peak VRAM (GB)")
        ax2.axhline(8.0, color="#b22222", ls="--", lw=1.1, label="RTX 4060 Limit (8 GB)")
        ax2.set_ylabel("Peak GPU VRAM (GB)", color="#e07b39")
        ax2.set_ylim(0, 8.8)
        for b in bars2:
            ax2.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.12, f"{b.get_height():.2f}G", ha="center", va="bottom", fontsize=8)
        h1, l1 = ax.get_legend_handles_labels()
        h2, l2 = ax2.get_legend_handles_labels()
        ax.legend(h1 + h2, l1 + l2, fontsize=8, loc="upper left")

        plt.tight_layout(rect=[0, 0, 1, 0.95])
        fig.savefig(FIG_DIR / "fig_pilot_overview.png", dpi=300)
        plt.close(fig)
        print(f"[DONE] All pilots completed & analyzed in {summary_out['total_pilot_wall_seconds']:.1f}s!")
        print(json.dumps(global_union, indent=2))
    finally:
        p_bace.terminate()
        p_admet.terminate()
        p_bace.wait(timeout=10)
        p_admet.wait(timeout=10)


if __name__ == "__main__":
    main()
