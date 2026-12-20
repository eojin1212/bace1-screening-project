"""Option 1 Production RL Generation (Tracks A1, A2, B1, B2, C [TL 15ep + 2-Stage CL])
+ Pilot Integration + 4-Tier ChEMBL 37 Novelty + Full 104-Column ADMET-AI & BACE1 Tier 1 Evaluation
+ Track Efficiency & Chemical Space Expansion Visualizations (300 DPI).

Strictly read-only on all original research results and pilot outputs.
Does NOT run GNINA docking — reports exact Tier 1 count and docking time projection and stops.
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
from collections import Counter, defaultdict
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
CFG_PROD = REINV_DIR / "configs" / "production"
RUN_PROD = REINV_DIR / "runs" / "production"
RUN_PILOT = REINV_DIR / "runs" / "pilots"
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
DRUGBANK_CSV = (
    ROOT / "admet-gpu-env" / "Lib" / "site-packages" / "admet_ai" / "resources" / "data" / "drugbank_approved.csv"
)

PROD_SEEDS = {
    "prod_trackA1_m2m_scaffold": 20261221,
    "prod_trackA2_m2m_scafgen": 20261222,
    "prod_trackB1_m2m_mmp": 20261223,
    "prod_trackB2_m2m_medsim": 20261224,
    "prod_trackC_tl": 20261225,
    "prod_trackC_rl_stage1": 20261226,
    "prod_trackC_rl_stage2": 20261227,
}

CYP_COLS = ["CYP1A2_Veith", "CYP2C19_Veith", "CYP2C9_Veith", "CYP2D6_Veith", "CYP3A4_Veith"]
TOX21_COLS = [
    "NR-AR", "NR-AR-LBD", "NR-AhR", "NR-Aromatase", "NR-ER", "NR-ER-LBD",
    "NR-PPAR-gamma", "SR-ARE", "SR-ATAD5", "SR-HSE", "SR-MMP", "SR-p53",
]


def posix(p: Path) -> str:
    return str(p.resolve()).replace("\\", "/")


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


def post_json(url: str, payload: dict, timeout: float = 600.0) -> dict:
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


def build_scoring_block_toml(agg_type: str = "geometric_mean") -> str:
    py_exe = posix(REINV_GPU_PY)
    client_py = posix(BRIDGE_CLIENT)
    return f"""[stage.scoring]
type = "{agg_type}"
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


def write_production_configs() -> dict[str, Path]:
    CFG_PROD.mkdir(parents=True, exist_ok=True)
    RUN_PROD.mkdir(parents=True, exist_ok=True)
    scoring_geom = build_scoring_block_toml("geometric_mean")
    scoring_arith = build_scoring_block_toml("arithmetic_mean")
    cfgs: dict[str, Path] = {}

    # Adjusted Mol2Mol settings: rate=5e-5, bucket_size=20, Option 1 steps (25/25/15/15)
    mol2mol_specs = [
        ("prod_trackA1_m2m_scaffold", "mol2mol_scaffold.prior", "seeds_tierC1_43_canonical.smi", 2, 25, 20),
        ("prod_trackA2_m2m_scafgen", "mol2mol_scaffold_generic.prior", "seeds_tierC1_43_canonical.smi", 2, 25, 20),
        ("prod_trackB1_m2m_mmp", "mol2mol_mmp.prior", "seeds_optionC_185_canonical.smi", 1, 15, 20),
        ("prod_trackB2_m2m_medsim", "mol2mol_medium_similarity.prior", "seeds_optionC_185_canonical.smi", 1, 15, 20),
    ]
    for name, prior_fn, smi_fn, bsz, max_steps, bucket in mol2mol_specs:
        rdir = RUN_PROD / name
        rdir.mkdir(parents=True, exist_ok=True)
        txt = f"""run_type = "staged_learning"
device = "cuda:0"
tb_logdir = "{posix(rdir / 'tb')}"
json_out_config = "{posix(CFG_PROD / f'{name}_resolved.json')}"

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
rate = 0.00005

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

{scoring_geom}
"""
        p = CFG_PROD / f"{name}.toml"
        p.write_text(txt, encoding="utf-8")
        cfgs[name] = p

    # Track C TL: 15 epochs (save every 5)
    rdir_c = RUN_PROD / "prod_trackC_denovo"
    rdir_c.mkdir(parents=True, exist_ok=True)
    tl_model = rdir_c / "tl_bace1_prod.model"
    tl_txt = f"""run_type = "transfer_learning"
device = "cuda:0"
tb_logdir = "{posix(rdir_c / 'tb_tl')}"
json_out_config = "{posix(CFG_PROD / 'prod_trackC_tl_resolved.json')}"

[parameters]
num_epochs = 15
save_every_n_epochs = 5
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
    p_tl = CFG_PROD / "prod_trackC_tl.toml"
    p_tl.write_text(tl_txt, encoding="utf-8")
    cfgs["prod_trackC_tl"] = p_tl

    # Track C RL Stage 1 (100 steps, arithmetic_mean, inception on Tier C1 43)
    s1_chkpt = rdir_c / "stage1.chkpt"
    rl1_txt = f"""run_type = "staged_learning"
device = "cuda:0"
tb_logdir = "{posix(rdir_c / 'tb_rl_s1')}"
json_out_config = "{posix(CFG_PROD / 'prod_trackC_rl_stage1_resolved.json')}"

[parameters]
summary_csv_prefix = "{posix(rdir_c / 'summary_stage1')}"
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
bucket_size = 20
minscore = 0.4

[inception]
smiles_file = "{posix(INPUTS / 'seeds_tierC1_43_canonical.smi')}"
memory_size = 50
sample_size = 10

[[stage]]
chkpt_file = "{posix(s1_chkpt)}"
termination = "simple"
max_score = 0.99
min_steps = 100
max_steps = 100

{scoring_arith}
"""
    p_rl1 = CFG_PROD / "prod_trackC_rl_stage1.toml"
    p_rl1.write_text(rl1_txt, encoding="utf-8")
    cfgs["prod_trackC_rl_stage1"] = p_rl1

    # Track C RL Stage 2 (150 steps, geometric_mean, resumes agent + DF memory from Stage 1)
    s2_chkpt = rdir_c / "stage2.chkpt"
    rl2_txt = f"""run_type = "staged_learning"
device = "cuda:0"
tb_logdir = "{posix(rdir_c / 'tb_rl_s2')}"
json_out_config = "{posix(CFG_PROD / 'prod_trackC_rl_stage2_resolved.json')}"

[parameters]
summary_csv_prefix = "{posix(rdir_c / 'summary_stage2')}"
use_checkpoint = true
purge_memories = false
prior_file = "{posix(PRIORS / 'reinvent.prior')}"
agent_file = "{posix(s1_chkpt)}"
batch_size = 64
randomize_smiles = true

[learning_strategy]
type = "dap"
sigma = 128
rate = 0.0001

[diversity_filter]
type = "IdenticalMurckoScaffold"
bucket_size = 20
minscore = 0.4

[[stage]]
chkpt_file = "{posix(s2_chkpt)}"
termination = "simple"
max_score = 0.99
min_steps = 150
max_steps = 150

{scoring_geom}
"""
    p_rl2 = CFG_PROD / "prod_trackC_rl_stage2.toml"
    p_rl2.write_text(rl2_txt, encoding="utf-8")
    cfgs["prod_trackC_rl_stage2"] = p_rl2
    return cfgs


def run_reinvent(name: str, cfg: Path, seed: int) -> dict:
    meta_path = cfg.parent / f"{name}_run_meta.json"
    if meta_path.exists():
        print(f"[SKIP-CACHED] {name}", flush=True)
        return json.loads(meta_path.read_text(encoding="utf-8"))
    log_file = cfg.parent / f"{name}.log"
    mon = GPUMonitor(interval=1.0)
    mon.start()
    t0 = time.perf_counter()
    cmd = [
        str(REINV_GPU_EXE),
        "-s", str(seed),
        "-d", "cuda",
        "-l", str(log_file),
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
        raise RuntimeError(f"REINVENT4 failed for {name}")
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


def compute_intdiv1(fps: list, max_sample: int = 500, seed: int = 20261221) -> float:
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


def vectorized_drugbank_percentiles(base_df: pd.DataFrame, drugbank_df: pd.DataFrame) -> pd.DataFrame:
    out = {}
    for col in base_df.columns:
        if col not in drugbank_df.columns:
            continue
        arr = np.asarray(drugbank_df[col].values, dtype=np.float64)
        scores = np.asarray(base_df[col].values, dtype=np.float64)
        if arr.size == 0 or np.isnan(arr).any():
            pct = np.full(scores.shape, np.nan, dtype=np.float64)
        else:
            sorted_a = np.sort(arr)
            n = int(sorted_a.size)
            nan_mask = np.isnan(scores)
            left = np.searchsorted(sorted_a, scores, side="left")
            right = np.searchsorted(sorted_a, scores, side="right")
            plus1 = (left < right).astype(np.int64)
            pct = (left + right + plus1) * (50.0 / n)
            if nan_mask.any():
                pct = pct.astype(np.float64, copy=False)
                pct[nan_mask] = np.nan
        out[f"{col}_drugbank_approved_percentile"] = pct
    return pd.DataFrame(out)


def compute_cns_mpo_5(mw: np.ndarray, logp: np.ndarray, logd: np.ndarray, tpsa: np.ndarray, hbd: np.ndarray) -> np.ndarray:
    def _ramp_down(x, lo, hi):
        return np.clip((hi - x) / (hi - lo), 0.0, 1.0)
    def _tpsa_score(x):
        up = np.clip((x - 20.0) / (40.0 - 20.0), 0.0, 1.0)
        dn = np.clip((120.0 - x) / (120.0 - 90.0), 0.0, 1.0)
        return np.where(x < 40.0, up, np.where(x <= 90.0, 1.0, dn))
    def _hbd_score(x):
        return np.where(x <= 0.5, 1.0, np.where(x <= 1.0, 0.75, np.where(x <= 2.0, 0.50, np.where(x <= 3.0, 0.25, 0.0))))
    return _ramp_down(mw, 360.0, 500.0) + _ramp_down(logp, 3.0, 5.0) + _ramp_down(logd, 2.0, 4.0) + _tpsa_score(tpsa) + _hbd_score(hbd)


def batch_post_predict(url: str, smiles: list[str], chunk_size: int = 1024) -> dict[str, list[float]]:
    merged: dict[str, list[float]] = {}
    for i in range(0, len(smiles), chunk_size):
        sub = smiles[i : i + chunk_size]
        res = post_json(url, {"smiles": sub})
        for k, v in res.items():
            if isinstance(v, list):
                merged.setdefault(k, []).extend(v)
    return merged


def main() -> None:
    EVAL_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    t_all0 = time.perf_counter()

    thresholds = load_exact_original_thresholds()
    cfgs = write_production_configs()

    # Save production manifest with seeds and config paths
    (MANIFESTS / "production_option1_seeds_manifest.json").write_text(
        json.dumps(
            {
                "created_utc": datetime.now(timezone.utc).isoformat(),
                "option": "Option 1 (Balanced Production + Pilot Integration, Track D excluded)",
                "adjustments_from_pilot": {
                    "mol2mol_learning_rate": "0.0001 -> 0.00005",
                    "diversity_filter_bucket_size": "10/15 -> 20",
                    "trackB_batch_size": "1 (180 mols/step, VRAM safe <=6.1 GB)",
                    "trackC_tl_epochs": "6 -> 15",
                    "trackC_rl_curriculum": "2-Stage Manual CL: Stage 1 (100 steps, arithmetic_mean) -> Stage 2 (150 steps, geometric_mean, use_checkpoint=true)",
                },
                "seeds": PROD_SEEDS,
                "exact_original_thresholds": thresholds,
                "gnina_docking_executed": False,
                "original_data_modified": False,
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    print("[1/5] Starting persistent BACE1 GNN + ADMET-AI GPU scoring daemons...", flush=True)
    p_bace = subprocess.Popen(
        [str(BACE_PY), str(SCRIPTS / "bace_gnn_daemon.py"), "--port", "18101"],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
    )
    p_admet = subprocess.Popen(
        [str(ADMET_PY), str(SCRIPTS / "admet_gpu_daemon.py"), "--port", "18102"],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
    )

    run_records: dict[str, dict] = {}
    try:
        wait_health("http://127.0.0.1:18101/health")
        wait_health("http://127.0.0.1:18102/health")

        print("[2/5] Running Option 1 Production RL across Track A1, A2, B1, B2, and C (TL + 2-Stage CL)...", flush=True)
        for name in [
            "prod_trackA1_m2m_scaffold",
            "prod_trackA2_m2m_scafgen",
            "prod_trackB1_m2m_mmp",
            "prod_trackB2_m2m_medsim",
            "prod_trackC_tl",
            "prod_trackC_rl_stage1",
            "prod_trackC_rl_stage2",
        ]:
            run_records[name] = run_reinvent(name, cfgs[name], PROD_SEEDS[name])

        print("[3/5] Integrating Pilot + Production outputs & running 4-tier ChEMBL 37 novelty audit...", flush=True)
        with gzip.open(INPUTS / "chembl37_novelty_index.pkl.gz", "rb") as f:
            idx_obj = pickle.load(f)

        fps_185 = [DataStructs.ExplicitBitVect(b) for b in idx_obj["fp_optionC185"]]
        fps_bace = (
            [DataStructs.ExplicitBitVect(b) for b in idx_obj["fp_bace_bench"]]
            + [DataStructs.ExplicitBitVect(b) for b in idx_obj["fp_bace_extval"]]
        )
        mfpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
        uncharger = rdMolStandardize.Uncharger()

        # Define all source CSVs (production + pilot)
        prod_sources = {
            "A1_Scaffold": [RUN_PROD / "prod_trackA1_m2m_scaffold" / "summary_1.csv"],
            "A2_ScafGen": [RUN_PROD / "prod_trackA2_m2m_scafgen" / "summary_1.csv"],
            "B1_MMP": [RUN_PROD / "prod_trackB1_m2m_mmp" / "summary_1.csv"],
            "B2_MedSim": [RUN_PROD / "prod_trackB2_m2m_medsim" / "summary_1.csv"],
            "C_DeNovo": [
                RUN_PROD / "prod_trackC_denovo" / "summary_stage1_1.csv",
                RUN_PROD / "prod_trackC_denovo" / "summary_stage2_1.csv",
            ],
        }
        pilot_sources = {
            "A1_Scaffold": [RUN_PILOT / "trackA1_m2m_scaffold" / "summary_1.csv"],
            "A2_ScafGen": [RUN_PILOT / "trackA2_m2m_scafgen" / "summary_1.csv"],
            "B1_MMP": [RUN_PILOT / "trackB1_m2m_mmp" / "summary_1.csv"],
            "B2_MedSim": [RUN_PILOT / "trackB2_m2m_medsim" / "summary_1.csv"],
            "C_DeNovo": [RUN_PILOT / "trackC_denovo" / "summary_1.csv"],
        }
        prod_wall_map = {
            "A1_Scaffold": run_records["prod_trackA1_m2m_scaffold"]["wall_seconds"],
            "A2_ScafGen": run_records["prod_trackA2_m2m_scafgen"]["wall_seconds"],
            "B1_MMP": run_records["prod_trackB1_m2m_mmp"]["wall_seconds"],
            "B2_MedSim": run_records["prod_trackB2_m2m_medsim"]["wall_seconds"],
            "C_DeNovo": round(
                run_records["prod_trackC_rl_stage1"]["wall_seconds"]
                + run_records["prod_trackC_rl_stage2"]["wall_seconds"],
                2,
            ),
        }
        prod_vram_map = {
            "A1_Scaffold": run_records["prod_trackA1_m2m_scaffold"]["gpu_stats"]["peak_vram_mib"],
            "A2_ScafGen": run_records["prod_trackA2_m2m_scafgen"]["gpu_stats"]["peak_vram_mib"],
            "B1_MMP": run_records["prod_trackB1_m2m_mmp"]["gpu_stats"]["peak_vram_mib"],
            "B2_MedSim": run_records["prod_trackB2_m2m_medsim"]["gpu_stats"]["peak_vram_mib"],
            "C_DeNovo": max(
                run_records["prod_trackC_rl_stage1"]["gpu_stats"]["peak_vram_mib"] or 0,
                run_records["prod_trackC_rl_stage2"]["gpu_stats"]["peak_vram_mib"] or 0,
            ),
        }

        # Extract reward curves for production runs & standardize all pilot + production SMILES
        reward_curves: dict[str, dict] = {}
        phase_track_raw_stats: dict[str, dict] = {}
        # Master deduplicated novel registry keyed by standardized parent SMILES
        novel_registry: dict[str, dict] = {}
        per_track_novel_sets: dict[str, dict[str, set[str]]] = {
            "production": defaultdict(set),
            "pilot": defaultdict(set),
            "integrated": defaultdict(set),
        }

        def ingest_phase(phase_name: str, src_dict: dict[str, list[Path]]):
            for tlabel, csv_list in src_dict.items():
                dfs = []
                step_offset = 0
                for ci, cp in enumerate(csv_list):
                    df_part = pd.read_csv(cp)
                    if "step" in df_part.columns:
                        df_part["_global_step"] = df_part["step"].astype(int) + step_offset
                        step_offset = int(df_part["_global_step"].max())
                    dfs.append(df_part)
                df_raw = pd.concat(dfs, ignore_index=True)
                smi_col = "SMILES" if "SMILES" in df_raw.columns else df_raw.columns[1]
                score_col = "Score" if "Score" in df_raw.columns else ("total_score" if "total_score" in df_raw.columns else None)

                if phase_name == "production" and score_col and "_global_step" in df_raw.columns:
                    grp = df_raw.groupby("_global_step")[score_col].agg(["mean", "max"])
                    reward_curves[tlabel] = {
                        "steps": [int(x) for x in grp.index.tolist()],
                        "mean_score": [round(float(v), 4) for v in grp["mean"].tolist()],
                        "max_score": [round(float(v), 4) for v in grp["max"].tolist()],
                    }

                n_raw = len(df_raw)
                n_valid = 0
                uniq_local: dict[str, dict] = {}
                for smi in df_raw[smi_col].tolist():
                    info = standardize_mol(smi, uncharger)
                    if info is None:
                        continue
                    n_valid += 1
                    if info["par_iso"] not in uniq_local:
                        uniq_local[info["par_iso"]] = info

                n_uniq = len(uniq_local)
                dups = Counter()
                n_strict_novel = 0
                for par_iso, info in uniq_local.items():
                    d_can = digest16(info["can_iso"])
                    d_par = digest16(par_iso)
                    ik14 = info["ik14"]
                    in_ch = (
                        (d_can in idx_obj["chembl37_can_digests"])
                        or (d_par in idx_obj["chembl37_par_digests"])
                        or (ik14 in idx_obj["chembl37_ik14"])
                    )
                    in_bench = (d_par in idx_obj["bace_bench_par_digests"]) or (ik14 in idx_obj["bace_bench_ik14"])
                    in_ext = (d_par in idx_obj["bace_extval_par_digests"]) or (ik14 in idx_obj["bace_extval_ik14"])
                    in_db = (d_par in idx_obj["drugbank_par_digests"]) or (ik14 in idx_obj["drugbank_ik14"])
                    in_185 = (d_par in idx_obj["optionC185_par_digests"]) or (ik14 in idx_obj["optionC185_ik14"])

                    if in_ch: dups["chembl37"] += 1
                    if in_bench: dups["bace_bench"] += 1
                    if in_ext: dups["bace_extval"] += 1
                    if in_db: dups["drugbank"] += 1
                    if in_185: dups["optionC185"] += 1

                    if not (in_ch or in_bench or in_ext or in_db or in_185) and info["single_frag"]:
                        n_strict_novel += 1
                        per_track_novel_sets[phase_name][tlabel].add(par_iso)
                        per_track_novel_sets["integrated"][tlabel].add(par_iso)
                        if par_iso not in novel_registry:
                            info["phases"] = {phase_name}
                            info["tracks"] = {tlabel}
                            info["first_phase"] = phase_name
                            info["first_track"] = tlabel
                            novel_registry[par_iso] = info
                        else:
                            novel_registry[par_iso]["phases"].add(phase_name)
                            novel_registry[par_iso]["tracks"].add(tlabel)

                phase_track_raw_stats[f"{phase_name}__{tlabel}"] = {
                    "phase": phase_name,
                    "track": tlabel,
                    "raw_generated": n_raw,
                    "valid_count": n_valid,
                    "validity_pct": round(100.0 * n_valid / max(1, n_raw), 2),
                    "unique_count": n_uniq,
                    "uniqueness_pct": round(100.0 * n_uniq / max(1, n_valid), 2),
                    "strict_novel_count": n_strict_novel,
                    "strict_novelty_pct": round(100.0 * n_strict_novel / max(1, n_uniq), 2),
                    "dup_breakdown": dict(dups),
                }

        ingest_phase("pilot", pilot_sources)
        ingest_phase("production", prod_sources)
        print(f"  -> Integrated deduplicated strict-novel pool: {len(novel_registry):,} unique compounds", flush=True)

        # Batch-score ALL integrated unique strict-novel molecules with exact BACE1 3-GNN + FULL 52 ADMET-AI + 52 DrugBank percentiles
        print("[4/5] Scoring integrated novel pool with exact BACE1 3-GNN + full 104-col ADMET-AI + AD...", flush=True)
        par_keys = sorted(novel_registry.keys())
        bace_res = batch_post_predict("http://127.0.0.1:18101/predict", par_keys, chunk_size=1024)
        admet_res = batch_post_predict("http://127.0.0.1:18102/predict_full", par_keys, chunk_size=1024)

        df_db = pd.read_csv(DRUGBANK_CSV)
        base_admet_cols = [c for c in admet_res.keys() if c not in ("admet_alert_pass", "valid_mask", "elapsed_ms")]
        base_admet_df = pd.DataFrame({c: admet_res[c] for c in base_admet_cols})
        pct_admet_df = vectorized_drugbank_percentiles(base_admet_df, df_db)

        # Applicability Domain fingerprints & similarities
        q_fps = [mfpgen.GetFingerprint(novel_registry[k]["mol"]) for k in par_keys]
        sim_185 = max_tanimoto_to_ref(q_fps, fps_185)
        sim_bace = max_tanimoto_to_ref(q_fps, fps_bace)

        cns_df = pd.read_csv(CNS_STATS_TSV, sep="\t").set_index("endpoint")
        cns_env = {
            ep: (float(cns_df.loc[ep, "CNS_P10"]), float(cns_df.loc[ep, "CNS_P90"]))
            for ep in ["molecular_weight", "logP", "tpsa", "hydrogen_bond_donors", "QED", "BBB_Martins", "AMES", "hERG", "Solubility_AqSolDB", "Caco2_Wang"]
        }

        bth = thresholds["bace_youden_exact"]
        mand = thresholds["admet_mandatory"]
        t1c = thresholds["admet_tier1"]

        gcn_s = np.asarray(bace_res["gcn_sigmoid_score"], dtype=np.float64)
        gat_s = np.asarray(bace_res["gat_sigmoid_score"], dtype=np.float64)
        afp_s = np.asarray(bace_res["attentivefp_sigmoid_score"], dtype=np.float64)
        gcn_act = (gcn_s >= bth["gcn"]).astype(int)
        gat_act = (gat_s >= bth["gat"]).astype(int)
        afp_act = (afp_s >= bth["attentivefp"]).astype(int)
        votes = gcn_act + gat_act + afp_act
        gnn_2of3 = (votes >= 2).astype(int)
        gnn_3of3 = (votes == 3).astype(int)
        gnn_mean = (gcn_s + gat_s + afp_s) / 3.0
        gnn_std = np.std(np.vstack([gcn_s, gat_s, afp_s]), axis=0)

        pass_mand = (
            (gnn_2of3 == 1)
            & (base_admet_df["BBB_Martins"].values >= mand["BBB_Martins_min_exact"])
            & (base_admet_df["AMES"].values < mand["AMES_max_exclusive_exact"])
            & (base_admet_df["PAINS_alert"].values == mand["PAINS_alert_eq"])
            & (base_admet_df["NIH_alert"].values == mand["NIH_alert_eq"])
            & (base_admet_df["Solubility_AqSolDB"].values >= mand["Solubility_AqSolDB_min"])
            & (base_admet_df["molecular_weight"].values <= mand["molecular_weight_max"])
            & (base_admet_df["tpsa"].values <= mand["tpsa_max"])
            & (base_admet_df["hydrogen_bond_donors"].values <= mand["hydrogen_bond_donors_max"])
            & (base_admet_df["logP"].values <= mand["logP_max"])
        )
        pass_tier1 = (
            pass_mand
            & (base_admet_df["hERG"].values < t1c["hERG_max_exclusive_exact"])
            & (base_admet_df["BRENK_alert"].values == t1c["BRENK_alert_eq"])
            & (base_admet_df["QED"].values >= t1c["QED_min"])
            & (base_admet_df["Caco2_Wang"].values >= t1c["Caco2_Wang_min_log10_cm_per_s"])
        )
        pass_tier2 = pass_mand & (~pass_tier1)

        # Auxiliary & warning annotations matching bace_admet_tier1_candidates.tsv.gz
        cns_mpo5 = compute_cns_mpo_5(
            base_admet_df["molecular_weight"].values,
            base_admet_df["logP"].values,
            base_admet_df["Lipophilicity_AstraZeneca"].values,
            base_admet_df["tpsa"].values,
            base_admet_df["hydrogen_bond_donors"].values,
        )
        herg_vals = base_admet_df["hERG"].values
        herg_tier = np.where(herg_vals < 0.50, "low_lt0.50", np.where(herg_vals < 0.70, "moderate_0.50_0.70", "high_ge0.70"))
        clintox_vals = base_admet_df["ClinTox"].values
        clintox_tier = np.where(clintox_vals < 0.30, "low_lt0.30", np.where(clintox_vals < 0.70, "moderate_0.30_0.70", "high_ge0.70"))
        warn_dili = (base_admet_df["DILI"].values >= 0.50).astype(int)
        warn_cyp_cnt = (base_admet_df[CYP_COLS].values >= 0.50).sum(axis=1)
        warn_tox21_cnt = (base_admet_df[TOX21_COLS].values >= 0.50).sum(axis=1)

        cns_in_10 = np.zeros(len(par_keys), dtype=np.float64)
        for ep, (lo, hi) in cns_env.items():
            v = base_admet_df[ep].values
            cns_in_10 += ((v >= lo) & (v <= hi)).astype(np.float64)
        cns_in_10 /= len(cns_env)

        ad_tier = np.where(sim_bace >= 0.40, "High_AD_ge0.40", np.where(sim_bace >= 0.25, "Moderate_AD_0.25_0.40", "Low_AD_lt0.25"))

        meta_rows = []
        for i, par in enumerate(par_keys):
            info = novel_registry[par]
            phases_str = "+".join(sorted(info["phases"]))
            tracks_sorted = sorted(info["tracks"])
            tracks_str = "|".join(tracks_sorted)
            in_A = int(any(t.startswith("A") for t in tracks_sorted))
            in_B = int(any(t.startswith("B") for t in tracks_sorted))
            in_C = int(any(t.startswith("C") for t in tracks_sorted))
            meta_rows.append({
                "denovo_id": f"DENOVO_{i+1:05d}",
                "canonical_smiles": par,
                "inchikey14": info["ik14"],
                "murcko_scaffold": info["murcko"],
                "generic_scaffold": info["generic"],
                "novel_scaf_vs_optionC185": int(bool(info["murcko"]) and (info["murcko"] not in idx_obj["optionC185_scaffolds_murcko"])),
                "novel_scaf_vs_chembl_ro5": int(bool(info["murcko"]) and (info["murcko"] not in idx_obj["chembl_ro5_scaffolds"])),
                "origin_phase": phases_str,
                "origin_tracks": tracks_str,
                "primary_track": tracks_sorted[0],
                "in_trackA": in_A,
                "in_trackB": in_B,
                "in_trackC": in_C,
                "sa_score": round(info["sa_score"], 4),
                "organic7": int(info["organic7"]),
                "nn_tan_optionC185": round(float(sim_185[i]), 4),
                "nn_tan_bace_ref7393": round(float(sim_bace[i]), 4),
                "ad_tier_bace": ad_tier[i],
                "cns_p10_p90_core10_frac": round(float(cns_in_10[i]), 3),
                "gcn_sigmoid_score": float(gcn_s[i]),
                "gcn_active": int(gcn_act[i]),
                "gat_sigmoid_score": float(gat_s[i]),
                "gat_active": int(gat_act[i]),
                "attentivefp_sigmoid_score": float(afp_s[i]),
                "attentivefp_active": int(afp_act[i]),
                "bace_mean_sigmoid": round(float(gnn_mean[i]), 6),
                "bace_gnn_std": round(float(gnn_std[i]), 6),
                "positive_model_votes": int(votes[i]),
                "consensus_2_of_3_active": int(gnn_2of3[i]),
                "consensus_3_of_3_active": int(gnn_3of3[i]),
                "pass_admet_mandatory": int(pass_mand[i]),
                "pass_admet_tier1": int(pass_tier1[i]),
                "candidate_tier": "Tier1" if pass_tier1[i] else ("Tier2" if pass_tier2[i] else "Rejected"),
                "cns_mpo_5": round(float(cns_mpo5[i]), 4),
                "herg_risk_tier": herg_tier[i],
                "clintox_tier": clintox_tier[i],
                "warning_dili_ge05": int(warn_dili[i]),
                "warning_cyp_ge05_count": int(warn_cyp_cnt[i]),
                "warning_tox21_ge05_count": int(warn_tox21_cnt[i]),
            })

        df_master = pd.concat([pd.DataFrame(meta_rows), base_admet_df, pct_admet_df], axis=1)
        df_t1 = df_master[df_master["pass_admet_tier1"] == 1].copy()
        df_t2 = df_master[df_master["candidate_tier"] == "Tier2"].copy()

        df_master.to_csv(EVAL_DIR / "denovo_integrated_all_novel.tsv.gz", sep="\t", index=False, compression="gzip")
        df_t1.to_csv(EVAL_DIR / "denovo_tier1_candidates.tsv.gz", sep="\t", index=False, compression="gzip")
        df_t1.to_csv(EVAL_DIR / "denovo_tier1_candidates.tsv", sep="\t", index=False)
        df_t2.to_csv(EVAL_DIR / "denovo_tier2_candidates.tsv.gz", sep="\t", index=False, compression="gzip")

        # Track-by-track efficiency & comparison table (Production alone + Integrated Pilot+Production)
        par_to_idx = {k: i for i, k in enumerate(par_keys)}
        track_order = ["A1_Scaffold", "A2_ScafGen", "B1_MMP", "B2_MedSim", "C_DeNovo"]
        track_rows = []
        for tlabel in track_order:
            pstat = phase_track_raw_stats[f"production__{tlabel}"]
            p_set = per_track_novel_sets["production"][tlabel]
            i_set = per_track_novel_sets["integrated"][tlabel]
            p_idx = [par_to_idx[k] for k in p_set]
            i_idx = [par_to_idx[k] for k in i_set]
            sub_p = df_master.iloc[p_idx]
            sub_i = df_master.iloc[i_idx]
            sub_p_t1 = sub_p[sub_p["pass_admet_tier1"] == 1]
            sub_i_t1 = sub_i[sub_i["pass_admet_tier1"] == 1]
            intdiv_p = compute_intdiv1([q_fps[j] for j in p_idx])
            wall_min = prod_wall_map[tlabel] / 60.0
            track_rows.append({
                "track": tlabel,
                "prod_wall_seconds": prod_wall_map[tlabel],
                "prod_peak_vram_mib": prod_vram_map[tlabel],
                "prod_raw_generated": pstat["raw_generated"],
                "prod_validity_pct": pstat["validity_pct"],
                "prod_uniqueness_pct": pstat["uniqueness_pct"],
                "prod_strict_novel": pstat["strict_novel_count"],
                "prod_strict_novelty_pct": pstat["strict_novelty_pct"],
                "prod_gnn2_pct": round(100.0 * sub_p["consensus_2_of_3_active"].mean(), 1) if len(sub_p) else 0.0,
                "prod_gnn3_pct": round(100.0 * sub_p["consensus_3_of_3_active"].mean(), 1) if len(sub_p) else 0.0,
                "prod_mandatory_count": int(sub_p["pass_admet_mandatory"].sum()),
                "prod_tier1_count": len(sub_p_t1),
                "prod_tier1_pct": round(100.0 * len(sub_p_t1) / max(1, len(sub_p)), 1),
                "prod_tier1_gnn3_count": int(sub_p_t1["consensus_3_of_3_active"].sum()),
                "prod_tier1_per_min": round(len(sub_p_t1) / max(1e-6, wall_min), 1),
                "prod_novel_scaf_vs185": int(sub_p[sub_p["novel_scaf_vs_optionC185"] == 1]["murcko_scaffold"].replace("", np.nan).nunique()),
                "prod_tier1_unique_scaf": int(sub_p_t1["murcko_scaffold"].replace("", np.nan).nunique()),
                "prod_intdiv1": intdiv_p,
                "prod_nn_tan_185_med": round(float(sub_p["nn_tan_optionC185"].median()), 4) if len(sub_p) else None,
                "prod_nn_tan_bace_med": round(float(sub_p["nn_tan_bace_ref7393"].median()), 4) if len(sub_p) else None,
                "prod_sa_med": round(float(sub_p["sa_score"].median()), 3) if len(sub_p) else None,
                "integ_strict_novel": len(sub_i),
                "integ_tier1_count": len(sub_i_t1),
                "integ_tier1_gnn3_count": int(sub_i_t1["consensus_3_of_3_active"].sum()),
                "integ_tier1_unique_scaf": int(sub_i_t1["murcko_scaffold"].replace("", np.nan).nunique()),
            })
        df_track = pd.DataFrame(track_rows)
        df_track.to_csv(EVAL_DIR / "production_metrics_by_track.tsv", sep="\t", index=False)

        # Global integrated counts + exact docking time estimates (NO GNINA execution!)
        n_t1 = int(len(df_t1))
        n_t1_gnn3 = int(df_t1["consensus_3_of_3_active"].sum())
        n_t1_prod_only = int((df_t1["origin_phase"] == "production").sum())
        n_t1_pilot_only = int((df_t1["origin_phase"] == "pilot").sum())
        n_t1_both = int((df_t1["origin_phase"] == "pilot+production").sum())

        # Exact empirical speeds from prior Tier 1 4,367 (5HU1) & Union 306 (4DJV)
        sec_per_cpd_5hu1 = 5.60   # 5.06s GNINA GPU + 0.54s RDKit/OpenBabel pH5 prep
        sec_per_cpd_4djv = 5.16   # same SDF instances reused
        dock_est = {
            "empirical_rates": {
                "5HU1_sec_per_compound_incl_prep": sec_per_cpd_5hu1,
                "4DJV_sec_per_compound_reuse_sdf": sec_per_cpd_4djv,
                "source_5HU1": "experiment/tier1_docking_5HU1_ASP289H/tier1_5HU1_ASP289H_summary.json (4,367 cpds = 6.82h)",
                "source_4DJV": "experiment/tier1_crossdock_4DJV/tier1_4DJV_crossdock_summary.json (306 cpds = 26.31m)",
            },
            "all_integrated_tier1": {
                "count": n_t1,
                "exceeds_1000_gate": bool(n_t1 > 1000),
                "est_5HU1_minutes": round(n_t1 * sec_per_cpd_5hu1 / 60.0, 1),
                "est_5HU1_hours": round(n_t1 * sec_per_cpd_5hu1 / 3600.0, 2),
                "est_4DJV_top10pct_minutes": round(max(100, int(0.10 * n_t1)) * sec_per_cpd_4djv / 60.0, 1),
            },
            "tier1_gnn3_unanimous_subset": {
                "count": n_t1_gnn3,
                "est_5HU1_minutes": round(n_t1_gnn3 * sec_per_cpd_5hu1 / 60.0, 1),
                "est_5HU1_hours": round(n_t1_gnn3 * sec_per_cpd_5hu1 / 3600.0, 2),
            },
            "tier1_novel_scaf_vs185_and_gnn3": {
                "count": int(df_t1[(df_t1["consensus_3_of_3_active"] == 1) & (df_t1["novel_scaf_vs_optionC185"] == 1)].shape[0]),
                "est_5HU1_hours": round(
                    int(df_t1[(df_t1["consensus_3_of_3_active"] == 1) & (df_t1["novel_scaf_vs_optionC185"] == 1)].shape[0])
                    * sec_per_cpd_5hu1 / 3600.0,
                    2,
                ),
            },
        }

        summary = {
            "completed_utc": datetime.now(timezone.utc).isoformat(),
            "gnina_docking_executed": False,
            "original_data_modified": False,
            "production_rl_wall_seconds": round(sum(prod_wall_map.values()) + run_records["prod_trackC_tl"]["wall_seconds"], 2),
            "production_rl_wall_minutes": round((sum(prod_wall_map.values()) + run_records["prod_trackC_tl"]["wall_seconds"]) / 60.0, 2),
            "trackC_tl_15ep": run_records["prod_trackC_tl"],
            "trackC_rl_stage1": run_records["prod_trackC_rl_stage1"],
            "trackC_rl_stage2": run_records["prod_trackC_rl_stage2"],
            "integrated_totals": {
                "total_unique_strict_novel": int(len(df_master)),
                "from_pilot_only": int((df_master["origin_phase"] == "pilot").sum()),
                "from_production_only": int((df_master["origin_phase"] == "production").sum()),
                "from_both": int((df_master["origin_phase"] == "pilot+production").sum()),
                "unique_murcko_scaffolds": int(df_master["murcko_scaffold"].replace("", np.nan).nunique()),
                "unique_generic_scaffolds": int(df_master["generic_scaffold"].replace("", np.nan).nunique()),
                "novel_scaffolds_vs_optionC185": int(df_master[df_master["novel_scaf_vs_optionC185"] == 1]["murcko_scaffold"].replace("", np.nan).nunique()),
                "novel_scaffolds_vs_chembl_ro5": int(df_master[df_master["novel_scaf_vs_chembl_ro5"] == 1]["murcko_scaffold"].replace("", np.nan).nunique()),
                "pass_gnn2": int(df_master["consensus_2_of_3_active"].sum()),
                "pass_gnn3": int(df_master["consensus_3_of_3_active"].sum()),
                "pass_admet_mandatory_tier1_plus_2": int(df_master["pass_admet_mandatory"].sum()),
                "pass_admet_tier1": n_t1,
                "pass_admet_tier2": int(len(df_t2)),
                "tier1_from_pilot_only": n_t1_pilot_only,
                "tier1_from_production_only": n_t1_prod_only,
                "tier1_from_both": n_t1_both,
                "tier1_gnn3_count": n_t1_gnn3,
                "tier1_unique_murcko_scaffolds": int(df_t1["murcko_scaffold"].replace("", np.nan).nunique()),
                "tier1_novel_scaffolds_vs_optionC185": int(df_t1[df_t1["novel_scaf_vs_optionC185"] == 1]["murcko_scaffold"].replace("", np.nan).nunique()),
                "tier1_novel_scaffolds_vs_chembl_ro5": int(df_t1[df_t1["novel_scaf_vs_chembl_ro5"] == 1]["murcko_scaffold"].replace("", np.nan).nunique()),
                "tier1_by_major_track": {
                    "Track_A_ScaffoldHop": int(df_t1["in_trackA"].sum()),
                    "Track_B_MMP_MedSim": int(df_t1["in_trackB"].sum()),
                    "Track_C_DeNovo": int(df_t1["in_trackC"].sum()),
                },
                "tier1_ad_breakdown": df_t1["ad_tier_bace"].value_counts().to_dict(),
                "tier1_herg_lt05_pct": round(float((df_t1["hERG"] < 0.50).mean() * 100.0), 1) if n_t1 else 0.0,
                "tier1_sa_median": round(float(df_t1["sa_score"].median()), 3) if n_t1 else None,
                "tier1_sa_le45_pct": round(float((df_t1["sa_score"] <= 4.5).mean() * 100.0), 1) if n_t1 else 0.0,
                "tier1_cns_p10_p90_core10_mean_pct": round(float(df_t1["cns_p10_p90_core10_frac"].mean() * 100.0), 1) if n_t1 else 0.0,
            },
            "docking_time_projection": dock_est,
            "track_metrics": track_rows,
            "reward_curves_production": reward_curves,
            "total_script_wall_seconds": round(time.perf_counter() - t_all0, 2),
        }
        (EVAL_DIR / "integrated_production_summary.json").write_text(
            json.dumps(summary, indent=2), encoding="utf-8"
        )

        # [5/5] Render 3 Publication-Grade 300 DPI Figures
        print("[5/5] Rendering 3 publication-grade 300 DPI comparison figures...", flush=True)
        df185 = pd.read_csv(FINAL_185, sep="\t")
        df_cns = df_db[df_db["atc_name_1"].fillna("").str.contains("NERVOUS SYSTEM", case=False)]
        t_colors = {
            "A1_Scaffold": "#1f77b4",
            "A2_ScafGen": "#17becf",
            "B1_MMP": "#ff7f0e",
            "B2_MedSim": "#d62728",
            "C_DeNovo": "#2ca02c",
        }

        # --- Figure P1: RL Learning Curves + Track Efficiency + Pilot-vs-Production ---
        fig, axes = plt.subplots(2, 2, figsize=(15.2, 10.6), dpi=300)
        fig.suptitle(
            "REINVENT4 Option 1 Production RL: Learning Dynamics, Track Efficiency & Tier 1 Yield",
            fontsize=14, fontweight="bold", y=0.98,
        )

        # P1-A: Mol2Mol Tracks A/B learning curves
        ax = axes[0, 0]
        for k in ["A1_Scaffold", "A2_ScafGen", "B1_MMP", "B2_MedSim"]:
            rc = reward_curves[k]
            ax.plot(rc["steps"], rc["mean_score"], marker="o", ms=3.5, lw=2.0, color=t_colors[k], label=k)
        ax.set_title("A. Mol2Mol Production RL Reward (rate=5e-5, bucket=20)", fontweight="bold")
        ax.set_xlabel("RL Step")
        ax.set_ylabel("Mean Geometric Score [0-1]")
        ax.set_ylim(0.15, 0.58)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8.5, loc="upper right")

        # P1-B: Track C 2-Stage Curriculum Learning curve (250 steps)
        ax = axes[0, 1]
        rc_c = reward_curves["C_DeNovo"]
        ax.plot(rc_c["steps"], rc_c["mean_score"], lw=2.0, color="#2ca02c", label="Mean Score")
        ax.plot(rc_c["steps"], rc_c["max_score"], lw=1.2, ls="--", alpha=0.65, color="#145a32", label="Step Max Score")
        ax.axvline(100.5, color="#b22222", ls="--", lw=1.4, label="Stage 1 (Arith) -> Stage 2 (Geom)")
        ax.set_title("B. Track C De Novo 2-Stage Curriculum RL (TL 15ep -> 250 Steps)", fontweight="bold")
        ax.set_xlabel("Cumulative RL Step")
        ax.set_ylabel("Composite Reward [0-1]")
        ax.set_ylim(0.0, 1.05)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8.5, loc="lower right")

        # P1-C: Track Funnel (Validity, Strict Novelty, GNN 2/3, Tier 1 %)
        ax = axes[1, 0]
        x = np.arange(len(track_order))
        w = 0.20
        ax.bar(x - 1.5 * w, df_track["prod_validity_pct"], w, label="Validity (%)", color="#4c72b0")
        ax.bar(x - 0.5 * w, df_track["prod_strict_novelty_pct"], w, label="Strict Novelty (%)", color="#55a868")
        ax.bar(x + 0.5 * w, df_track["prod_gnn2_pct"], w, label="BACE1 GNN 2/3 (%)", color="#dd8452")
        ax.bar(x + 1.5 * w, df_track["prod_tier1_pct"], w, label="Exact Tier 1 (%)", color="#c44e52")
        ax.set_xticks(x)
        ax.set_xticklabels(track_order, fontsize=8.5)
        ax.set_ylim(0, 118)
        ax.set_ylabel("Percentage (%)")
        ax.set_title("C. Production Validity, ChEMBL 37 Novelty & Tier 1 Conversion", fontweight="bold")
        ax.grid(axis="y", alpha=0.25)
        ax.legend(fontsize=8, ncol=2, loc="upper right")

        # P1-D: Integrated Tier 1 Count & Tier 1 Scaffolds + Efficiency (Tier1/min)
        ax = axes[1, 1]
        b1 = ax.bar(x - 0.18, df_track["integ_tier1_count"], 0.35, color="#3b75af", label="Integrated Tier 1 Count")
        b2 = ax.bar(x + 0.18, df_track["integ_tier1_unique_scaf"], 0.35, color="#55a868", label="Tier 1 Unique Scaffolds")
        ax.set_xticks(x)
        ax.set_xticklabels(track_order, fontsize=8.5)
        ax.set_ylabel("Compounds / Unique Scaffolds")
        ax.set_ylim(0, max(df_track["integ_tier1_count"].max(), 50) * 1.24)
        ax.set_title("D. Integrated (Pilot + Prod) Tier 1 Yield & Scaffold Diversity", fontweight="bold")
        ax.grid(axis="y", alpha=0.25)
        for b in b1:
            ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 8, f"{int(b.get_height())}", ha="center", va="bottom", fontsize=8, fontweight="bold")
        for b in b2:
            ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 8, f"{int(b.get_height())}", ha="center", va="bottom", fontsize=8)
        ax.legend(fontsize=8.5, loc="upper right")

        plt.tight_layout(rect=[0, 0, 1, 0.95])
        fig.savefig(FIG_DIR / "fig_P1_rl_learning_curves_and_track_efficiency.png", dpi=300)
        plt.close(fig)

        # --- Figure P2: Chemical Space Expansion (2D Morgan SVD/PCA) & Exploration Radius ---
        def fp_to_np(fps_list):
            arr = np.zeros((len(fps_list), 2048), dtype=np.float32)
            for idx_i, fp in enumerate(fps_list):
                DataStructs.ConvertToNumpyArray(fp, arr[idx_i])
            return arr

        rng = np.random.default_rng(20261221)
        bace_sub_idx = rng.choice(len(fps_bace), size=min(1500, len(fps_bace)), replace=False)
        X_bace = fp_to_np([fps_bace[i] for i in bace_sub_idx])
        X_185 = fp_to_np(fps_185)
        t1_indices = df_master.index[df_master["pass_admet_tier1"] == 1].tolist()
        X_t1 = fp_to_np([q_fps[i] for i in t1_indices])

        X_all = np.vstack([X_bace, X_185, X_t1])
        X_mean = X_all.mean(axis=0, keepdims=True)
        Xc = X_all - X_mean
        U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
        coords = Xc @ Vt[:2].T
        var_exp = (S[:2] ** 2) / np.sum(S ** 2) * 100.0

        c_bace = coords[: len(X_bace)]
        c_185 = coords[len(X_bace) : len(X_bace) + len(X_185)]
        c_t1 = coords[len(X_bace) + len(X_185) :]

        fig, axes = plt.subplots(1, 2, figsize=(15.4, 6.8), dpi=300)
        fig.suptitle(
            "Chemical Space Expansion: BACE1 Experimental Reference vs ChEMBL Option C (185) vs REINVENT4 Novel Tier 1",
            fontsize=13.5, fontweight="bold", y=0.98,
        )
        ax = axes[0]
        ax.scatter(c_bace[:, 0], c_bace[:, 1], s=10, c="#c7c7c7", alpha=0.45, label=f"BACE1 Exp Ref (sample n={len(X_bace)})", rasterized=True)
        t1_primary = df_t1["primary_track"].values
        for tk in ["B1_MMP", "B2_MedSim", "A1_Scaffold", "A2_ScafGen", "C_DeNovo"]:
            m = t1_primary == tk
            if m.any():
                ax.scatter(c_t1[m, 0], c_t1[m, 1], s=16, c=t_colors[tk], alpha=0.72, label=f"Novel Tier 1: {tk} (n={int(m.sum())})", rasterized=True)
        ax.scatter(c_185[:, 0], c_185[:, 1], s=32, c="black", marker="^", edgecolors="white", linewidths=0.4, zorder=5, label="ChEMBL Option C Seeds (n=185)")
        ax.set_xlabel(f"Morgan-2048 PC1 ({var_exp[0]:.1f}% var)")
        ax.set_ylabel(f"Morgan-2048 PC2 ({var_exp[1]:.1f}% var)")
        ax.set_title("A. 2D Morgan Fingerprint PCA Chemical Space Projection", fontweight="bold")
        ax.grid(alpha=0.22)
        ax.legend(fontsize=8, loc="best", frameon=True)

        # Panel B: Exploration radius (NN-Tanimoto to Option C 185 vs BACE1 Ref 7,393)
        ax = axes[1]
        for tk in track_order:
            sub = df_t1[df_t1["primary_track"] == tk]
            if len(sub) == 0:
                continue
            ax.scatter(
                sub["nn_tan_optionC185"],
                sub["nn_tan_bace_ref7393"],
                s=18, c=t_colors[tk], alpha=0.65,
                label=f"{tk} (n={len(sub)}, med 185={sub['nn_tan_optionC185'].median():.2f})",
                rasterized=True,
            )
        ax.axhline(0.40, color="#2ca02c", ls="--", lw=1.1, label="High AD vs BACE Ref (>=0.40)")
        ax.axhline(0.25, color="#d62728", ls=":", lw=1.1, label="Low AD Boundary (<0.25)")
        ax.set_xlabel("Max Tanimoto Similarity to ChEMBL Option C Seeds (185)")
        ax.set_ylabel("Max Tanimoto Similarity to BACE1 Experimental Ref (7,393)")
        ax.set_title("B. Exploration Radius vs BACE1 Applicability Domain (Novel Tier 1)", fontweight="bold")
        ax.set_xlim(0.08, 1.0)
        ax.set_ylim(0.12, 0.55)
        ax.grid(alpha=0.22)
        ax.legend(fontsize=8, loc="upper left", frameon=True)

        plt.tight_layout(rect=[0, 0, 1, 0.94])
        fig.savefig(FIG_DIR / "fig_P2_chemical_space_expansion_pca_and_scaffolds.png", dpi=300)
        plt.close(fig)

        # --- Figure P3: Property & AD Parity (Novel Tier 1 vs Option C 185 vs CNS 388) ---
        fig, axes = plt.subplots(2, 4, figsize=(16.5, 8.6), dpi=300)
        fig.suptitle(
            f"Property & Safety Parity: REINVENT4 Integrated Novel Tier 1 (n={n_t1:,}) vs Option C (185) vs CNS Approved (388)",
            fontsize=13.5, fontweight="bold", y=0.98,
        )
        opt185_sa = np.array([float(sascorer.calculateScore(Chem.MolFromSmiles(s))) for s in df185["canonical_smiles"]])
        cns_sa = np.array([float(sascorer.calculateScore(Chem.MolFromSmiles(s))) for s in df_cns["smiles"].dropna() if Chem.MolFromSmiles(s) is not None])
        panels = [
            ("BBB_Martins", "BBB_Martins [prob]", 0.7518613934516907, "Mand >=0.752"),
            ("AMES", "AMES [prob]", 0.48056650161743164, "Mand <0.481"),
            ("hERG", "hERG [prob]", 0.7394779920578003, "Tier1 <0.739"),
            ("QED", "QED [0-1]", 0.50, "Tier1 >=0.50"),
            ("molecular_weight", "Molecular Weight [Da]", 500.0, "Mand <=500"),
            ("tpsa", "TPSA [A^2]", 90.0, "Mand <=90"),
            ("SA_SCORE", "Ertl SA Score (lower=easier)", 4.5, "Ref <=4.5"),
            ("BACE_GNN", "BACE1 3-GNN Mean Sigmoid", 0.3058, "Mean Youden ~0.31"),
        ]
        for ax, (col, title, cut, cut_lbl) in zip(axes.flat, panels):
            if col == "SA_SCORE":
                data = [cns_sa, opt185_sa, df_t1["sa_score"].values, df_t1[df_t1["in_trackA"] == 1]["sa_score"].values, df_t1[df_t1["in_trackC"] == 1]["sa_score"].values]
                lbls = ["CNS\n388", "Opt C\n185", "All T1\nNovel", "Track A\nT1", "Track C\nT1"]
            elif col == "BACE_GNN":
                opt185_gnn = (df185["gcn_sigmoid_score"] + df185["gat_sigmoid_score"] + df185["attentivefp_sigmoid_score"]) / 3.0
                data = [opt185_gnn.values, df_t1["bace_mean_sigmoid"].values, df_t1[df_t1["in_trackA"] == 1]["bace_mean_sigmoid"].values, df_t1[df_t1["in_trackB"] == 1]["bace_mean_sigmoid"].values, df_t1[df_t1["in_trackC"] == 1]["bace_mean_sigmoid"].values]
                lbls = ["Opt C\n185", "All T1\nNovel", "Track A\nT1", "Track B\nT1", "Track C\nT1"]
            else:
                data = [df_cns[col].values, df185[col].values, df_t1[col].values, df_t1[df_t1["in_trackA"] == 1][col].values, df_t1[df_t1["in_trackC"] == 1][col].values]
                lbls = ["CNS\n388", "Opt C\n185", "All T1\nNovel", "Track A\nT1", "Track C\nT1"]
            # Handle empty Track C slice cleanly if ever 0
            clean_data = [d if len(d) > 0 else np.array([np.nan]) for d in data]
            bp = ax.boxplot(clean_data, tick_labels=lbls, patch_artist=True, showfliers=False)
            pcols = ["#2a9d8f", "#e76f51", "#3b75af", "#17becf", "#2ca02c"]
            for patch, c in zip(bp["boxes"], pcols):
                patch.set_facecolor(c)
                patch.set_alpha(0.68)
            ax.axhline(cut, color="#b22222", ls="--", lw=1.2, label=cut_lbl)
            ax.set_title(title, fontsize=10, fontweight="bold")
            ax.tick_params(axis="x", labelsize=8)
            ax.grid(axis="y", alpha=0.22)
            ax.legend(fontsize=7.5, loc="best")

        plt.tight_layout(rect=[0, 0, 1, 0.94])
        fig.savefig(FIG_DIR / "fig_P3_property_and_ad_parity_vs_optionC185.png", dpi=300)
        plt.close(fig)

        print(f"[DONE] Option 1 Production RL + Pilot Integration completed in {summary['total_script_wall_seconds']:.1f}s!")
        print(json.dumps({"integrated_totals": summary["integrated_totals"], "docking_time_projection": dock_est}, indent=2))
    finally:
        p_bace.terminate()
        p_admet.terminate()
        p_bace.wait(timeout=10)
        p_admet.wait(timeout=10)


if __name__ == "__main__":
    main()
