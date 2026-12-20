"""Persistent local HTTP scoring daemon for ADMET-AI GPU (admet-gpu-env, RTX 4060).

Loads all 10 Chemprop MPNN models onto CUDA once (identical pre-collated inference
to experiment/admet_full_screen.py) plus RDKit PAINS/NIH/BRENK catalogs for rapid
batch scoring inside REINVENT4 ExternalProcess.
"""
from __future__ import annotations

import argparse
import json
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import numpy as np
import torch
from admet_ai import ADMETModel
from admet_ai.constants import DEFAULT_DRUGBANK_PATH, DEFAULT_MODELS_DIR
from chemprop.data import MoleculeDatapoint, MoleculeDataset
from chemprop.data.dataloader import build_dataloader
from rdkit import Chem, rdBase
from rdkit.Chem.Crippen import MolLogP
from rdkit.Chem.Descriptors import MolWt
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from rdkit.Chem.QED import qed
from rdkit.Chem.rdMolDescriptors import (
    CalcNumAtomStereoCenters,
    CalcNumHBA,
    CalcNumHBD,
    CalcTPSA,
)

rdBase.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[3]
TIER_SUMMARY = ROOT / "experiment" / "bace_admet_tier_selection_summary.json"

RL_TASKS = ("BBB_Martins", "AMES", "hERG", "Solubility_AqSolDB", "Caco2_Wang")


class AdmetGPUService:
    def __init__(self, infer_batch: int = 512) -> None:
        t0 = time.perf_counter()
        if not torch.cuda.is_available():
            raise RuntimeError("CUDA GPU required for admet_gpu_daemon.")
        self.device = torch.device("cuda")
        self.infer_batch = infer_batch
        self.lock = threading.Lock()

        # Load exact pre-rounding thresholds from original tier selection summary
        tier_meta = json.loads(TIER_SUMMARY.read_text(encoding="utf-8"))
        self.thresholds = {
            "BBB_Martins_min": float(tier_meta["thresholds_full_precision"]["BBB_Martins_min"]),
            "AMES_max": float(tier_meta["thresholds_full_precision"]["AMES_max"]),
            "hERG_tier1_max": float(tier_meta["thresholds_full_precision"]["hERG_tier1_max"]),
        } if "thresholds_full_precision" in tier_meta else {}

        self.model = ADMETModel(
            models_dir=DEFAULT_MODELS_DIR,
            include_physchem=True,
            drugbank_path=DEFAULT_DRUGBANK_PATH,
            atc_code=None,
            num_workers=0,
        )
        for models in self.model.model_lists:
            for m in models:
                m.to(self.device)
                m.eval()

        self.task_lists = self.model.task_lists
        self.model_lists = self.model.model_lists
        self.admet_task_cols = [t for tasks in self.task_lists for t in tasks]

        # Build exact RDKit FilterCatalogs matching admet_ai.physchem
        p_pains = FilterCatalogParams()
        p_pains.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
        self.cat_pains = FilterCatalog(p_pains)

        p_brenk = FilterCatalogParams()
        p_brenk.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
        self.cat_brenk = FilterCatalog(p_brenk)

        p_nih = FilterCatalogParams()
        p_nih.AddCatalog(FilterCatalogParams.FilterCatalogs.NIH)
        self.cat_nih = FilterCatalog(p_nih)

        self.load_seconds = round(time.perf_counter() - t0, 3)

    def _run_gpu(self, mols: list[Chem.Mol]) -> dict[str, np.ndarray]:
        data_points = [MoleculeDatapoint(mol=m) for m in mols]
        dataset = MoleculeDataset(data=data_points)
        dl = build_dataloader(
            dataset=dataset,
            batch_size=self.infer_batch,
            num_workers=0,
            shuffle=False,
        )
        batches = list(dl)
        task_to_preds: dict[str, np.ndarray] = {}
        with self.lock, torch.inference_mode():
            gpu_batches = []
            for b in batches:
                b.bmg.to(self.device)
                v_d = b.V_d.to(self.device) if b.V_d is not None else None
                x_d = b.X_d.to(self.device) if b.X_d is not None else None
                gpu_batches.append((b.bmg, v_d, x_d))

            for tasks, models in zip(self.task_lists, self.model_lists):
                ensemble_outs = []
                for m in models:
                    batch_outs = [m(bmg, v_d, x_d).cpu() for (bmg, v_d, x_d) in gpu_batches]
                    ensemble_outs.append(torch.cat(batch_outs, dim=0))
                mean_preds = torch.stack(ensemble_outs, dim=0).mean(dim=0).numpy()
                for i, task in enumerate(tasks):
                    task_to_preds[task] = mean_preds[:, i]
            del gpu_batches
        return task_to_preds

    def predict(self, smiles_list: list[str], full: bool = False) -> dict[str, list[float]]:
        n = len(smiles_list)
        valid_indices: list[int] = []
        valid_mols: list[Chem.Mol] = []
        for idx, smi in enumerate(smiles_list):
            if not smi:
                continue
            mol = Chem.MolFromSmiles(smi)
            if mol is not None and mol.GetNumAtoms() > 0:
                valid_indices.append(idx)
                valid_mols.append(mol)

        # Safe defaults for invalid SMILES (worst-case values so RL never rewards invalids)
        defaults = {
            "BBB_Martins": 0.0,
            "AMES": 1.0,
            "hERG": 1.0,
            "Solubility_AqSolDB": -10.0,
            "Caco2_Wang": -8.0,
            "PAINS_alert": 1.0,
            "BRENK_alert": 1.0,
            "NIH_alert": 1.0,
            "admet_alert_pass": 0.0,
            "valid_mask": 0.0,
        }
        if full:
            cols = (
                [
                    "molecular_weight",
                    "logP",
                    "hydrogen_bond_acceptors",
                    "hydrogen_bond_donors",
                    "Lipinski",
                    "QED",
                    "stereo_centers",
                    "tpsa",
                    "PAINS_alert",
                    "BRENK_alert",
                    "NIH_alert",
                ]
                + self.admet_task_cols
                + ["admet_alert_pass", "valid_mask"]
            )
            out = {c: [float("nan")] * n for c in cols}
            out["valid_mask"] = [0.0] * n
            out["admet_alert_pass"] = [0.0] * n
        else:
            out = {k: [v] * n for k, v in defaults.items()}

        if not valid_mols:
            return out

        task_preds = self._run_gpu(valid_mols)

        for j, orig_idx in enumerate(valid_indices):
            mol = valid_mols[j]
            pains = len(self.cat_pains.GetMatches(mol))
            brenk = len(self.cat_brenk.GetMatches(mol))
            nih = len(self.cat_nih.GetMatches(mol))
            out["PAINS_alert"][orig_idx] = float(pains)
            out["BRENK_alert"][orig_idx] = float(brenk)
            out["NIH_alert"][orig_idx] = float(nih)
            out["admet_alert_pass"][orig_idx] = 1.0 if (pains == 0 and brenk == 0 and nih == 0) else 0.0
            out["valid_mask"][orig_idx] = 1.0

            if full:
                mw = float(MolWt(mol))
                lp = float(MolLogP(mol))
                hba = float(CalcNumHBA(mol))
                hbd = float(CalcNumHBD(mol))
                out["molecular_weight"][orig_idx] = mw
                out["logP"][orig_idx] = lp
                out["hydrogen_bond_acceptors"][orig_idx] = hba
                out["hydrogen_bond_donors"][orig_idx] = hbd
                out["Lipinski"][orig_idx] = float(sum([mw <= 500, lp <= 5, hba <= 10, hbd <= 5]))
                out["QED"][orig_idx] = float(qed(mol))
                out["stereo_centers"][orig_idx] = float(CalcNumAtomStereoCenters(mol))
                out["tpsa"][orig_idx] = float(CalcTPSA(mol))
                for t in self.admet_task_cols:
                    out[t][orig_idx] = float(task_preds[t][j])
            else:
                for t in RL_TASKS:
                    out[t][orig_idx] = float(task_preds[t][j])

        return out


def make_handler(service: AdmetGPUService):
    class Handler(BaseHTTPRequestHandler):
        def log_message(self, format, *args):
            return

        def _send_json(self, code: int, obj: dict):
            body = json.dumps(obj).encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self):
            if self.path == "/health":
                self._send_json(
                    200,
                    {
                        "status": "ok",
                        "service": "admet_gpu_daemon",
                        "device": str(service.device),
                        "gpu_name": torch.cuda.get_device_name(0),
                        "load_seconds": service.load_seconds,
                    },
                )
            else:
                self._send_json(404, {"error": "not found"})

        def do_POST(self):
            if self.path not in ("/predict_rl", "/predict_full"):
                self._send_json(404, {"error": "not found"})
                return
            length = int(self.headers.get("Content-Length", "0"))
            raw = self.rfile.read(length)
            req = json.loads(raw.decode("utf-8"))
            smiles = req.get("smiles", [])
            t0 = time.perf_counter()
            preds = service.predict(smiles, full=(self.path == "/predict_full"))
            preds["elapsed_ms"] = round((time.perf_counter() - t0) * 1000.0, 2)
            self._send_json(200, preds)

    return Handler


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=18102)
    args = ap.parse_args()

    service = AdmetGPUService()
    server = ThreadingHTTPServer((args.host, args.port), make_handler(service))
    print(
        f"[admet_gpu_daemon] READY on http://{args.host}:{args.port} "
        f"(GPU={torch.cuda.get_device_name(0)}, loaded in {service.load_seconds}s)",
        flush=True,
    )
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
