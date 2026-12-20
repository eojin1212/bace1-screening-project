"""Persistent local HTTP scoring daemon for BACE1 3-model GNN ensemble (bace-env, CPU).

Loads GCN, GAT, and AttentiveFP checkpoints once in memory and serves batch SMILES
scoring over 127.0.0.1 to eliminate cold-start overhead inside REINVENT4 ExternalProcess.
Uses exact pre-rounding Youden J thresholds from experiment/chembl_bace_external_validation_summary.json.
"""
from __future__ import annotations

import argparse
import json
import math
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import dgl
import numpy as np
import torch
from dgllife.model import AttentiveFPPredictor, GATPredictor, GCNPredictor
from dgllife.utils import CanonicalAtomFeaturizer, CanonicalBondFeaturizer, mol_to_bigraph
from rdkit import Chem, rdBase

rdBase.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[3]
EXP = ROOT / "experiment"
MODEL_DIR = ROOT / "models" / "bace"
VALIDATION_SUMMARY = EXP / "chembl_bace_external_validation_summary.json"

CHECKPOINTS = {
    "gcn": MODEL_DIR / "gcn_canonical_bace.pth",
    "gat": MODEL_DIR / "gat_canonical_bace.pth",
    "attentivefp": MODEL_DIR / "attentivefp_canonical_bace.pth",
}


class BaceGNNService:
    def __init__(self, infer_batch: int = 512) -> None:
        t0 = time.perf_counter()
        self.infer_batch = infer_batch
        self.atom_feat = CanonicalAtomFeaturizer(atom_data_field="h")
        self.bond_feat = CanonicalBondFeaturizer(bond_data_field="e", self_loop=True)

        summary = json.loads(VALIDATION_SUMMARY.read_text(encoding="utf-8"))
        self.thresholds = {
            k: float(summary["scaffold_holdout"]["results"][k]["calibration_youden_threshold_sigmoid_score"])
            for k in ("gcn", "gat", "attentivefp")
        }

        builders = {
            "gcn": lambda: GCNPredictor(
                in_feats=74,
                hidden_feats=[128],
                n_tasks=1,
                residual=[True],
                batchnorm=[False],
                predictor_hidden_feats=16,
            ),
            "gat": lambda: GATPredictor(
                in_feats=74,
                hidden_feats=[64],
                num_heads=[8],
                n_tasks=1,
                agg_modes=["mean"],
                residuals=[False],
                biases=[False],
                predictor_hidden_feats=128,
            ),
            "attentivefp": lambda: AttentiveFPPredictor(
                node_feat_size=74,
                edge_feat_size=13,
                num_layers=2,
                num_timesteps=4,
                graph_feat_size=16,
                n_tasks=1,
            ),
        }
        self.models = {}
        for name, build in builders.items():
            ck = torch.load(CHECKPOINTS[name], map_location="cpu", weights_only=True)
            m = build()
            m.load_state_dict(ck["model_state_dict"], strict=True)
            m.eval()
            self.models[name] = m
        self.load_seconds = round(time.perf_counter() - t0, 3)

    def predict(self, smiles_list: list[str]) -> dict[str, list[float]]:
        n = len(smiles_list)
        out = {
            "gcn_sigmoid_score": [0.0] * n,
            "gat_sigmoid_score": [0.0] * n,
            "attentivefp_sigmoid_score": [0.0] * n,
            "bace_mean_sigmoid": [0.0] * n,
            "bace_vote_frac": [0.0] * n,
            "positive_model_votes": [0.0] * n,
            "valid_mask": [0.0] * n,
        }
        valid_indices: list[int] = []
        graphs = []
        for idx, smi in enumerate(smiles_list):
            if not smi:
                continue
            mol = Chem.MolFromSmiles(smi)
            if mol is None or mol.GetNumAtoms() == 0:
                continue
            try:
                g = mol_to_bigraph(
                    mol,
                    add_self_loop=True,
                    node_featurizer=self.atom_feat,
                    edge_featurizer=self.bond_feat,
                    canonical_atom_order=True,
                )
                valid_indices.append(idx)
                graphs.append(g)
            except Exception:
                continue

        if not graphs:
            return out

        for offset in range(0, len(graphs), self.infer_batch):
            sub_idx = valid_indices[offset : offset + self.infer_batch]
            sub_g = graphs[offset : offset + self.infer_batch]
            bg = dgl.batch(sub_g)
            h = bg.ndata["h"]
            e = bg.edata["e"]
            with torch.inference_mode():
                logits = {
                    "gcn": self.models["gcn"](bg, h).reshape(-1).cpu().numpy(),
                    "gat": self.models["gat"](bg, h).reshape(-1).cpu().numpy(),
                    "attentivefp": self.models["attentivefp"](bg, h, e).reshape(-1).cpu().numpy(),
                }
            for j, orig_idx in enumerate(sub_idx):
                sigs = {}
                votes = 0
                for k in ("gcn", "gat", "attentivefp"):
                    raw = float(logits[k][j])
                    sig = 1.0 / (1.0 + math.exp(-max(-80.0, min(80.0, raw))))
                    sigs[k] = sig
                    if sig >= self.thresholds[k]:
                        votes += 1
                out["gcn_sigmoid_score"][orig_idx] = sigs["gcn"]
                out["gat_sigmoid_score"][orig_idx] = sigs["gat"]
                out["attentivefp_sigmoid_score"][orig_idx] = sigs["attentivefp"]
                out["bace_mean_sigmoid"][orig_idx] = (sigs["gcn"] + sigs["gat"] + sigs["attentivefp"]) / 3.0
                out["positive_model_votes"][orig_idx] = float(votes)
                out["bace_vote_frac"][orig_idx] = votes / 3.0
                out["valid_mask"][orig_idx] = 1.0
        return out


def make_handler(service: BaceGNNService):
    class Handler(BaseHTTPRequestHandler):
        def log_message(self, format, *args):
            return  # quiet per-request logging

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
                        "service": "bace_gnn_daemon",
                        "load_seconds": service.load_seconds,
                        "thresholds": service.thresholds,
                    },
                )
            else:
                self._send_json(404, {"error": "not found"})

        def do_POST(self):
            if self.path != "/predict":
                self._send_json(404, {"error": "not found"})
                return
            length = int(self.headers.get("Content-Length", "0"))
            raw = self.rfile.read(length)
            req = json.loads(raw.decode("utf-8"))
            smiles = req.get("smiles", [])
            t0 = time.perf_counter()
            preds = service.predict(smiles)
            preds["elapsed_ms"] = round((time.perf_counter() - t0) * 1000.0, 2)
            self._send_json(200, preds)

    return Handler


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=18101)
    args = ap.parse_args()

    service = BaceGNNService()
    server = ThreadingHTTPServer((args.host, args.port), make_handler(service))
    print(
        f"[bace_gnn_daemon] READY on http://{args.host}:{args.port} "
        f"(loaded in {service.load_seconds}s, thresholds={service.thresholds})",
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
