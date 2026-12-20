"""Lightweight ExternalProcess client bridging REINVENT4 to local BACE1 GNN + ADMET-AI daemons.

Uses Python standard library only (~40-60 ms startup) and dispatches concurrent HTTP POSTs
to 127.0.0.1:18101 (bace_gnn_daemon) and 127.0.0.1:18102 (admet_gpu_daemon), returning
a single REINVENT4 ExternalProcess JSON payload with all requested properties.
"""
from __future__ import annotations

import argparse
import json
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor


def _post_json(url: str, payload: dict, timeout: float = 120.0) -> dict:
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        url,
        data=data,
        headers={"Content-Type": "application/json"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bace-url", default="http://127.0.0.1:18101/predict")
    ap.add_argument("--admet-url", default="http://127.0.0.1:18102/predict_rl")
    args = ap.parse_args()

    raw = sys.stdin.read()
    # Preserve exact 1:1 line count with REINVENT4's "\n".join(smilies)
    if raw == "":
        smilies: list[str] = []
    else:
        if raw.endswith("\n"):
            raw = raw[:-1]
        smilies = [line.strip() for line in raw.split("\n")]

    if not smilies:
        print(json.dumps({"version": 1, "payload": {}}))
        return

    body = {"smiles": smilies}
    with ThreadPoolExecutor(max_workers=2) as pool:
        f_bace = pool.submit(_post_json, args.bace_url, body)
        f_admet = pool.submit(_post_json, args.admet_url, body)
        res_bace = f_bace.result()
        res_admet = f_admet.result()

    payload = {
        "gcn_sigmoid_score": res_bace["gcn_sigmoid_score"],
        "gat_sigmoid_score": res_bace["gat_sigmoid_score"],
        "attentivefp_sigmoid_score": res_bace["attentivefp_sigmoid_score"],
        "bace_mean_sigmoid": res_bace["bace_mean_sigmoid"],
        "bace_vote_frac": res_bace["bace_vote_frac"],
        "BBB_Martins": res_admet["BBB_Martins"],
        "AMES": res_admet["AMES"],
        "hERG": res_admet["hERG"],
        "Solubility_AqSolDB": res_admet["Solubility_AqSolDB"],
        "Caco2_Wang": res_admet["Caco2_Wang"],
        "PAINS_alert": res_admet["PAINS_alert"],
        "BRENK_alert": res_admet["BRENK_alert"],
        "NIH_alert": res_admet["NIH_alert"],
        "admet_alert_pass": res_admet["admet_alert_pass"],
    }
    print(json.dumps({"version": 1, "payload": payload}))


if __name__ == "__main__":
    main()
