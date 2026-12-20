"""GPU-free cross-machine integrity, security, license, path, DPI & SSOT verification script.
Run from repository root:
  python scripts/verify_submission_integrity.py
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import pandas as pd
from PIL import Image

REPO_ROOT = Path(__file__).resolve().parents[1]
EXP = REPO_ROOT / "experiment"
INDEX_JSON = EXP / "REPORT_DATA_INDEX.json"


def main() -> None:
    errors: list[str] = []
    warnings: list[str] = []

    # 1. Professor opencode.json schema check
    oc = json.loads((REPO_ROOT / "opencode.json").read_text(encoding="utf-8"))
    if not (isinstance(oc.get("skills"), dict) and oc["skills"].get("paths") == ["./skill"]):
        errors.append(f"opencode.json schema mismatch: {oc}")

    # 2. REPORT_DATA_INDEX.json path existence check
    idx = json.loads(INDEX_JSON.read_text(encoding="utf-8"))
    def check_paths(obj, prefix=""):
        if isinstance(obj, dict):
            for k, v in obj.items():
                check_paths(v, f"{prefix}.{k}")
        elif isinstance(obj, str) and (obj.startswith("experiment/") or obj.startswith("models/") or obj.startswith("scripts/")):
            p = REPO_ROOT / obj
            if not p.exists() or p.stat().st_size == 0:
                errors.append(f"Missing/empty indexed path ({prefix}): {obj}")

    check_paths(idx["priority_1_ssot_remediation"], "P1")
    check_paths(idx["priority_2_stage_evidence"], "P2")

    # 3. Size & empty-file check (GitHub 50MB warning / 100MB hard limit)
    all_files = [f for f in REPO_ROOT.rglob("*") if f.is_file() and ".git" not in f.parts]
    total_bytes = sum(f.stat().st_size for f in all_files)
    max_file = max(all_files, key=lambda f: f.stat().st_size)
    over_50mb = [str(f.relative_to(REPO_ROOT)) for f in all_files if f.stat().st_size >= 50_000_000]
    empty_non_keep = [str(f.relative_to(REPO_ROOT)) for f in all_files if f.stat().st_size == 0 and f.name != ".gitkeep"]
    if over_50mb:
        errors.append(f"Files >= 50 MB found in Git repo: {over_50mb}")
    if empty_non_keep:
        errors.append(f"Empty files found: {empty_non_keep}")

    # 4. Forbidden auth / DrugBank / venv files check
    forbidden_patterns = [r"drugbank_approved.*\.csv$", r"gjc-aimy", r"_aimy", r"\.env$", r"\.chkpt$"]
    for f in all_files:
        rel = str(f.relative_to(REPO_ROOT)).replace("\\", "/")
        for fp in forbidden_patterns:
            if re.search(fp, rel, flags=re.IGNORECASE):
                errors.append(f"Forbidden file present: {rel}")

    # 5. Secret / API key scan & hardcoded path scan in executable/config files
    secret_re = re.compile(r"(up_[A-Za-z0-9]{15,}|sk-[A-Za-z0-9]{15,}|ghp_[A-Za-z0-9]{15,}|AIza[A-Za-z0-9_-]{20,})")
    path_re = re.compile(r"C:[\\/]+Users[\\/]+DS", flags=re.IGNORECASE)
    hardcoded_exec: list[str] = []
    secret_hits: list[str] = []
    for f in all_files:
        if f.suffix.lower() in (".py", ".toml", ".pml", ".json", ".txt", ".md") and f.stat().st_size < 2_000_000:
            txt = f.read_text(encoding="utf-8", errors="replace")
            rel = str(f.relative_to(REPO_ROOT)).replace("\\", "/")
            if secret_re.search(txt):
                secret_hits.append(rel)
            if f.suffix.lower() in (".py", ".toml", ".pml") and path_re.search(txt):
                hardcoded_exec.append(rel)
    if secret_hits:
        errors.append(f"Literal secret patterns detected: {secret_hits}")
    if hardcoded_exec:
        errors.append(f"Hardcoded Windows user path in executable/config file: {hardcoded_exec}")

    # 6. Portable PyMOL target file existence check
    for pml in sorted((EXP / "final_audit_remediation/reproducibility/portable_configs/pymol").glob("*.pml")):
        for line in pml.read_text(encoding="utf-8").splitlines():
            if line.strip().startswith("load "):
                target = line.strip().split()[1].rstrip(",").lstrip("./")
                if not (REPO_ROOT / target).exists():
                    errors.append(f"Broken PyMOL load target in {pml.name}: {target}")

    # 7. SSOT Table Integrity Verification (647 = 146 C1 + 501 C2 = 645 untested + 2 rediscoveries, 318 scaffolds)
    u647 = pd.read_csv(REPO_ROOT / idx["priority_1_ssot_remediation"]["master_tables"]["unified_647_audited"], sep="\t")
    u146 = pd.read_csv(REPO_ROOT / idx["priority_1_ssot_remediation"]["master_tables"]["unified_tierC1_146_audited"], sep="\t")
    u501 = pd.read_csv(REPO_ROOT / idx["priority_1_ssot_remediation"]["master_tables"]["unified_tierC2_501_audited"], sep="\t")
    u645 = pd.read_csv(REPO_ROOT / idx["priority_1_ssot_remediation"]["master_tables"]["untested_645_audited"], sep="\t")
    u2 = pd.read_csv(REPO_ROOT / idx["priority_1_ssot_remediation"]["master_tables"]["known_bace1_rediscoveries_2"], sep="\t")

    if not (len(u647) == 647 and len(u146) == 146 and len(u501) == 501 and len(u645) == 645 and len(u2) == 2):
        errors.append(f"SSOT count mismatch: 647={len(u647)}, C1={len(u146)}, C2={len(u501)}, unt={len(u645)}, k2={len(u2)}")
    if len(set(u146["candidate_id"]) & set(u501["candidate_id"])) != 0:
        errors.append("Tier C1 and Tier C2 overlap!")
    if int(u647["murcko_scaffold_nonisomeric"].replace("", pd.NA).dropna().nunique()) != 318:
        errors.append("Unified non-isomeric Murcko scaffold count != 318")
    if int(u146["murcko_scaffold_nonisomeric"].replace("", pd.NA).dropna().nunique()) != 86:
        errors.append("Tier C1 non-isomeric Murcko scaffold count != 86")

    # 8. 300 DPI PNG Verification on all 11 indexed publication figures + 9 stamped copies
    dpi_checked = 0
    for key, rel in {
        **idx["priority_1_ssot_remediation"]["visualizations_300dpi_stamped"],
        **idx["priority_2_stage_evidence"]["publication_figures_300dpi"],
    }.items():
        with Image.open(REPO_ROOT / rel) as im:
            dpi = im.info.get("dpi")
            if not dpi or round(float(dpi[0])) < 300:
                errors.append(f"Figure {key} ({rel}) missing 300 DPI metadata: {dpi}")
            dpi_checked += 1

    report = {
        "status": "PASS" if not errors else "FAIL",
        "total_files": len(all_files),
        "total_mb": round(total_bytes / 1e6, 2),
        "largest_file": str(max_file.relative_to(REPO_ROOT)).replace("\\", "/"),
        "largest_file_mb": round(max_file.stat().st_size / 1e6, 2),
        "over_50mb_count": len(over_50mb),
        "secret_hits": len(secret_hits),
        "hardcoded_exec_paths": len(hardcoded_exec),
        "dpi_300_verified_figures": dpi_checked,
        "ssot_verified": {
            "total": len(u647), "tier_C1": len(u146), "tier_C2": len(u501),
            "untested": len(u645), "known_rediscoveries": len(u2),
            "scaffolds_647": 318, "scaffolds_C1": 86,
        },
        "errors": errors,
        "warnings": warnings,
    }
    print(json.dumps(report, indent=2))
    if errors:
        sys.exit(1)


if __name__ == "__main__":
    main()
