#!/usr/bin/env python
"""Stream-filter a ChEMBL ID/SMILES TSV without modifying its source."""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
from collections import Counter
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem import Descriptors, Lipinski, Crippen
from rdkit.Chem.Scaffolds import MurckoScaffold

_LOG_BLOCKER = rdBase.BlockLogs()


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "chembl_37_id_smiles" / "chembl_37_id_smiles.txt"
OUTDIR = ROOT / "experiment"
LIMITS = {"MW_max": 500.0, "LogP_max": 5.0, "HBD_max": 5, "HBA_max": 10}


def process(limit: int | None, pilot: bool, output_stem: str) -> dict:
    OUTDIR.mkdir(exist_ok=True)
    rdBase.BlockLogs()
    seen: set[str] = set()
    counts = Counter()
    failures = Counter()
    scaffold_counts = Counter()
    condition_pass_counts = Counter()
    input_rows = 0
    started = time.perf_counter()
    out_path = OUTDIR / (f"{output_stem}_pilot.tsv" if pilot else f"{output_stem}.tsv")

    with SOURCE.open("r", encoding="utf-8", newline="") as src, out_path.open(
        "w", encoding="utf-8", newline=""
    ) as dst:
        reader = csv.DictReader(src, delimiter="\t")
        expected = {"chembl_id", "smiles"}
        if not reader.fieldnames or not expected.issubset(set(reader.fieldnames)):
            raise ValueError(f"Expected TSV columns {sorted(expected)}, got {reader.fieldnames}")
        fields = [
            "chembl_id", "input_smiles", "canonical_smiles", "mw", "logp",
            "hbd", "hba", "ro5_conditions_met", "murcko_scaffold",
        ]
        writer = csv.DictWriter(dst, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()

        for row in reader:
            if limit is not None and input_rows >= limit:
                break
            input_rows += 1
            counts["input_rows"] += 1
            chembl_id, smiles = row.get("chembl_id", ""), row.get("smiles", "")
            mol = Chem.MolFromSmiles(smiles) if smiles else None
            if mol is None:
                counts["invalid_smiles"] += 1
                failures["invalid_or_empty_smiles"] += 1
                continue
            counts["valid_smiles"] += 1

            canonical = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
            if canonical in seen:
                counts["duplicate_valid_structures"] += 1
                continue
            seen.add(canonical)
            counts["unique_valid_structures"] += 1

            mw = Descriptors.MolWt(mol)
            logp = Crippen.MolLogP(mol)
            hbd = Lipinski.NumHDonors(mol)
            hba = Lipinski.NumHAcceptors(mol)
            fails = []
            if mw > LIMITS["MW_max"]:
                fails.append("MW>500")
            if logp > LIMITS["LogP_max"]:
                fails.append("LogP>5")
            if hbd > LIMITS["HBD_max"]:
                fails.append("HBD>5")
            if hba > LIMITS["HBA_max"]:
                fails.append("HBA>10")
            met = 4 - len(fails)
            condition_pass_counts[met] += 1
            for reason in fails:
                failures[reason] += 1
            if met < 3:
                counts["ro5_excluded_more_than_one_violation"] += 1
                continue

            counts["ro5_pass_unique"] += 1
            scaffold = MurckoScaffold.GetScaffoldForMol(mol)
            scaffold_smiles = Chem.MolToSmiles(scaffold, canonical=True, isomericSmiles=True)
            if scaffold.GetNumAtoms() == 0:
                counts["acyclic_ro5_pass"] += 1
                scaffold_label = "ACYCLIC"
            else:
                counts["cyclic_ro5_pass"] += 1
                scaffold_label = scaffold_smiles
                scaffold_counts[scaffold_smiles] += 1
            writer.writerow({
                "chembl_id": chembl_id,
                "input_smiles": smiles,
                "canonical_smiles": canonical,
                "mw": f"{mw:.4f}",
                "logp": f"{logp:.4f}",
                "hbd": hbd,
                "hba": hba,
                "ro5_conditions_met": met,
                "murcko_scaffold": scaffold_label,
            })
            if input_rows % 100000 == 0:
                dst.flush()
                elapsed_now = time.perf_counter() - started
                print(
                    f"PROGRESS rows={input_rows:,} elapsed_s={elapsed_now:.1f} "
                    f"rate={input_rows/elapsed_now:.0f}/s ro5_pass={counts['ro5_pass_unique']:,}",
                    file=sys.stderr,
                    flush=True,
                )

    elapsed = time.perf_counter() - started
    result = {
        "source": str(SOURCE),
        "output": str(out_path),
        "mode": "pilot" if pilot else "full",
        "criteria": "retain structures satisfying at least 3 of the 4 Lipinski Rule-of-Five limits",
        "sample_limit_rows": limit,
        "input_rows": input_rows,
        "counts": dict(counts),
        "failure_counts_nonexclusive": dict(failures),
        "condition_pass_counts_unique_valid": {str(k): condition_pass_counts.get(k, 0) for k in range(5)},
        "condition_pass_counts_retained": {
            str(k): condition_pass_counts.get(k, 0) for k in (3, 4)
        },
        "condition_pass_counts_excluded": {
            str(k): condition_pass_counts.get(k, 0) for k in (0, 1, 2)
        },
        "ro5_thresholds_inclusive": LIMITS,
        "duplicate_key": "RDKit canonical isomeric SMILES after sanitization; first row retained",
        "standardization": "No salt, tautomer, charge, or parent-compound standardization",
        "rdkit_version": rdBase.rdkitVersion,
        "elapsed_seconds": round(elapsed, 3),
        "rows_per_second": round(input_rows / elapsed, 2) if elapsed else None,
        "unique_cyclic_murcko_scaffolds": len(scaffold_counts),
        "cyclic_scaffold_molecules": sum(scaffold_counts.values()),
        "scaffold_singleton_count": sum(1 for n in scaffold_counts.values() if n == 1),
        "scaffold_singleton_fraction": (
            sum(1 for n in scaffold_counts.values() if n == 1) / len(scaffold_counts)
            if scaffold_counts else None
        ),
        "top_10_scaffold_molecule_fraction": None,
        "scaffold_entropy_nats": (
            None
            if scaffold_counts else None
        ),
    }
    cyclic_total = sum(scaffold_counts.values())
    result["top_10_scaffold_molecule_fraction"] = (
        sum(n for _, n in scaffold_counts.most_common(10)) / cyclic_total if cyclic_total else None
    )
    result["scaffold_entropy_nats"] = (
        -sum((n / cyclic_total) * math.log(n / cyclic_total) for n in scaffold_counts.values())
        if cyclic_total else None
    )
    summary_path = OUTDIR / (f"{output_stem}_pilot_summary.json" if pilot else f"{output_stem}_filter_summary.json")
    summary_path.write_text(json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8")
    if not pilot:
        scaffold_path = OUTDIR / f"{output_stem}_scaffold_counts.tsv"
        with scaffold_path.open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(["murcko_scaffold", "compound_count", "fraction_of_cyclic_ro5_pass"])
            total = sum(scaffold_counts.values())
            for scaffold, n in scaffold_counts.most_common():
                w.writerow([scaffold, n, f"{n/total:.8f}" if total else "0"])
    print(json.dumps(result, indent=2, ensure_ascii=False))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--pilot", action="store_true", help="process the first 50,000 data rows")
    parser.add_argument("--limit", type=int, default=None, help="optional row limit")
    parser.add_argument("--output-stem", default="chembl_ro5_unique", help="output filename stem")
    args = parser.parse_args()
    process(args.limit if args.limit is not None else (50000 if args.pilot else None), args.pilot,
            args.output_stem)
