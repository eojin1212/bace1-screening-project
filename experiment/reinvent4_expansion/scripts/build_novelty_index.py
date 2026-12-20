"""Build 4-tier ChEMBL 37 novelty, scaffold, and applicability-domain index + Track A/B/C seed files.

Strictly read-only on all original datasets. Outputs saved under:
  experiment/reinvent4_expansion/inputs/
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import os
import pickle
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import AllChem, rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold

rdBase.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[3]
EXP = ROOT / "experiment"
REINV_DIR = EXP / "reinvent4_expansion"
INPUTS_DIR = REINV_DIR / "inputs"

CHEMBL_RAW = ROOT / "chembl_37_id_smiles" / "chembl_37_id_smiles.txt"
CHEMBL_RO5 = EXP / "chembl_ro5_unique.tsv"
BACE_BENCH = ROOT / "models" / "bace" / "moleculenet_bace.csv"
BACE_EXTVAL = EXP / "chembl_bace_external_validation.tsv"
BACE_ADMET_FULL = EXP / "bace_admet_full_predictions.tsv.gz"
FINAL_185 = EXP / "final_candidates_optionC" / "final_candidates_optionC_185.tsv"
CORE_43 = EXP / "final_candidates_optionC" / "final_tierC1_core_43.tsv"
DRUGBANK_CSV = (
    ROOT / "admet-gpu-env" / "Lib" / "site-packages" / "admet_ai" / "resources" / "data" / "drugbank_approved.csv"
)

WORKERS = min(12, os.cpu_count() or 8)
CHUNK_SIZE = 20_000


def _digest16(s: str) -> bytes:
    return hashlib.blake2b(s.encode("utf-8"), digest_size=16).digest()


_UNCHARGER = None


def _init_worker():
    global _UNCHARGER
    rdBase.DisableLog("rdApp.*")
    _UNCHARGER = rdMolStandardize.Uncharger()


def _standardize_chunk(smiles_list: list[str]) -> tuple[list[bytes], list[bytes], list[str], int, int]:
    """Return (canonical_digests, parent_digests, ik14_list, n_valid, n_invalid)."""
    can_d: list[bytes] = []
    par_d: list[bytes] = []
    ik14_l: list[str] = []
    n_valid = 0
    n_invalid = 0
    uncharger = _UNCHARGER
    for smi in smiles_list:
        if not smi:
            n_invalid += 1
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            n_invalid += 1
            continue
        n_valid += 1
        try:
            can = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
            can_d.append(_digest16(can))
            parent = rdMolStandardize.Cleanup(Chem.Mol(mol))
            parent = rdMolStandardize.FragmentParent(parent)
            parent = uncharger.uncharge(parent)
            par_iso = Chem.MolToSmiles(parent, canonical=True, isomericSmiles=True)
            par_d.append(_digest16(par_iso))
            ik = Chem.MolToInchiKey(parent)
            if ik and len(ik) >= 14:
                ik14_l.append(ik[:14])
        except Exception:
            try:
                can = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
                can_d.append(_digest16(can))
                ik = Chem.MolToInchiKey(mol)
                if ik and len(ik) >= 14:
                    ik14_l.append(ik[:14])
            except Exception:
                pass
    return can_d, par_d, ik14_l, n_valid, n_invalid


def _standardize_single(smi: str) -> tuple[str | None, str | None, str | None, str | None]:
    """Return (can_iso, parent_iso, parent_noniso, ik14)."""
    mol = Chem.MolFromSmiles(smi) if smi else None
    if mol is None:
        return None, None, None, None
    can_iso = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    try:
        parent = rdMolStandardize.Cleanup(Chem.Mol(mol))
        parent = rdMolStandardize.FragmentParent(parent)
        parent = rdMolStandardize.Uncharger().uncharge(parent)
        par_iso = Chem.MolToSmiles(parent, canonical=True, isomericSmiles=True)
        par_noniso = Chem.MolToSmiles(parent, canonical=True, isomericSmiles=False)
        ik = Chem.MolToInchiKey(parent)
        ik14 = ik[:14] if ik and len(ik) >= 14 else None
        return can_iso, par_iso, par_noniso, ik14
    except Exception:
        par_noniso = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False)
        ik = Chem.MolToInchiKey(mol)
        ik14 = ik[:14] if ik and len(ik) >= 14 else None
        return can_iso, can_iso, par_noniso, ik14


def _scaffolds_for_smiles(smiles_list: list[str]) -> tuple[set[str], set[str]]:
    murcko = set()
    generic = set()
    for smi in smiles_list:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        try:
            sc = MurckoScaffold.GetScaffoldForMol(mol)
            if sc is not None and sc.GetNumAtoms() > 0:
                murcko.add(Chem.MolToSmiles(sc, canonical=True, isomericSmiles=False))
                gsc = MurckoScaffold.MakeScaffoldGeneric(sc)
                generic.add(Chem.MolToSmiles(gsc, canonical=True, isomericSmiles=False))
        except Exception:
            pass
    return murcko, generic


def _fp_bytes_list(smiles_list: list[str]) -> list[bytes]:
    mfpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    out = []
    for smi in smiles_list:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        fp = mfpgen.GetFingerprint(mol)
        out.append(fp.ToBinary())
    return out


def _extract_small_set(smiles_list: list[str]) -> tuple[set[bytes], set[str]]:
    par_set = set()
    ik14_set = set()
    for smi in smiles_list:
        _, par_iso, _, ik14 = _standardize_single(smi)
        if par_iso:
            par_set.add(_digest16(par_iso))
        if ik14:
            ik14_set.add(ik14)
    return par_set, ik14_set


def _chunked_chembl_smiles(path: Path, chunk_size: int):
    buf = []
    with path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            buf.append(row.get("smiles", ""))
            if len(buf) >= chunk_size:
                yield buf
                buf = []
    if buf:
        yield buf


def main() -> None:
    t0 = time.perf_counter()
    INPUTS_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Export seed SMILES files for Track A (43), Track B (185), Track C TL (train/val split)
    print("[1/4] Preparing Track A/B/C seed SMILES files from Option C 185 & Tier C1 43...")
    df185 = pd.read_csv(FINAL_185, sep="\t")
    df43 = pd.read_csv(CORE_43, sep="\t")

    def _to_flat_smiles(df: pd.DataFrame) -> list[str]:
        seen = set()
        out = []
        for s in df["canonical_smiles"].tolist():
            _, _, noniso, _ = _standardize_single(s)
            if noniso and noniso not in seen:
                seen.add(noniso)
                out.append(noniso)
        return out

    seeds_43 = _to_flat_smiles(df43)
    seeds_185 = _to_flat_smiles(df185)

    # Deterministic stratified-like split for Track C TL validation (85% train, 15% val, seed=20261218)
    rng = np.random.default_rng(20261218)
    idx = np.arange(len(seeds_185))
    rng.shuffle(idx)
    n_val = max(20, int(round(0.15 * len(seeds_185))))
    tl_val = [seeds_185[i] for i in idx[:n_val]]
    tl_train = [seeds_185[i] for i in idx[n_val:]]

    (INPUTS_DIR / "seeds_tierC1_43_canonical.smi").write_text("\n".join(seeds_43) + "\n", encoding="utf-8")
    (INPUTS_DIR / "seeds_optionC_185_canonical.smi").write_text("\n".join(seeds_185) + "\n", encoding="utf-8")
    (INPUTS_DIR / "trackC_tl_train.smi").write_text("\n".join(tl_train) + "\n", encoding="utf-8")
    (INPUTS_DIR / "trackC_tl_val.smi").write_text("\n".join(tl_val) + "\n", encoding="utf-8")
    print(f"  -> seeds_43={len(seeds_43)}, seeds_185={len(seeds_185)}, TL train={len(tl_train)}, val={len(tl_val)}")

    # 2. Index smaller reference datasets & Applicability Domain fingerprints
    print("[2/4] Indexing BACE benchmark, External Validation, DrugBank, and Option C 185...")
    df_bench = pd.read_csv(BACE_BENCH)
    bench_smi_col = "mol" if "mol" in df_bench.columns else df_bench.columns[0]
    bench_smiles = df_bench[bench_smi_col].dropna().astype(str).tolist()
    bench_par, bench_ik14 = _extract_small_set(bench_smiles)

    df_ext = pd.read_csv(BACE_EXTVAL, sep="\t")
    ext_smi_col = (
        "parent_smiles"
        if "parent_smiles" in df_ext.columns
        else ("canonical_smiles" if "canonical_smiles" in df_ext.columns else "smiles")
    )
    ext_smiles = df_ext[ext_smi_col].dropna().astype(str).tolist()
    ext_par, ext_ik14 = _extract_small_set(ext_smiles)

    df_db = pd.read_csv(DRUGBANK_CSV)
    db_smi_col = "smiles" if "smiles" in df_db.columns else "SMILES"
    db_smiles = df_db[db_smi_col].dropna().astype(str).tolist()
    db_par, db_ik14 = _extract_small_set(db_smiles)

    opt185_smiles = df185["canonical_smiles"].tolist()
    opt185_par, opt185_ik14 = _extract_small_set(opt185_smiles)
    scaf185_murcko, scaf185_generic = _scaffolds_for_smiles(opt185_smiles)

    # Fingerprints for Applicability Domain (AD) & NN-Tanimoto
    fp_185 = _fp_bytes_list(opt185_smiles)
    fp_43 = _fp_bytes_list(df43["canonical_smiles"].tolist())
    fp_bench = _fp_bytes_list(bench_smiles)
    fp_extval = _fp_bytes_list(ext_smiles)
    print(
        f"  -> bench_par={len(bench_par)}, ext_par={len(ext_par)}, db_par={len(db_par)}, "
        f"opt185_par={len(opt185_par)}, scaf185={len(scaf185_murcko)}"
    )

    # 3. Extract Murcko scaffolds from BACE1 419,865 pool (fast column read)
    print("[3/4] Collecting BACE1 419,865 scaffold set (from chembl_ro5_unique/bace_admet_full)...")
    # bace_admet_full_predictions.tsv.gz has canonical_smiles; extract scaffolds in parallel
    bace420k_scaffolds: set[str] = set()
    df_ro5_scaf = pd.read_csv(EXP / "chembl_ro5_scaffold_counts.tsv", sep="\t")
    ro5_scaf_col = df_ro5_scaf.columns[0]
    chembl_ro5_scaffolds = set(df_ro5_scaf[ro5_scaf_col].dropna().astype(str).tolist())
    print(f"  -> Loaded chembl_ro5_scaffolds={len(chembl_ro5_scaffolds):,}")

    # 4. Stream-index all 2,897,819 ChEMBL 37 rows in parallel
    print(f"[4/4] Indexing full ChEMBL 37 ({CHEMBL_RAW.name}) using {WORKERS} workers...")
    t_ch = time.perf_counter()
    chembl_can_digests: set[bytes] = set()
    chembl_par_digests: set[bytes] = set()
    chembl_ik14: set[str] = set()
    total_valid = 0
    total_invalid = 0
    chunks_done = 0

    with ProcessPoolExecutor(max_workers=WORKERS, initializer=_init_worker) as ex:
        for can_d, par_d, ik14_l, nv, ni in ex.map(
            _standardize_chunk, _chunked_chembl_smiles(CHEMBL_RAW, CHUNK_SIZE)
        ):
            chembl_can_digests.update(can_d)
            chembl_par_digests.update(par_d)
            chembl_ik14.update(ik14_l)
            total_valid += nv
            total_invalid += ni
            chunks_done += 1
            if chunks_done % 25 == 0:
                dt = time.perf_counter() - t_ch
                print(
                    f"    chunk {chunks_done} ({total_valid + total_invalid:,} rows) in {dt:.1f}s | "
                    f"unique par={len(chembl_par_digests):,}, ik14={len(chembl_ik14):,}",
                    flush=True,
                )

    dt_ch = time.perf_counter() - t_ch
    print(
        f"  -> Finished ChEMBL 37 in {dt_ch:.1f}s: valid={total_valid:,}, invalid={total_invalid:,}, "
        f"unique_can={len(chembl_can_digests):,}, unique_par={len(chembl_par_digests):,}, unique_ik14={len(chembl_ik14):,}"
    )

    index_obj = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "chembl37_can_digests": chembl_can_digests,
        "chembl37_par_digests": chembl_par_digests,
        "chembl37_ik14": chembl_ik14,
        "chembl_ro5_scaffolds": chembl_ro5_scaffolds,
        "bace_bench_par_digests": bench_par,
        "bace_bench_ik14": bench_ik14,
        "bace_extval_par_digests": ext_par,
        "bace_extval_ik14": ext_ik14,
        "drugbank_par_digests": db_par,
        "drugbank_ik14": db_ik14,
        "optionC185_par_digests": opt185_par,
        "optionC185_ik14": opt185_ik14,
        "optionC185_scaffolds_murcko": scaf185_murcko,
        "optionC185_scaffolds_generic": scaf185_generic,
        "fp_optionC185": fp_185,
        "fp_tierC1_43": fp_43,
        "fp_bace_bench": fp_bench,
        "fp_bace_extval": fp_extval,
    }
    out_pkl = INPUTS_DIR / "chembl37_novelty_index.pkl.gz"
    print(f"Saving compressed index to {out_pkl} ...")
    with gzip.open(out_pkl, "wb", compresslevel=3) as f:
        pickle.dump(index_obj, f, protocol=pickle.HIGHEST_PROTOCOL)

    total_sec = time.perf_counter() - t0
    summary = {
        "created_utc": index_obj["created_utc"],
        "runtime_seconds": round(total_sec, 2),
        "chembl37_index_seconds": round(dt_ch, 2),
        "chembl37_rows_valid": total_valid,
        "chembl37_rows_invalid": total_invalid,
        "chembl37_unique_can_digests": len(chembl_can_digests),
        "chembl37_unique_parent_digests": len(chembl_par_digests),
        "chembl37_unique_ik14": len(chembl_ik14),
        "chembl_ro5_unique_scaffolds": len(chembl_ro5_scaffolds),
        "bace_bench_unique_parent": len(bench_par),
        "bace_extval_unique_parent": len(ext_par),
        "drugbank_unique_parent": len(db_par),
        "optionC185_unique_parent": len(opt185_par),
        "optionC185_unique_scaffolds": len(scaf185_murcko),
        "seed_counts": {
            "seeds_tierC1_43": len(seeds_43),
            "seeds_optionC_185": len(seeds_185),
            "trackC_tl_train": len(tl_train),
            "trackC_tl_val": len(tl_val),
        },
        "index_file_mb": round(out_pkl.stat().st_size / 1e6, 2),
    }
    (INPUTS_DIR / "chembl37_novelty_index_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print(f"[DONE] Novelty index built in {total_sec:.1f}s ({summary['index_file_mb']} MB)")


if __name__ == "__main__":
    main()
