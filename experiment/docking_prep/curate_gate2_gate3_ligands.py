"""Curate Gate 2 (6 clinical BACE1 inhibitors) and Gate 3 (scaffold-disjoint,
property-matched ChEMBL active/inactive Selection & Held-out Validation sets),
with stereoisomer enumeration, pH 5.0 protonation, and multi-ring-pucker 3D SDF prep.
"""
from __future__ import annotations

import json
import random
import subprocess
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, Crippen, Descriptors, rdMolDescriptors, rdMolTransforms
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions
from rdkit.Chem.Scaffolds import MurckoScaffold

rdBase.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[2]
EXP = ROOT / "experiment"
PREP = EXP / "docking_prep"
G2_DIR = PREP / "gate2_clinical"
G3_DIR = PREP / "gate3_controls"

SEED = 20261213
N_PER_CLASS_PER_SPLIT = 60  # 60 active + 60 inactive = 120 Selection; 60 + 60 = 120 Held-out Lockbox
MAX_STEREOISOMERS = 4
MAX_RING_PUCKERS = 2

CLINICAL_INHIBITORS = [
    {
        "drug_name": "Verubecestat",
        "chembl_id": "CHEMBL3301601",
        "clinical_phase": "Phase 3",
        "reported_potency": "Ki 2.2 nM (Scott et al., 2016)",
        "smiles": "CN1C(N)=N[C@](C)(c2cc(NC(=O)c3ccc(F)cn3)ccc2F)CS1(=O)=O",
    },
    {
        "drug_name": "Lanabecestat",
        "chembl_id": "CHEMBL3989948",
        "clinical_phase": "Phase 3",
        "reported_potency": "Ki 0.4 nM",
        "smiles": "CC#Cc1cncc(-c2ccc3c(c2)[C@@]2(N=C(C)C(N)=N2)[C@]2(CC[C@H](OC)CC2)C3)c1",
    },
    {
        "drug_name": "Atabecestat",
        "chembl_id": "CHEMBL3916243",
        "clinical_phase": "Phase 2/3",
        "reported_potency": "IC50 ~10 nM",
        "smiles": "O=C(C1=NC=C(C#N)C=C1)NC2=CC=C(F)C([C@@]3(C)N=C(N)SC=C3)=C2",
    },
    {
        "drug_name": "Elenbecestat",
        "chembl_id": "CHEMBL4204869",
        "clinical_phase": "Phase 3",
        "reported_potency": "IC50 ~7 nM",
        "smiles": "C[C@H]1OC[C@@]2(N=C(N)SC[C@H]12)C1=CC(NC(=O)C2=NC=C(N=C2)C(F)F)=CC=C1F",
    },
    {
        "drug_name": "Umibecestat",
        "chembl_id": "CHEMBL3670375",
        "clinical_phase": "Phase 2/3",
        "reported_potency": "IC50 ~11 nM",
        "smiles": "C[C@]1(CO[C@](C)(C(=N1)N)C(F)(F)F)c2nc(NC(=O)c3ncc(cc3Cl)C(F)(F)F)ccc2F",
    },
    {
        "drug_name": "LY2811376",
        "chembl_id": "CHEMBL2333941",
        "clinical_phase": "Phase 1",
        "reported_potency": "IC50 ~240 nM (4YBI)",
        "smiles": "C[C@]1(CCSC(=N1)N)c2cc(c(F)cc2F)c3cncnc3",
    },
]


def murcko_key(smiles: str) -> str:
    m = Chem.MolFromSmiles(smiles)
    scaf = MurckoScaffold.GetScaffoldForMol(m)
    if scaf.GetNumAtoms() == 0:
        return f"ACYCLIC:{smiles}"
    return Chem.MolToSmiles(scaf, canonical=True, isomericSmiles=True)


def property_matched_sample(pool_df: pd.DataFrame, n_per_class: int, seed: int) -> pd.DataFrame:
    """Select n_per_class actives and n_per_class inactives with 1-to-1 (MW, logP, TPSA)
    nearest-neighbor matching to avoid physicochemical decoy bias."""
    rng = np.random.default_rng(seed)
    act = pool_df[pool_df["label"] == 1].copy().reset_index(drop=True)
    inact = pool_df[pool_df["label"] == 0].copy().reset_index(drop=True)

    # Standardize matching features across the pool
    feats = ["mw", "logp", "tpsa"]
    mu = pool_df[feats].mean().to_numpy(dtype=float)
    sd = pool_df[feats].std().to_numpy(dtype=float)

    A = (act[feats].to_numpy(dtype=float) - mu) / sd
    B = (inact[feats].to_numpy(dtype=float) - mu) / sd

    # Pick diverse scaffolds: prefer at most 1 compound per scaffold first
    act_order = rng.permutation(len(act))
    used_b = set()
    used_scaf_a = set()
    used_scaf_b = set()
    picked_a = []
    picked_b = []

    for allow_dup_scaf in (False, True):
        for i in act_order:
            if len(picked_a) >= n_per_class:
                break
            if i in picked_a:
                continue
            sa = act.loc[i, "murcko_scaffold"]
            if not allow_dup_scaf and sa in used_scaf_a:
                continue
            # Find closest available inactive
            dists = np.linalg.norm(B - A[i], axis=1)
            order_b = np.argsort(dists)
            chosen_j = None
            for j in order_b:
                if j in used_b:
                    continue
                sb = inact.loc[j, "murcko_scaffold"]
                if not allow_dup_scaf and sb in used_scaf_b:
                    continue
                if dists[j] <= (1.2 if not allow_dup_scaf else 2.5):
                    chosen_j = int(j)
                    break
            if chosen_j is not None:
                picked_a.append(int(i))
                picked_b.append(chosen_j)
                used_b.add(chosen_j)
                used_scaf_a.add(sa)
                used_scaf_b.add(inact.loc[chosen_j, "murcko_scaffold"])

    assert len(picked_a) == n_per_class and len(picked_b) == n_per_class
    out = pd.concat([act.iloc[picked_a], inact.iloc[picked_b]], axis=0).reset_index(drop=True)
    return out


def enumerate_isomers(smiles: str, max_iso: int = MAX_STEREOISOMERS) -> list[str]:
    mol = Chem.MolFromSmiles(smiles)
    opts = StereoEnumerationOptions(
        tryEmbedding=False,
        onlyUnassigned=True,
        unique=True,
        maxIsomers=max_iso,
        rand=SEED,
    )
    isos = list(EnumerateStereoisomers(mol, options=opts))
    if not isos:
        return [Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)]
    return [Chem.MolToSmiles(m, canonical=True, isomericSmiles=True) for m in isos]


def batch_obabel_protonate_smiles(smi_records: list[tuple[str, str]], tmp_dir: Path, ph: float = 5.0) -> dict[str, str]:
    """Protonate a list of (id, smiles) at given pH in a single fast Docker obabel call."""
    in_smi = tmp_dir / f"tmp_in_pH{str(ph).replace('.','')}.smi"
    out_smi = tmp_dir / f"tmp_out_pH{str(ph).replace('.','')}.smi"
    in_smi.write_text("\n".join(f"{smi}\t{cid}" for cid, smi in smi_records) + "\n", encoding="utf-8")

    rel_in = in_smi.relative_to(PREP).as_posix()
    rel_out = out_smi.relative_to(PREP).as_posix()
    cmd = [
        "docker", "run", "--rm",
        "-v", f"{PREP}:/work",
        "gnina/gnina:v1.3.3",
        "obabel", "-ismi", f"/work/{rel_in}", "-osmi", "-O", f"/work/{rel_out}", "-p", str(ph),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"obabel batch protonation failed: {res.stderr}")

    prot_map: dict[str, str] = {}
    for line in out_smi.read_text(encoding="utf-8").splitlines():
        parts = line.strip().split()
        if len(parts) >= 2:
            prot_map[parts[1]] = parts[0]
    return prot_map


def get_nonaromatic_ring_torsions(mol: Chem.Mol) -> list[tuple[int, int, int, int]]:
    """Return all 4-atom endocyclic torsion index tuples belonging to non-aromatic rings."""
    ri = mol.GetRingInfo()
    torsions: list[tuple[int, int, int, int]] = []
    for ring in ri.AtomRings():
        if len(ring) < 4:
            continue
        if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            continue
        n = len(ring)
        for k in range(n):
            torsions.append((ring[k], ring[(k + 1) % n], ring[(k + 2) % n], ring[(k + 3) % n]))
    return torsions


def ring_torsion_vector(mol: Chem.Mol, conf_id: int, torsions: list[tuple[int, int, int, int]]) -> np.ndarray:
    conf = mol.GetConformer(conf_id)
    return np.array([rdMolTransforms.GetDihedralDeg(conf, a, b, c, d) for a, b, c, d in torsions], dtype=float)


def max_angle_diff_deg(v1: np.ndarray, v2: np.ndarray) -> float:
    diff = np.abs(v1 - v2) % 360.0
    diff = np.minimum(diff, 360.0 - diff)
    return float(diff.max()) if len(diff) else 0.0


def build_multiconf_sdf(
    df: pd.DataFrame,
    id_col: str,
    smi_col: str,
    out_sdf: Path,
    out_manifest_tsv: Path,
    tmp_dir: Path,
    ph: float = 5.0,
) -> dict[str, Any]:
    """Enumerate stereoisomers -> protonate at pH 5.0 -> ETKDGv3 + MMFF94s ->
    keep up to MAX_RING_PUCKERS distinct non-aromatic ring puckers -> write multi-SDF."""
    iso_rows: list[dict[str, Any]] = []
    for row in df.to_dict(orient="records"):
        cid = str(row[id_col])
        smi = str(row[smi_col])
        isos = enumerate_isomers(smi, max_iso=MAX_STEREOISOMERS)
        for idx, is_smi in enumerate(isos, 1):
            iso_rows.append(
                {
                    "compound_id": cid,
                    "isomer_id": f"{cid}__iso{idx}",
                    "n_isomers_for_compound": len(isos),
                    "isomer_smiles_neutral": is_smi,
                }
            )

    prot_map = batch_obabel_protonate_smiles(
        [(r["isomer_id"], r["isomer_smiles_neutral"]) for r in iso_rows], tmp_dir, ph=ph
    )

    writer = Chem.SDWriter(str(out_sdf))
    conf_records: list[dict[str, Any]] = []
    embed_failed = 0

    for idx_r, r in enumerate(iso_rows, 1):
        if idx_r % 50 == 0 or idx_r == len(iso_rows):
            print(f"  [{out_sdf.name}] embedding {idx_r}/{len(iso_rows)}...", flush=True)
        iso_id = r["isomer_id"]
        psmi = prot_map.get(iso_id, r["isomer_smiles_neutral"])
        mol0 = Chem.MolFromSmiles(psmi)
        if mol0 is None:
            # Fallback to neutral if obabel produced an unusual valence
            psmi = r["isomer_smiles_neutral"]
            mol0 = Chem.MolFromSmiles(psmi)
        formal_chg = int(Chem.GetFormalCharge(mol0))

        # Check if molecule has non-aromatic rings (for endocyclic ring-pucker sampling)
        ring_torsions = get_nonaromatic_ring_torsions(mol0)
        has_sat_ring = len(ring_torsions) > 0
        n_embed = 20 if has_sat_ring else 4

        mol = Chem.AddHs(mol0)
        params = AllChem.ETKDGv3()
        params.randomSeed = SEED
        params.numThreads = 0
        params.maxIterations = 200
        cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=n_embed, params=params))
        if not cids:
            params.useRandomCoords = True
            params.maxIterations = 300
            cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=min(10, n_embed), params=params))
        if not cids:
            embed_failed += 1
            continue

        if AllChem.MMFFHasAllMoleculeParams(mol):
            opt_res = AllChem.MMFFOptimizeMoleculeConfs(mol, numThreads=0, mmffVariant="MMFF94s", maxIters=300)
            ranked = sorted([(e, cid) for cid, (_, e) in zip(cids, opt_res)], key=lambda x: x[0])
        else:
            opt_res = AllChem.UFFOptimizeMoleculeConfs(mol, numThreads=0, maxIters=300)
            ranked = sorted([(e, cid) for cid, (_, e) in zip(cids, opt_res)], key=lambda x: x[0])

        kept: list[tuple[float, int]] = []
        if has_sat_ring:
            e0 = ranked[0][0]
            kept_vecs: list[np.ndarray] = []
            for e, cid in ranked:
                if e - e0 > 4.0 and len(kept) >= 1:
                    break
                vec = ring_torsion_vector(mol, cid, ring_torsions)
                if not kept:
                    kept.append((e, cid))
                    kept_vecs.append(vec)
                else:
                    if all(max_angle_diff_deg(vec, kv) >= 25.0 for kv in kept_vecs):
                        kept.append((e, cid))
                        kept_vecs.append(vec)
                if len(kept) >= MAX_RING_PUCKERS:
                    break
        else:
            kept = [ranked[0]]

        for cidx, (e, conf_id) in enumerate(kept, 1):
            inst_id = f"{iso_id}__c{cidx}"
            mol.SetProp("_Name", inst_id)
            mol.SetProp("compound_id", r["compound_id"])
            mol.SetProp("isomer_id", iso_id)
            writer.write(mol, confId=conf_id)
            conf_records.append(
                {
                    "instance_id": inst_id,
                    "compound_id": r["compound_id"],
                    "isomer_id": iso_id,
                    "conformer_rank": cidx,
                    "n_isomers_for_compound": r["n_isomers_for_compound"],
                    "has_saturated_ring": int(has_sat_ring),
                    "formal_charge_pH5": formal_chg,
                    "mmff_energy": round(float(e), 3),
                    "isomer_smiles_neutral": r["isomer_smiles_neutral"],
                    "isomer_smiles_pH5": psmi,
                }
            )

    writer.close()
    pd.DataFrame(conf_records).to_csv(out_manifest_tsv, sep="\t", index=False, lineterminator="\n")
    return {
        "n_compounds": int(len(df)),
        "n_stereoisomers": int(len(iso_rows)),
        "n_docking_instances": int(len(conf_records)),
        "embed_failed": embed_failed,
        "sdf": str(out_sdf),
        "manifest_tsv": str(out_manifest_tsv),
    }


def main() -> None:
    G2_DIR.mkdir(parents=True, exist_ok=True)
    G3_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Gate 2: 6 Clinical BACE1 inhibitors
    clin_df = pd.DataFrame(CLINICAL_INHIBITORS)
    for row in clin_df.to_dict(orient="records"):
        m = Chem.MolFromSmiles(row["smiles"])
        assert m is not None, f"Invalid clinical SMILES: {row['drug_name']}"
    clin_df.to_csv(G2_DIR / "clinical_controls.tsv", sep="\t", index=False, lineterminator="\n")
    g2_meta = build_multiconf_sdf(
        clin_df, "drug_name", "smiles",
        G2_DIR / "clinical_controls_pH5.sdf",
        G2_DIR / "clinical_controls_instances.tsv",
        G2_DIR,
        ph=5.0,
    )
    print("Gate 2 clinical prep:", g2_meta, flush=True)

    # 2. Gate 3: Scaffold-disjoint, property-matched ChEMBL BACE1 Selection & Held-out Validation
    ext_df = pd.read_csv(EXP / "chembl_bace_external_validation.tsv", sep="\t")
    t1_ids = set(pd.read_csv(EXP / "bace_admet_tier1_candidates.tsv.gz", sep="\t", usecols=["chembl_id"])["chembl_id"])

    rows = []
    for r in ext_df.to_dict(orient="records"):
        if r["chembl_id"] in t1_ids:
            continue
        m = Chem.MolFromSmiles(r["parent_smiles"])
        if m is None:
            continue
        mw = Descriptors.MolWt(m)
        logp = Crippen.MolLogP(m)
        tpsa = rdMolDescriptors.CalcTPSA(m)
        hbd = rdMolDescriptors.CalcNumHBD(m)
        if mw <= 500.0 and tpsa <= 90.0 and hbd <= 3 and logp <= 5.0:
            rows.append(
                {
                    "chembl_id": r["chembl_id"],
                    "parent_smiles": r["parent_smiles"],
                    "label": int(r["label"]),
                    "pic50": float(r["pic50"]),
                    "mw": round(float(mw), 2),
                    "logp": round(float(logp), 3),
                    "tpsa": round(float(tpsa), 2),
                    "hbd": int(hbd),
                    "murcko_scaffold": murcko_key(r["parent_smiles"]),
                }
            )
    cns_pool = pd.DataFrame(rows)

    # Split pool by Murcko scaffold into 2 disjoint halves (0 scaffold overlap!)
    scaf_groups: dict[str, list[int]] = defaultdict(list)
    for idx, scaf in enumerate(cns_pool["murcko_scaffold"].tolist()):
        scaf_groups[scaf].append(idx)
    rng = random.Random(SEED)
    items = list(scaf_groups.items())
    rng.shuffle(items)
    items.sort(key=lambda kv: len(kv[1]), reverse=True)

    y_all = cns_pool["label"].to_numpy(dtype=int)
    n1, n2, p1, p2 = 0, 0, 0, 0
    idx1, idx2 = [], []
    for _, inds in items:
        gn, gp = len(inds), int(y_all[inds].sum())
        c1 = abs((n1 + gn) - n2) + 1.5 * abs((p1 + gp) - p2)
        c2 = abs(n1 - (n2 + gn)) + 1.5 * abs(p1 - (p2 + gp))
        if c1 <= c2:
            idx1.extend(inds)
            n1 += gn
            p1 += gp
        else:
            idx2.extend(inds)
            n2 += gn
            p2 += gp

    pool_sel = cns_pool.iloc[idx1].reset_index(drop=True)
    pool_val = cns_pool.iloc[idx2].reset_index(drop=True)
    assert len(set(pool_sel["murcko_scaffold"]) & set(pool_val["murcko_scaffold"])) == 0

    sel_df = property_matched_sample(pool_sel, N_PER_CLASS_PER_SPLIT, seed=SEED)
    val_df = property_matched_sample(pool_val, N_PER_CLASS_PER_SPLIT, seed=SEED + 1)

    # Double-check zero overlap
    assert len(set(sel_df["chembl_id"]) & set(val_df["chembl_id"])) == 0
    assert len(set(sel_df["murcko_scaffold"]) & set(val_df["murcko_scaffold"])) == 0
    assert len((set(sel_df["chembl_id"]) | set(val_df["chembl_id"])) & t1_ids) == 0

    sel_df.to_csv(G3_DIR / "selection_set_120.tsv", sep="\t", index=False, lineterminator="\n")
    val_df.to_csv(G3_DIR / "validation_lockbox_120.tsv", sep="\t", index=False, lineterminator="\n")

    sel_meta = build_multiconf_sdf(
        sel_df, "chembl_id", "parent_smiles",
        G3_DIR / "selection_set_120_pH5.sdf",
        G3_DIR / "selection_set_120_instances.tsv",
        G3_DIR,
        ph=5.0,
    )
    val_meta = build_multiconf_sdf(
        val_df, "chembl_id", "parent_smiles",
        G3_DIR / "validation_lockbox_120_pH5.sdf",
        G3_DIR / "validation_lockbox_120_instances.tsv",
        G3_DIR,
        ph=5.0,
    )

    def balance_stats(d: pd.DataFrame) -> dict[str, Any]:
        out = {}
        for lbl_name, lbl_val in [("active", 1), ("inactive", 0)]:
            sub = d[d["label"] == lbl_val]
            out[lbl_name] = {
                "n": int(len(sub)),
                "unique_scaffolds": int(sub["murcko_scaffold"].nunique()),
                "mw_mean": round(float(sub["mw"].mean()), 1),
                "logp_mean": round(float(sub["logp"].mean()), 2),
                "tpsa_mean": round(float(sub["tpsa"].mean()), 1),
                "pic50_median": round(float(sub["pic50"].median()), 2),
            }
        return out

    summary = {
        "cns_like_external_pool_counts": {
            "total": int(len(cns_pool)),
            "active_pic50_ge_7": int((cns_pool["label"] == 1).sum()),
            "inactive_pic50_le_6": int((cns_pool["label"] == 0).sum()),
            "selection_pool_half": {"n": len(pool_sel), "pos": int((pool_sel["label"] == 1).sum()), "neg": int((pool_sel["label"] == 0).sum())},
            "validation_pool_half": {"n": len(pool_val), "pos": int((pool_val["label"] == 1).sum()), "neg": int((pool_val["label"] == 0).sum())},
        },
        "scaffold_overlap_selection_vs_validation": 0,
        "tier1_overlap": 0,
        "gate2_clinical": g2_meta,
        "gate3_selection_set": {**sel_meta, "property_balance": balance_stats(sel_df)},
        "gate3_validation_lockbox": {**val_meta, "property_balance": balance_stats(val_df)},
    }
    (G3_DIR / "gate2_gate3_curation_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
