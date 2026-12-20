# ChEMBL 37 RDKit filtering: at least 3 of 4 Lipinski criteria

## Input and processing

- Source: `../chembl_37_id_smiles/chembl_37_id_smiles.txt`, a tab-separated file with `chembl_id` and `smiles` columns. The source file was read only and remains unchanged.
- The source contains **2,897,819 TSV records**. This is the Python TSV-parser record count; a Windows line-count utility undercounted records containing long SMILES.
- RDKit version: **2026.09.2** in the separate `bace-env` environment.
- A 50,000-record pilot took **28.820 s** (1,735 records/s), suggesting about **27.8 min** by simple extrapolation. Full processing took **2,044.971 s (34 min 5 s)**, or about **1,417 records/s**. The later slowdown reflects the larger in-memory duplicate and scaffold sets.

## Filtering rules

1. **Parse and sanitize with RDKit.** Empty, unparsable, or chemically invalid SMILES are excluded because molecular descriptors cannot be trusted for those records. **15** records were excluded.
2. **Deduplicate structures.** For each valid structure, use RDKit canonical isomeric SMILES as the key and keep the first record. Specified stereochemistry is preserved. This removed **165** duplicate records.
3. **Calculate four Lipinski criteria.** Use RDKit molecular weight (`MolWt`), Crippen LogP (`MolLogP`), H-bond donors (`NumHDonors`), and H-bond acceptors (`NumHAcceptors`). A condition is met when:
   - MW **≤ 500 Da**
   - LogP **≤ 5**
   - HBD **≤ 5**
   - HBA **≤ 10**
4. **Retain a structure if it meets at least 3 of the 4 conditions.** This allows one threshold violation and excludes structures that violate two or more. The rule preserves a broader set than requiring all four limits while still filtering multiple extreme physicochemical properties.

The Rule of Five is a coarse drug-likeness heuristic. It does not establish BACE1 activity, blood–brain barrier penetration, or Alzheimer’s therapeutic potential. No salt/fragment removal, parent selection, charge normalization, tautomer standardization, or additional CNS/BACE1-specific filter was applied. The same structures under different salts or tautomers may therefore remain separate.

## Full-library counts

| Stage | Count |
|---|---:|
| Input records | 2,897,819 |
| Valid, sanitized SMILES | 2,897,804 |
| Unique valid structures after deduplication | 2,897,639 |
| Meets exactly 0 of 4 criteria | 5,774 |
| Meets exactly 1 of 4 criteria | 88,188 |
| Meets exactly 2 of 4 criteria | 301,767 |
| Meets exactly 3 of 4 criteria | 544,474 |
| Meets all 4 criteria | 1,957,436 |
| **Retained (3 or 4 criteria)** | **2,501,910** |
| Excluded for meeting fewer than 3 criteria | 395,729 |

Per-limit violations are non-exclusive and are counted over all unique valid structures:

| Limit exceeded | Count |
|---|---:|
| MW > 500 Da | 646,655 |
| LogP > 5 | 548,399 |
| HBD > 5 | 113,437 |
| HBA > 10 | 127,177 |

## Scaffold diversity among retained structures

RDKit Bemis–Murcko scaffolds were generated for retained structures. Canonical isomeric scaffold SMILES identify cyclic scaffolds; structures with no Murcko core are labeled `ACYCLIC` in the molecule table and excluded from cyclic-scaffold diversity metrics.

- Retained cyclic-scaffold compounds: **2,480,952**
- Unique cyclic Murcko scaffolds: **781,759**
- Scaffolds occurring once: **513,074** (**65.63%** of unique cyclic scaffolds)
- Fraction of cyclic retained compounds in the ten most common scaffolds: **3.78%**
- Shannon scaffold entropy: **12.150 nats**
- Retained acyclic compounds: **20,958**

The high singleton fraction and low top-ten share indicate broad scaffold variety with limited concentration in the most frequent cores. These are descriptive counts, not measures of novelty or biological diversity. Scaffold counts depend on structural standardization; no salt or tautomer normalization was applied.

## Files in this folder

- `chembl_ro5_unique.tsv` — final retained structures with ChEMBL ID, input/canonical SMILES, descriptors, number of Lipinski criteria met, and Murcko scaffold label.
- `chembl_ro5_scaffold_counts.tsv` — cyclic scaffold counts and fractions, sorted by frequency.
- `chembl_ro5_filter_summary.json` — machine-readable settings, stage counts, exact 0–4 criterion distribution, timing, and scaffold metrics.
- `chembl_rdkit_pilot.tsv` and `chembl_rdkit_pilot_summary.json` — the 50,000-record pilot using the same 3-of-4 criterion.
- `chembl_rdkit_filter.py` — streaming script; by default it writes the updated 3-of-4 results to the final filenames above.

Validation of the staged full result: **2,501,910** output records; **2,501,910** unique canonical isomeric SMILES; output contains **544,474** rows meeting 3 criteria and **1,957,436** meeting 4; no retained row has fewer than 3; cyclic scaffold counts match the scaffold table and sum to **2,480,952**.
