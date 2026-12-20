"""Fetch, curate, and externally evaluate the existing BACE checkpoints.

The generated set is external to the supplied MoleculeNet CSV by exact
standardized-parent structure. Checkpoint-training independence is unknown.
This script never predicts the 2.5M-compound screening library.
"""
from __future__ import annotations

import csv
import json
import math
import statistics
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.metrics import (roc_auc_score, average_precision_score,
    balanced_accuracy_score, confusion_matrix, matthews_corrcoef,
    brier_score_loss, log_loss, roc_curve)

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'experiment'
RAW = OUT / 'chembl_bace_ic50_raw.jsonl'
DATA = OUT / 'chembl_bace_external_validation.tsv'
PREDICTIONS = OUT / 'chembl_bace_external_validation_predictions.tsv'
SUMMARY = OUT / 'chembl_bace_external_validation_summary.json'
BENCHMARK = ROOT / 'models' / 'bace' / 'moleculenet_bace.csv'
API = 'https://www.ebi.ac.uk/chembl/api/data/activity.json'
TARGET = 'CHEMBL4822'
PAGE_SIZE = 1000


def canonical_parent(smiles: str) -> str | None:
    mol = Chem.MolFromSmiles(smiles or '')
    if mol is None:
        return None
    try:
        mol = rdMolStandardize.Cleanup(mol)
        mol = rdMolStandardize.FragmentParent(mol)
        mol = rdMolStandardize.Uncharger().uncharge(mol)
        return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    except Exception:
        return None


def fetch_raw() -> tuple[list[dict], str | None]:
    if RAW.exists():
        with RAW.open(encoding='utf-8') as f:
            rows = [json.loads(line) for line in f if line.strip()]
        return rows, 'cached raw download'
    rows = []
    total = None
    for offset in range(0, 1000000, PAGE_SIZE):
        query = urllib.parse.urlencode({
            'target_chembl_id': TARGET, 'standard_type': 'IC50',
            'limit': PAGE_SIZE, 'offset': offset,
        })
        req = urllib.request.Request(API + '?' + query,
            headers={'User-Agent': 'BACE-course-project/1.0'})
        for attempt in range(4):
            try:
                with urllib.request.urlopen(req, timeout=90) as response:
                    payload = json.load(response)
                break
            except Exception:
                if attempt == 3:
                    raise
                time.sleep(2 * (attempt + 1))
        page = payload.get('activities', [])
        total = payload.get('page_meta', {}).get('total_count', total)
        rows.extend(page)
        print(f'Fetched {len(rows)} / {total}', flush=True)
        if not page or len(rows) >= total:
            break
        time.sleep(0.2)
    with RAW.open('w', encoding='utf-8', newline='\n') as f:
        for row in rows:
            f.write(json.dumps(row, ensure_ascii=False) + '\n')
    return rows, None


def benchmark_parent_set() -> set[str]:
    result = set()
    with BENCHMARK.open(encoding='utf-8-sig', newline='') as f:
        for row in csv.DictReader(f):
            key = canonical_parent(row.get('mol', ''))
            if key:
                result.add(key)
    return result


def curate(rows: list[dict], benchmark: set[str]):
    counters = Counter()
    by_parent = defaultdict(list)
    for row in rows:
        counters['api_activity_records'] += 1
        if row.get('target_organism') != 'Homo sapiens':
            counters['not_human_target'] += 1
            continue
        # Keep direct biochemical assays; exclude cellular/functional endpoints.
        if row.get('assay_type') != 'B':
            counters['not_biochemical_assay'] += 1
            continue
        if row.get('standard_relation') != '=':
            counters['non_exact_relation'] += 1
            continue
        if row.get('standard_units') != 'nM' or not row.get('standard_value'):
            counters['non_nM_or_missing_value'] += 1
            continue
        if row.get('data_validity_comment'):
            counters['validity_flagged'] += 1
            continue
        try:
            nm = float(row['standard_value'])
        except (TypeError, ValueError):
            counters['invalid_numeric_value'] += 1
            continue
        if nm <= 0:
            counters['nonpositive_value'] += 1
            continue
        parent = canonical_parent(row.get('canonical_smiles') or '')
        if not parent:
            counters['invalid_structure'] += 1
            continue
        if parent in benchmark:
            counters['benchmark_exact_parent_overlap'] += 1
            continue
        pic50 = 9.0 - math.log10(nm)
        if pic50 >= 7.0:
            label = 1
        elif pic50 <= 6.0:
            label = 0
        else:
            counters['gray_zone_6_to_7'] += 1
            continue
        by_parent[parent].append({
            'parent_smiles': parent, 'chembl_id': row.get('molecule_chembl_id'),
            'activity_id': row.get('activity_id'), 'label': label,
            'pic50': pic50, 'ic50_nm': nm,
            'assay_id': row.get('assay_chembl_id'),
            'assay_description': row.get('assay_description'),
            'document_id': row.get('document_chembl_id'),
            'document_year': row.get('document_year'),
            'standard_type': row.get('standard_type'),
            'standard_relation': row.get('standard_relation'),
            'standard_units': row.get('standard_units'),
        })
    final = []
    conflict_count = 0
    repeated_count = 0
    for parent, records in by_parent.items():
        labels = {r['label'] for r in records}
        if len(labels) > 1:
            counters['conflicting_parent_structures'] += 1
            conflict_count += 1
            continue
        if len(records) > 1:
            repeated_count += 1
            counters['extra_repeated_measurements'] += len(records) - 1
        # Repeated records for a parent are retained as traceable metadata and
        # reduced to one row: median pIC50, preserving activity/assay lists.
        records.sort(key=lambda r: r['pic50'])
        representative = dict(records[len(records) // 2])
        representative['pic50'] = statistics.median(r['pic50'] for r in records)
        representative['ic50_nm'] = 10.0 ** (9.0 - representative['pic50'])
        representative['label'] = next(iter(labels))
        representative['n_activity_records'] = len(records)
        representative['all_chembl_ids'] = ';'.join(sorted({r['chembl_id'] or '' for r in records}))
        representative['all_assay_ids'] = ';'.join(sorted({r['assay_id'] or '' for r in records}))
        representative['all_document_ids'] = ';'.join(sorted({r['document_id'] or '' for r in records}))
        representative['all_years'] = ';'.join(sorted({str(r['document_year'] or '') for r in records}))
        final.append(representative)
    counters['unique_parent_structures_after_conflict_removal'] = len(final)
    return final, counters


def choose_threshold(y, scores):
    fpr, tpr, thresholds = roc_curve(y, scores)
    j = tpr - fpr
    valid = np.isfinite(thresholds)
    idx = np.flatnonzero(valid)[np.argmax(j[valid])]
    return float(thresholds[idx]), float(j[idx])


def metrics(y, scores, threshold):
    y = np.asarray(y, dtype=int)
    scores = np.asarray(scores, dtype=float)
    pred = scores >= threshold
    tn, fp, fn, tp = confusion_matrix(y, pred, labels=[0, 1]).ravel()
    sens = tp / (tp + fn) if tp + fn else None
    spec = tn / (tn + fp) if tn + fp else None
    return {
        'n': int(len(y)), 'active': int(y.sum()), 'inactive': int(len(y)-y.sum()),
        'threshold_sigmoid_score': float(threshold),
        'roc_auc': float(roc_auc_score(y, scores)) if len(set(y)) == 2 else None,
        'pr_auc_average_precision': float(average_precision_score(y, scores)) if len(set(y)) == 2 else None,
        'accuracy': float((pred == y).mean()),
        'balanced_accuracy': float(balanced_accuracy_score(y, pred)),
        'sensitivity': float(sens) if sens is not None else None,
        'specificity': float(spec) if spec is not None else None,
        'youden_j_at_threshold': float(sens + spec - 1) if sens is not None and spec is not None else None,
        'mcc': float(matthews_corrcoef(y, pred)),
        'confusion_matrix_tn_fp_fn_tp': [int(tn), int(fp), int(fn), int(tp)],
        'brier_on_sigmoid_score': float(brier_score_loss(y, scores)),
        'log_loss_on_sigmoid_score': float(log_loss(y, scores, labels=[0, 1])),
    }


def scaffold_group_split(records, seed=20261213):
    # Greedy scaffold groups into a ~50/50 threshold calibration / lockbox.
    import random
    groups = defaultdict(list)
    for i, row in enumerate(records):
        mol = Chem.MolFromSmiles(row['parent_smiles'])
        scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False) if mol else ''
        groups[scaffold or 'ACYCLIC:' + row['parent_smiles']].append(i)
    keys = list(groups)
    random.Random(seed).shuffle(keys)
    keys.sort(key=lambda k: len(groups[k]), reverse=True)
    target = len(records) / 2
    cal, test = [], []
    for k in keys:
        if len(cal) < target:
            cal.extend(groups[k])
        else:
            test.extend(groups[k])
    if not cal or not test:
        return list(range(len(records))), list(range(len(records)))
    return cal, test


def main():
    rows, cache_note = fetch_raw()
    benchmark = benchmark_parent_set()
    records, counters = curate(rows, benchmark)
    counters['benchmark_unique_standardized_parent_structures'] = len(benchmark)
    counters['checkpoint_training_independence'] = 'unknown: training data, date, and split manifest are unavailable'
    if not records:
        raise RuntimeError('No eligible external rows after curation')
    with DATA.open('w', encoding='utf-8', newline='') as f:
        cols = list(records[0])
        w = csv.DictWriter(f, fieldnames=cols, delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(records)

    # Import existing strict reconstruction and scoring routines; no model is
    # retrained and no ChEMBL screening-library row is read or predicted.
    import sys
    sys.path.insert(0, str(OUT))
    from bace_validation_sample_test import load_models, batched_predict
    models, metadata = load_models()
    smiles = [r['parent_smiles'] for r in records]
    y = np.array([r['label'] for r in records], dtype=int)
    scores = {}
    raw_scores = {}
    for key, model in models.items():
        logits = np.asarray(batched_predict(model, key, smiles), dtype=float)
        raw_scores[key] = logits
        scores[key] = 1.0 / (1.0 + np.exp(-np.clip(logits, -80, 80)))

    summary = {
        'api': {'url': API, 'target_chembl_id': TARGET, 'standard_type': 'IC50',
                'api_records': len(rows), 'cache_note': cache_note,
                'release': 'ChEMBL 37 (queried 2026-12-13; API status release 2026-05-01)'},
        'curation': {
            'organism': 'Homo sapiens', 'assay_type': 'B', 'standard_relation': '=',
            'standard_units': 'nM', 'validity_flagged_excluded': True,
            'active_rule': 'pIC50 >= 7 (IC50 <= 100 nM)',
            'inactive_rule': 'pIC50 <= 6 (IC50 >= 1000 nM)',
            'gray_zone': '6 < pIC50 < 7 excluded',
            'structure_standardization': 'RDKit Cleanup -> FragmentParent -> Uncharge -> canonical isomeric SMILES',
            'exact_standardized_parent_overlap_with_entire_moleculenet_bace_csv_excluded': True,
            'repeated_same_label_measurements_collapsed_to_one_parent; conflicting labels excluded': True,
            'counts': dict(counters),
            'label_counts': {str(k): int(v) for k,v in Counter(r['label'] for r in records).items()},
            'distinct_scaffolds': len({MurckoScaffold.MurckoScaffoldSmiles(mol=Chem.MolFromSmiles(r['parent_smiles']), includeChirality=False) for r in records}),
        },
        'checkpoint_metadata': metadata,
        'limitations': [
            'Exact structure independence from the supplied MoleculeNet BACE CSV is enforced after parent standardization.',
            'Checkpoint training data, training cutoff date, and training split manifest are unavailable; independence from the actual checkpoint fit cannot be established.',
            'ChEMBL records are assay heterogeneous; only exact human biochemical IC50 records without validity flags were included, but substrate, construct, and protocol differences remain.',
            'pIC50 thresholds define a gray zone and do not reproduce the MoleculeNet binary Class label perfectly.',
            'Thresholds are selected on the scaffold calibration partition and evaluated on the scaffold lockbox; this reduces threshold reuse bias, but both partitions originate from the same ChEMBL extraction and are not separately sourced cohorts.',
        ],
    }

    # Fixed model performance at the training convention score 0.5.
    summary['model_results'] = {}
    for key, p in scores.items():
        summary['model_results'][key] = {
            'fixed_sigmoid_0_5_all_external': metrics(y, p, 0.5),
        }

    # Scaffold-disjoint calibration/test assessment; thresholds are selected
    # only on the calibration half, and reported once on the lockbox half.
    cal_idx, test_idx = scaffold_group_split(records)
    ycal, ytest = y[cal_idx], y[test_idx]
    summary['scaffold_holdout'] = {
        'calibration_n': len(cal_idx), 'calibration_class_counts': {str(k):int(v) for k,v in Counter(ycal).items()},
        'lockbox_n': len(test_idx), 'lockbox_class_counts': {str(k):int(v) for k,v in Counter(ytest).items()},
        'results': {},
    }
    cal_scaffolds = set()
    test_scaffolds = set()
    for idx in cal_idx:
        mol = Chem.MolFromSmiles(records[idx]['parent_smiles'])
        cal_scaffolds.add(MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False) or 'ACYCLIC:' + records[idx]['parent_smiles'])
    for idx in test_idx:
        mol = Chem.MolFromSmiles(records[idx]['parent_smiles'])
        test_scaffolds.add(MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False) or 'ACYCLIC:' + records[idx]['parent_smiles'])
    summary['scaffold_holdout']['shared_scaffolds_calibration_vs_lockbox'] = len(cal_scaffolds & test_scaffolds)
    usable = len(set(ycal)) == 2 and len(set(ytest)) == 2
    if usable:
        for key, p in scores.items():
            thr, j = choose_threshold(ycal, p[cal_idx])
            summary['scaffold_holdout']['results'][key] = {
                'calibration_youden_threshold_sigmoid_score': thr,
                'calibration_metrics': metrics(ycal, p[cal_idx], thr),
                'lockbox_metrics_at_frozen_threshold': metrics(ytest, p[test_idx], thr),
            }
        # Frozen model-specific thresholds, 2-of-3 vote; rank/score ensemble
        # is not used to select a threshold on the lockbox.
        thresholds = {k: summary['scaffold_holdout']['results'][k]['calibration_youden_threshold_sigmoid_score'] for k in scores}
        votes = np.column_stack([scores[k][test_idx] >= thresholds[k] for k in scores]).sum(axis=1)
        consensus = votes >= 2
        tn, fp, fn, tp = confusion_matrix(ytest, consensus, labels=[0,1]).ravel()
        se = tp/(tp+fn) if tp+fn else 0.0; sp = tn/(tn+fp) if tn+fp else 0.0
        summary['scaffold_holdout']['consensus_2_of_3'] = {
            'frozen_model_thresholds': thresholds,
            'lockbox_metrics': {
                'n': len(test_idx), 'active': int(ytest.sum()), 'inactive': int(len(ytest)-ytest.sum()),
                'accuracy': float((consensus == ytest).mean()),
                'balanced_accuracy': float((se+sp)/2), 'sensitivity': float(se), 'specificity': float(sp),
                'youden_j': float(se+sp-1), 'mcc': float(matthews_corrcoef(ytest, consensus)),
                'confusion_matrix_tn_fp_fn_tp': [int(tn),int(fp),int(fn),int(tp)],
                'vote_counts': {str(k):int(v) for k,v in Counter(votes).items()},
            },
        }
        calls = np.column_stack([scores[k][test_idx] >= thresholds[k] for k in scores])
        summary['scaffold_holdout']['voting_sensitivity_analysis'] = {}
        for name, pred in {
            'any_of_3': calls.any(axis=1),
            'two_of_3': calls.sum(axis=1) >= 2,
            'all_of_3': calls.all(axis=1),
            'gcn_and_gat': calls[:, 0] & calls[:, 1],
        }.items():
            tn, fp, fn, tp = confusion_matrix(ytest, pred, labels=[0,1]).ravel()
            se = tp/(tp+fn) if tp+fn else 0.0
            sp = tn/(tn+fp) if tn+fp else 0.0
            summary['scaffold_holdout']['voting_sensitivity_analysis'][name] = {
                'balanced_accuracy': float((se+sp)/2), 'sensitivity': float(se),
                'specificity': float(sp), 'youden_j': float(se+sp-1),
                'mcc': float(matthews_corrcoef(ytest, pred)),
                'confusion_matrix_tn_fp_fn_tp': [int(tn),int(fp),int(fn),int(tp)],
            }
        fold = {i: 'threshold_calibration' for i in cal_idx}
        fold.update({i: 'scaffold_lockbox' for i in test_idx})
        with PREDICTIONS.open('w', encoding='utf-8', newline='') as f:
            fields = ['chembl_id','parent_smiles','label','pIC50_median_record','IC50_nM_median_record',
                      'n_activity_records','all_assay_ids','all_document_ids','all_years','evaluation_partition',
                      'gcn_raw_score','gcn_sigmoid_score','gcn_threshold_call',
                      'gat_raw_score','gat_sigmoid_score','gat_threshold_call',
                      'attentivefp_raw_score','attentivefp_sigmoid_score','attentivefp_threshold_call',
                      'positive_model_votes','consensus_2_of_3']
            writer = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
            writer.writeheader()
            for i, row in enumerate(records):
                calls_i = {k: int(scores[k][i] >= thresholds[k]) for k in scores}
                writer.writerow({
                    'chembl_id': row['all_chembl_ids'], 'parent_smiles': row['parent_smiles'],
                    'label': row['label'], 'pIC50_median_record': f"{row['pic50']:.6g}",
                    'IC50_nM_median_record': f"{row['ic50_nm']:.6g}",
                    'n_activity_records': row['n_activity_records'],
                    'all_assay_ids': row['all_assay_ids'], 'all_document_ids': row['all_document_ids'],
                    'all_years': row['all_years'], 'evaluation_partition': fold[i],
                    'gcn_raw_score': f'{raw_scores["gcn"][i]:.8g}',
                    'gcn_sigmoid_score': f'{scores["gcn"][i]:.8g}', 'gcn_threshold_call': calls_i['gcn'],
                    'gat_raw_score': f'{raw_scores["gat"][i]:.8g}',
                    'gat_sigmoid_score': f'{scores["gat"][i]:.8g}', 'gat_threshold_call': calls_i['gat'],
                    'attentivefp_raw_score': f'{raw_scores["attentivefp"][i]:.8g}',
                    'attentivefp_sigmoid_score': f'{scores["attentivefp"][i]:.8g}',
                    'attentivefp_threshold_call': calls_i['attentivefp'],
                    'positive_model_votes': sum(calls_i.values()),
                    'consensus_2_of_3': int(sum(calls_i.values()) >= 2),
                })
    else:
        summary['scaffold_holdout']['assessment_status'] = 'Not estimable: one or both scaffold partitions lack an activity class.'
    summary['software'] = {'rdkit': rdBase.rdkitVersion}
    summary['artifacts'] = {'curated_dataset': str(DATA), 'model_predictions': str(PREDICTIONS), 'raw_api_cache': str(RAW)}
    SUMMARY.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding='utf-8')
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == '__main__':
    main()
