"""Restartable batch inference on the full Lipinski-filtered ChEMBL set.

Run --pilot first to benchmark the shared graph-building path. Run --full to
process all rows. Each completed 10,000-row TSV shard is atomically committed;
rerunning --full skips committed shards. No ADMET-AI code is called here.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import sys
import time
from collections import Counter
from pathlib import Path

import dgl
import numpy as np
import torch
from dgllife.utils import (mol_to_bigraph, CanonicalAtomFeaturizer,
                           CanonicalBondFeaturizer)
from rdkit import Chem, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / 'experiment'
INPUT = EXP / 'chembl_ro5_unique.tsv'
MODEL_DIR = ROOT / 'models' / 'bace'
BENCHMARK = MODEL_DIR / 'moleculenet_bace.csv'
VALIDATION_SUMMARY = EXP / 'chembl_bace_external_validation_summary.json'
OUT_DIR = EXP / 'bace_full_prediction_batches'
MANIFEST = OUT_DIR / 'manifest.json'
FINAL_GZ = EXP / 'bace_full_predictions.tsv.gz'
FINAL_SUMMARY = EXP / 'bace_full_prediction_summary.json'
EXPECTED_ROWS = 2_501_910
SHARD_ROWS = 10_000
INFER_BATCH = 512

CHECKPOINTS = {
    'gcn': MODEL_DIR / 'gcn_canonical_bace.pth',
    'gat': MODEL_DIR / 'gat_canonical_bace.pth',
    'attentivefp': MODEL_DIR / 'attentivefp_canonical_bace.pth',
}
FIELDS = [
    'source_row', 'chembl_id', 'canonical_smiles',
    'benchmark_exact_parent_duplicate',
    'gcn_raw_score', 'gcn_sigmoid_score', 'gcn_active',
    'gat_raw_score', 'gat_sigmoid_score', 'gat_active',
    'attentivefp_raw_score', 'attentivefp_sigmoid_score', 'attentivefp_active',
    'positive_model_votes', 'consensus_2_of_3_active',
]

ATOM_FEAT = CanonicalAtomFeaturizer(atom_data_field='h')
BOND_FEAT = CanonicalBondFeaturizer(bond_data_field='e', self_loop=True)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(4 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def canonical_parent_from_mol(mol):
    try:
        parent = rdMolStandardize.Cleanup(Chem.Mol(mol))
        parent = rdMolStandardize.FragmentParent(parent)
        parent = rdMolStandardize.Uncharger().uncharge(parent)
        return Chem.MolToSmiles(parent, canonical=True, isomericSmiles=True)
    except Exception:
        return None


def builders():
    from dgllife.model import GCNPredictor, GATPredictor, AttentiveFPPredictor
    return {
        'gcn': lambda: GCNPredictor(in_feats=74, hidden_feats=[128], n_tasks=1,
            residual=[True], batchnorm=[False], predictor_hidden_feats=16),
        'gat': lambda: GATPredictor(in_feats=74, hidden_feats=[64], num_heads=[8],
            n_tasks=1, agg_modes=['mean'], residuals=[False], biases=[False],
            predictor_hidden_feats=128),
        'attentivefp': lambda: AttentiveFPPredictor(node_feat_size=74,
            edge_feat_size=13, num_layers=2, num_timesteps=4, graph_feat_size=16,
            n_tasks=1),
    }


def load_models():
    models = {}
    for name, build in builders().items():
        ck = torch.load(CHECKPOINTS[name], map_location='cpu', weights_only=True)
        model = build()
        model.load_state_dict(ck['model_state_dict'], strict=True)
        model.eval()
        models[name] = model
    return models


def get_thresholds():
    summary = json.loads(VALIDATION_SUMMARY.read_text(encoding='utf-8'))
    thresholds = {
        key: summary['scaffold_holdout']['results'][key]
                     ['calibration_youden_threshold_sigmoid_score']
        for key in ('gcn', 'gat', 'attentivefp')
    }
    expected_rounded = {'gcn': 0.244, 'gat': 0.325, 'attentivefp': 0.349}
    for key, expected in expected_rounded.items():
        if round(thresholds[key], 3) != expected:
            raise RuntimeError(f'Validation threshold mismatch for {key}: {thresholds[key]}')
    return thresholds, summary['scaffold_holdout']['results']


def score_smiles(models, records, thresholds, start_row=0):
    output = []
    for offset in range(0, len(records), INFER_BATCH):
        batch_rows = records[offset:offset + INFER_BATCH]
        valid_indices, graphs, parents = [], [], []
        for j, row in enumerate(batch_rows):
            mol = Chem.MolFromSmiles(row['canonical_smiles'])
            if mol is None:
                raise ValueError(f'Invalid SMILES at source row {start_row + offset + j}')
            valid_indices.append(j)
            parents.append(canonical_parent_from_mol(mol))
            graphs.append(mol_to_bigraph(mol, add_self_loop=True,
                node_featurizer=ATOM_FEAT, edge_featurizer=BOND_FEAT,
                canonical_atom_order=True))
        bg = dgl.batch(graphs)
        atom_data = bg.ndata['h']
        edge_data = bg.edata['e']
        with torch.inference_mode():
            logits = {
                'gcn': models['gcn'](bg, atom_data).reshape(-1).cpu().numpy(),
                'gat': models['gat'](bg, atom_data).reshape(-1).cpu().numpy(),
                'attentivefp': models['attentivefp'](bg, atom_data, edge_data).reshape(-1).cpu().numpy(),
            }
        for j, row in enumerate(batch_rows):
            values = {}
            votes = 0
            for key in ('gcn', 'gat', 'attentivefp'):
                raw = float(logits[key][j])
                sig = 1.0 / (1.0 + math.exp(-max(-80.0, min(80.0, raw))))
                call = int(sig >= thresholds[key])
                values[key] = (raw, sig, call)
                votes += call
            output.append({
                'source_row': start_row + offset + j,
                'chembl_id': row['chembl_id'],
                'canonical_smiles': row['canonical_smiles'],
                'benchmark_exact_parent_duplicate': int(parents[j] in BENCHMARK_PARENTS),
                'gcn_raw_score': values['gcn'][0], 'gcn_sigmoid_score': values['gcn'][1],
                'gcn_active': values['gcn'][2],
                'gat_raw_score': values['gat'][0], 'gat_sigmoid_score': values['gat'][1],
                'gat_active': values['gat'][2],
                'attentivefp_raw_score': values['attentivefp'][0],
                'attentivefp_sigmoid_score': values['attentivefp'][1],
                'attentivefp_active': values['attentivefp'][2],
                'positive_model_votes': votes,
                'consensus_2_of_3_active': int(votes >= 2),
            })
    return output


def read_models_metadata():
    return {k: {'sha256': sha256(path), 'bytes': path.stat().st_size}
            for k, path in CHECKPOINTS.items()}


def read_input_metadata():
    return {'path': str(INPUT), 'sha256': sha256(INPUT), 'bytes': INPUT.stat().st_size,
            'expected_rows': EXPECTED_ROWS}


def run_pilot(n=1000):
    thresholds, provenance = get_thresholds()
    models = load_models()
    sample_path = EXP / 'bace_sample_prediction_test.tsv'
    records = []
    with sample_path.open(encoding='utf-8', newline='') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            records.append({'chembl_id': row['chembl_id'], 'canonical_smiles': row['canonical_smiles'],
                'expected': {k: float(row[k + '_raw_score']) for k in ('gcn','gat','attentivefp')}})
            if len(records) >= n:
                break
    started = time.perf_counter()
    scored = score_smiles(models, records, thresholds)
    elapsed = time.perf_counter() - started
    max_diff = {}
    for key in ('gcn', 'gat', 'attentivefp'):
        max_diff[key] = max(abs(float(r[key + '_raw_score']) - expected['expected'][key])
                            for r, expected in zip(scored, records))
        if max_diff[key] > 1e-5:
            raise RuntimeError(f'{key} changed from the earlier validated sample; max abs difference={max_diff[key]}')
    print(json.dumps({'pilot_n': len(scored), 'seconds': round(elapsed, 3),
        'records_per_second_all_three': round(len(scored)/elapsed, 3),
        'linear_estimate_hours': round(EXPECTED_ROWS/(len(scored)/elapsed)/3600, 3),
        'thresholds_full_precision': thresholds, 'pilot_max_abs_score_difference_vs_prior': max_diff,
        'threshold_sources': provenance,
        'votes': dict(Counter(r['positive_model_votes'] for r in scored))}, indent=2), flush=True)


def atomic_json(path: Path, payload):
    temp = path.with_suffix(path.suffix + '.tmp')
    temp.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding='utf-8')
    os.replace(temp, path)


def full_run():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    thresholds, threshold_validation = get_thresholds()
    input_meta = read_input_metadata()
    model_meta = read_models_metadata()
    config = {'input': input_meta, 'models': model_meta, 'thresholds': thresholds,
              'batch_rows': SHARD_ROWS, 'inference_batch': INFER_BATCH,
              'benchmark_sha256': sha256(BENCHMARK), 'device': 'cpu'}
    if MANIFEST.exists():
        manifest = json.loads(MANIFEST.read_text(encoding='utf-8'))
        if manifest.get('config') != config:
            raise RuntimeError('Input, model, threshold, or batch configuration changed since prior run; refusing unsafe resume.')
    else:
        manifest = {'config': config, 'completed_batches': {}, 'status': 'running'}
        atomic_json(MANIFEST, manifest)

    sys.path.insert(0, str(EXP))
    from build_bace_chembl_external_validation import benchmark_parent_set
    global BENCHMARK_PARENTS
    BENCHMARK_PARENTS = benchmark_parent_set()
    models = load_models()
    total_rows = 0
    started_all = time.perf_counter()
    with INPUT.open(encoding='utf-8', newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        chunk = []
        batch_index = 0
        source_index = 0
        for row in reader:
            chunk.append({'chembl_id': row['chembl_id'], 'canonical_smiles': row['canonical_smiles']})
            source_index += 1
            if len(chunk) == SHARD_ROWS:
                process_chunk(chunk, batch_index, total_rows, models, thresholds, manifest, started_all)
                total_rows += len(chunk); batch_index += 1; chunk = []
        if chunk:
            process_chunk(chunk, batch_index, total_rows, models, thresholds, manifest, started_all)
            total_rows += len(chunk)
    if total_rows != EXPECTED_ROWS:
        raise RuntimeError(f'Expected {EXPECTED_ROWS:,} input rows but found {total_rows:,}')
    manifest['status'] = 'all_batches_complete'
    manifest['rows_processed'] = total_rows
    atomic_json(MANIFEST, manifest)
    finalize(manifest, thresholds, threshold_validation, model_meta, input_meta)


def process_chunk(chunk, batch_index, start_row, models, thresholds, manifest, started_all):
    final_path = OUT_DIR / f'batch_{batch_index:04d}.tsv'
    expected_count = len(chunk)
    completed = manifest['completed_batches'].get(str(batch_index))
    if (completed and final_path.exists() and completed.get('rows') == expected_count
            and completed.get('sha256') == sha256(final_path)):
        print(f"Skip committed batch {batch_index + 1}: rows {start_row:,}-{start_row+expected_count-1:,}", flush=True)
        return
    if final_path.exists() and not completed:
        with final_path.open(encoding='utf-8', newline='') as f:
            existing = sum(1 for _ in csv.DictReader(f, delimiter='\t'))
        if existing == expected_count:
            manifest['completed_batches'][str(batch_index)] = {'rows': expected_count, 'recovered': True}
            atomic_json(MANIFEST, manifest)
            print(f'Recovered committed batch {batch_index + 1}', flush=True)
            return
        final_path.unlink()
    temp_path = final_path.with_suffix('.tsv.tmp')
    t0 = time.perf_counter()
    with temp_path.open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for start in range(0, len(chunk), INFER_BATCH):
            scored = score_smiles(models, chunk[start:start+INFER_BATCH], thresholds,
                                  start_row=start_row + start)
            writer.writerows(scored)
        f.flush(); os.fsync(f.fileno())
    os.replace(temp_path, final_path)
    elapsed = time.perf_counter() - t0
    manifest['completed_batches'][str(batch_index)] = {
        'rows': expected_count, 'start_row': start_row,
        'file': final_path.name, 'seconds': round(elapsed, 3),
        'sha256': sha256(final_path), 'committed_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
    }
    atomic_json(MANIFEST, manifest)
    done = sum(v.get('rows', 0) for v in manifest['completed_batches'].values())
    elapsed_all = time.perf_counter() - started_all
    rate = done / elapsed_all if elapsed_all else 0
    remain = (EXPECTED_ROWS - done) / rate / 3600 if rate else None
    print(f'Committed batch {batch_index + 1}: {done:,}/{EXPECTED_ROWS:,}; '
          f'{elapsed:.1f}s; estimated remaining {remain:.2f}h', flush=True)


def finalize(manifest, thresholds, threshold_validation, model_meta, input_meta):
    counts = Counter()
    out_temp = FINAL_GZ.with_suffix(FINAL_GZ.suffix + '.tmp')
    with gzip.open(out_temp, 'wt', encoding='utf-8', newline='') as out:
        writer = csv.DictWriter(out, fieldnames=FIELDS, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for batch_index in range((EXPECTED_ROWS + SHARD_ROWS - 1) // SHARD_ROWS):
            path = OUT_DIR / f'batch_{batch_index:04d}.tsv'
            if not path.exists():
                raise RuntimeError(f'Missing batch output {path}')
            with path.open(encoding='utf-8', newline='') as f:
                for row in csv.DictReader(f, delimiter='\t'):
                    writer.writerow(row)
                    for key in ('benchmark_exact_parent_duplicate', 'gcn_active', 'gat_active',
                                'attentivefp_active', 'consensus_2_of_3_active'):
                        counts[key] += int(row[key])
                    if int(row['benchmark_exact_parent_duplicate']):
                        counts['benchmark_duplicate_gat_active'] += int(row['gat_active'])
                        counts['benchmark_duplicate_consensus_active'] += int(row['consensus_2_of_3_active'])
                    else:
                        counts['nonbenchmark_gat_active'] += int(row['gat_active'])
                        counts['nonbenchmark_consensus_active'] += int(row['consensus_2_of_3_active'])
                    counts['gcn_gat_attentivefp_positive_votes_' + row['positive_model_votes']] += 1
    os.replace(out_temp, FINAL_GZ)
    summary = {
        'input': input_meta, 'model_checkpoints': model_meta,
        'thresholds_sigmoid_score_full_precision': thresholds,
        'threshold_selection_source': 'experiment/chembl_bace_external_validation_summary.json; scaffold calibration split Youden J thresholds',
        'threshold_validation': {k: v['calibration_metrics'] for k,v in threshold_validation.items()},
        'rows': EXPECTED_ROWS,
        'counts': dict(counts),
        'output_gzip_tsv': str(FINAL_GZ), 'resume_batches_directory': str(OUT_DIR),
        'batch_rows': SHARD_ROWS, 'inference_batch_rows': INFER_BATCH,
        'device': 'cpu', 'rdkit': rdBase.rdkitVersion, 'torch': torch.__version__,
        'admet_ai_executed': False,
        'notes': [
            'Sigmoid scores are not calibrated probabilities.',
            'benchmark duplicate means RDKit Cleanup/FragmentParent/Uncharger canonical parent overlap with any row of supplied MoleculeNet BACE CSV.',
            'GAT and 2-of-3 selections are separate calls; do not interpret as experimentally confirmed activity.',
        ],
    }
    atomic_json(FINAL_SUMMARY, summary)
    print(json.dumps(summary, indent=2, ensure_ascii=False), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--pilot', action='store_true')
    parser.add_argument('--pilot-n', type=int, default=1000)
    parser.add_argument('--full', action='store_true')
    args = parser.parse_args()
    if args.pilot == args.full:
        parser.error('Use exactly one of --pilot or --full')
    if args.pilot:
        # Pilot overlap set loaded locally without touching the full library.
        sys.path.insert(0, str(EXP))
        from build_bace_chembl_external_validation import benchmark_parent_set
        global BENCHMARK_PARENTS
        BENCHMARK_PARENTS = benchmark_parent_set()
        run_pilot(args.pilot_n)
    else:
        full_run()


if __name__ == '__main__':
    main()
