"""Evaluate saved BACE checkpoints on the supplied validation split and a bounded ChEMBL sample."""
from __future__ import annotations

import csv
import json
import math
import random
import time
from collections import Counter
from pathlib import Path

import dgl
import numpy as np
import torch
from dgllife.model import GCNPredictor, GATPredictor, AttentiveFPPredictor
from dgllife.utils import smiles_to_bigraph, CanonicalAtomFeaturizer, CanonicalBondFeaturizer
from rdkit import rdBase
from sklearn.metrics import (
    accuracy_score, average_precision_score, balanced_accuracy_score,
    brier_score_loss, f1_score, log_loss, precision_score, recall_score, roc_auc_score,
)

ROOT = Path(__file__).resolve().parents[1]
MODEL_DIR = ROOT / 'models' / 'bace'
DATASET = MODEL_DIR / 'moleculenet_bace.csv'
CANDIDATE_FILE = ROOT / 'experiment' / 'chembl_ro5_unique.tsv'
OUT_SUMMARY = ROOT / 'experiment' / 'bace_model_validation_sample_summary.json'
OUT_SAMPLE = ROOT / 'experiment' / 'bace_sample_prediction_test.tsv'
SAMPLE_N = 1000
SAMPLE_SEED = 20261213
BATCH_SIZE = 128

atom_featurizer = CanonicalAtomFeaturizer(atom_data_field='h')
bond_featurizer = CanonicalBondFeaturizer(bond_data_field='e', self_loop=True)

def make_graph(smiles: str):
    return smiles_to_bigraph(
        smiles, add_self_loop=True,
        node_featurizer=atom_featurizer,
        edge_featurizer=bond_featurizer,
    )

def model_builders():
    return {
        'gcn': lambda: GCNPredictor(
            in_feats=74, hidden_feats=[128], n_tasks=1, residual=[True],
            batchnorm=[False], predictor_hidden_feats=16,
        ),
        'gat': lambda: GATPredictor(
            in_feats=74, hidden_feats=[64], num_heads=[8], n_tasks=1,
            agg_modes=['mean'], residuals=[False], biases=[False],
            predictor_hidden_feats=128,
        ),
        'attentivefp': lambda: AttentiveFPPredictor(
            node_feat_size=74, edge_feat_size=13, num_layers=2,
            num_timesteps=4, graph_feat_size=16, n_tasks=1,
        ),
    }

CHECKPOINTS = {
    'gcn': 'gcn_canonical_bace.pth',
    'gat': 'gat_canonical_bace.pth',
    'attentivefp': 'attentivefp_canonical_bace.pth',
}

def forward(model, key, batch):
    graph, nodes, edges = batch
    if key == 'attentivefp':
        return model(graph, nodes, edges).reshape(-1)
    return model(graph, nodes).reshape(-1)

def metric_pack(y, p, threshold=0.5, probability_score=True):
    y = np.asarray(y, dtype=int)
    p = np.asarray(p, dtype=float)
    yh = (p >= threshold).astype(int)
    result = {
        'threshold': float(threshold),
        'roc_auc': float(roc_auc_score(y, p)) if len(set(y)) == 2 else None,
        'average_precision': float(average_precision_score(y, p)) if sum(y) else None,
        'accuracy': float(accuracy_score(y, yh)),
        'balanced_accuracy': float(balanced_accuracy_score(y, yh)),
        'precision': float(precision_score(y, yh, zero_division=0)),
        'recall': float(recall_score(y, yh, zero_division=0)),
        'f1': float(f1_score(y, yh, zero_division=0)),
        'predicted_active': int(yh.sum()),
        'confusion_matrix_tn_fp_fn_tp': [
            int(((y == 0) & (yh == 0)).sum()), int(((y == 0) & (yh == 1)).sum()),
            int(((y == 1) & (yh == 0)).sum()), int(((y == 1) & (yh == 1)).sum()),
        ],
    }
    if probability_score:
        result['brier'] = float(brier_score_loss(y, p))
        result['log_loss'] = float(log_loss(y, p, labels=[0, 1]))
    return result

def best_f1_threshold(y, p):
    candidates = sorted(set([0.0, 0.5, 1.0, *map(float, p)]))
    values = [(f1_score(y, p >= t, zero_division=0), t) for t in candidates]
    score, threshold = max(values, key=lambda item: (item[0], -abs(item[1] - 0.5)))
    return {'threshold': float(threshold), 'validation_f1': float(score)}

def batched_predict(model, key, smiles, batch_size=BATCH_SIZE):
    scores = []
    for start in range(0, len(smiles), batch_size):
        graphs = [make_graph(s) for s in smiles[start:start + batch_size]]
        bg = dgl.batch(graphs)
        batch = (bg, bg.ndata['h'], bg.edata['e'])
        with torch.no_grad():
            logits = forward(model, key, batch)
        scores.extend(logits.cpu().numpy().astype(float).tolist())
    return scores

def load_models():
    models, metadata = {}, {}
    for key, build in model_builders().items():
        ck = torch.load(MODEL_DIR / CHECKPOINTS[key], map_location='cpu', weights_only=True)
        model = build()
        model.load_state_dict(ck['model_state_dict'], strict=True)
        model.eval()
        models[key] = model
        metadata[key] = {k: v for k, v in ck.items() if k != 'model_state_dict'}
    return models, metadata

def main():
    summary = {
        'runtime': {'python_torch': torch.__version__, 'rdkit': rdBase.rdkitVersion,
                    'dgl': dgl.__version__, 'device': 'cpu', 'sample_seed': SAMPLE_SEED,
                    'sample_size_requested': SAMPLE_N, 'batch_size': BATCH_SIZE},
        'files': {'validation_data': str(DATASET), 'screening_subset': str(CANDIDATE_FILE)},
    }

    split_records, split_counts, split_labels, label_pic50 = {}, Counter(), {}, Counter()
    with DATASET.open(encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f)
        for row in reader:
            label = int(float(row['Class']))
            split = row['Model'].strip()
            pic50 = float(row['pIC50'])
            split_counts[split] += 1
            split_labels.setdefault(split, Counter())[label] += 1
            label_pic50[(label, int(pic50 >= 7.0))] += 1
            split_records.setdefault(split, []).append({'smiles': row['mol'], 'label': label,
                                                        'cid': row['CID'], 'pic50': pic50})
    records = split_records.get('Valid', [])
    summary['dataset'] = {
        'rows': int(sum(split_counts.values())),
        'split_counts': dict(split_counts),
        'label_counts': {str(s): {str(k): v for k, v in c.items()} for s, c in split_labels.items()},
        'label_vs_pic50_ge_7': {f'class_{a}_pic50_ge_7_{b}': v for (a,b),v in label_pic50.items()},
        'valid_rows': len(records),
    }
    if not records:
        raise RuntimeError('CSV has no Model=Valid rows')

    models, checkpoint_metadata = load_models()
    summary['checkpoint_metadata'] = checkpoint_metadata
    valid_smiles = [r['smiles'] for r in records]
    y_valid = [r['label'] for r in records]
    val_probs, bce_logits = {}, {}
    summary['split_evaluation'] = {}
    for key, model in models.items():
        for split_name, split_rows in split_records.items():
            split_smiles = [r['smiles'] for r in split_rows]
            y_split = np.asarray([r['label'] for r in split_rows], dtype=int)
            split_logits = batched_predict(model, key, split_smiles)
            split_probs = torch.sigmoid(torch.tensor(split_logits, dtype=torch.float64)).numpy()
            split_bce = float(torch.nn.functional.binary_cross_entropy_with_logits(
                torch.tensor(split_logits, dtype=torch.float64), torch.tensor(y_split, dtype=torch.float64)
            ))
            summary['split_evaluation'].setdefault(split_name, {})[key] = {
                'n': len(y_split),
                'class_counts': {str(k): v for k, v in Counter(map(int, y_split)).items()},
                'bce_with_logits': split_bce,
        'metrics_at_sigmoid_score_0_5': metric_pack(y_split, split_probs, 0.5),
            }
        logits = batched_predict(model, key, valid_smiles)
        p = torch.sigmoid(torch.tensor(logits, dtype=torch.float64)).numpy()
        val_probs[key] = p
        with torch.no_grad():
            bce_logits[key] = float(torch.nn.functional.binary_cross_entropy_with_logits(
                torch.tensor(logits, dtype=torch.float64), torch.tensor(y_valid, dtype=torch.float64)
            ))
        summary.setdefault('validation', {})[key] = {
            'raw_score_min': min(logits), 'raw_score_max': max(logits),
            'raw_score_is_bounded_0_1': bool(min(logits) >= 0 and max(logits) <= 1),
            'bce_with_logits': bce_logits[key],
            'checkpoint_recorded_validation_loss': checkpoint_metadata[key].get('validation_loss'),
            'metrics_at_sigmoid_score_0_5': metric_pack(y_valid, p, 0.5),
            'best_f1_threshold_on_same_validation_set_exploratory': best_f1_threshold(y_valid, p),
        }

    mean_prob = sum(val_probs.values()) / len(val_probs)
    vote_prob = sum((p >= 0.5).astype(int) for p in val_probs.values()) / len(val_probs)
    summary['validation']['ensemble_mean_sigmoid_score'] = {
        'metrics_at_sigmoid_score_0_5': metric_pack(y_valid, mean_prob, 0.5),
        'two_of_three_vote_metrics': metric_pack(y_valid, vote_prob, 0.5, probability_score=False),
        'best_f1_threshold_on_same_validation_set_exploratory': best_f1_threshold(y_valid, mean_prob),
    }

    # Uniform reservoir sampling from the filtered full file; only the fixed sample is scored.
    rng = random.Random(SAMPLE_SEED)
    sample = []
    eligible = 0
    with CANDIDATE_FILE.open(encoding='utf-8', newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            eligible += 1
            item = {'chembl_id': row['chembl_id'], 'smiles': row['canonical_smiles']}
            if len(sample) < SAMPLE_N:
                sample.append(item)
            else:
                j = rng.randrange(eligible)
                if j < SAMPLE_N:
                    sample[j] = item
    summary['runtime']['candidate_rows_seen_for_sampling'] = eligible
    summary['runtime']['sample_size_actual'] = len(sample)

    sample_smiles = [r['smiles'] for r in sample]
    prediction_started = time.perf_counter()
    sample_scores = {key: batched_predict(model, key, sample_smiles) for key, model in models.items()}
    score_seconds = time.perf_counter() - prediction_started
    probs = {key: [1.0 / (1.0 + math.exp(-max(-80, min(80, x)))) for x in values]
             for key, values in sample_scores.items()}
    ensemble = [sum(probs[key][i] for key in probs) / len(probs) for i in range(len(sample))]
    predictions_per_second = len(sample) / score_seconds if score_seconds else None
    total_candidates = eligible
    summary['runtime'].update({
        'prediction_seconds_sample_all_three': round(score_seconds, 4),
        'sample_predictions_per_second_all_three': round(predictions_per_second, 3) if predictions_per_second else None,
        'full_2_501_910_estimated_seconds_at_sample_rate': round(total_candidates / predictions_per_second, 1) if predictions_per_second else None,
        'full_estimate_hours_at_sample_rate': round(total_candidates / predictions_per_second / 3600, 3) if predictions_per_second else None,
        'estimate_scope': 'Includes RDKit graph construction and CPU inference for three models; excludes output serialization and downstream ADMET.'
    })
    sample_counts = Counter()
    with OUT_SAMPLE.open('w', encoding='utf-8', newline='') as f:
        fields = ['chembl_id','canonical_smiles','gcn_raw_score','gcn_sigmoid_score','gat_raw_score','gat_sigmoid_score',
                  'attentivefp_raw_score','attentivefp_sigmoid_score','ensemble_mean_sigmoid_score','models_sigmoid_score_ge_0_5']
        writer = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for i, item in enumerate(sample):
            votes = sum(probs[k][i] >= 0.5 for k in probs)
            sample_counts[str(votes)] += 1
            writer.writerow({
                'chembl_id': item['chembl_id'], 'canonical_smiles': item['smiles'],
                'gcn_raw_score': f'{sample_scores["gcn"][i]:.8g}', 'gcn_sigmoid_score': f'{probs["gcn"][i]:.8g}',
                'gat_raw_score': f'{sample_scores["gat"][i]:.8g}', 'gat_sigmoid_score': f'{probs["gat"][i]:.8g}',
                'attentivefp_raw_score': f'{sample_scores["attentivefp"][i]:.8g}',
                'attentivefp_sigmoid_score': f'{probs["attentivefp"][i]:.8g}',
                'ensemble_mean_sigmoid_score': f'{ensemble[i]:.8g}', 'models_sigmoid_score_ge_0_5': votes,
            })
    summary['runtime']['sample_vote_counts_at_0_5'] = dict(sample_counts)
    summary['runtime']['sample_probability_summary'] = {
        key: {'min': min(values), 'median': sorted(values)[len(values)//2], 'max': max(values)}
        for key, values in probs.items()
    }
    OUT_SUMMARY.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding='utf-8')
    print(json.dumps(summary, indent=2, ensure_ascii=False))

if __name__ == '__main__':
    main()
