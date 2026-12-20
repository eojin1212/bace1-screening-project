# Lipinski 통과 ChEMBL 전체 BACE1 예측 결과

실행일: 2026-12-13

## 방법

`chembl_ro5_unique.tsv`의 2,501,910개 구조에 기존 GCN, GAT, AttentiveFP 체크포인트를 적용했다. 예측 점수는 원점수와 sigmoid 점수 모두 저장했다. 모델별 활성 판정은 ChEMBL scaffold calibration 세트에서 선택된 Youden J 임계값을 반올림 전 값으로 사용했다.

| 모델 | Sigmoid 점수 임계값 |
|---|---:|
| GCN | 0.24384154454834556 |
| GAT | 0.3246713823524972 |
| AttentiveFP | 0.3489111322869449 |

GAT 단독 선별은 `gat_sigmoid_score >= 0.3246713823524972`로 정했다. 2-of-3 합의는 각 모델이 자기 임계값 이상인 표가 세 개 중 두 개 이상일 때 양성으로 정했다. benchmark 중복 여부는 RDKit Cleanup, FragmentParent, Uncharger 후 canonical parent SMILES가 MoleculeNet BACE CSV의 어떤 구조와 일치하는지 표시했다.

## 선별 결과

| 결과 | 화합물 수 | 전체 비율 |
|---|---:|---:|
| GCN 양성 | 403,792 | 16.139% |
| GAT 양성 | **334,886** | **13.385%** |
| AttentiveFP 양성 | 770,562 | 30.799% |
| 2-of-3 합의 양성 | **420,156** | **16.793%** |

2-of-3는 GAT 단독보다 85,270개 더 많이 선별했다. 이는 GAT 단독 선별 수 대비 25.5% 증가다. 이 둘은 서로 다른 우선순위 정의이므로 결과 파일에 두 판정을 별도 열로 저장했다.

## Benchmark 구조 중복

- 전체 2,501,910개 중 benchmark standardized-parent와 정확히 중복된 구조: **567개 (0.0227%)**
- 중복 후보 중 GAT 양성: **285개**, 중복이 아닌 GAT 양성: **334,601개**
- 중복 후보 중 2-of-3 양성: **291개**, 중복이 아닌 2-of-3 양성: **419,865개**

중복 후보도 원래 점수/판정과 함께 결과에 유지하고 `benchmark_exact_parent_duplicate=1`로 표시했다. 새 후보 수를 볼 때에는 위의 중복 제외 수를 기준으로 볼 수 있다.

## 저장 및 무결성

예측은 10,000행 단위 251개 TSV shard로 저장했다. 각 shard는 완성 후 원자적으로 이름을 확정했고 manifest에 행 수, 범위, SHA-256을 기록했다. 재개 시 입력·모델·threshold 해시가 일치해야 하며 완료된 shard는 해시 확인 후 건너뛴다. 완료 후 gzip TSV로 합쳤다. 검증 결과 manifest에 251개 batch가 완료로 기록돼 있고 모든 shard SHA-256이 일치했으며 최종 gzip은 데이터 2,501,910행을 포함한다.

## 해석상 주의

Sigmoid 점수는 보정된 활성 확률이 아니다. Youden J는 민감도와 특이도에 같은 비중을 주는 선별 기준이며, 예측 양성은 실험 확인 활성을 뜻하지 않는다. 이번 결과는 기존 checkpoint의 구조 및 가중치를 그대로 적용한 가상 탐색이다. ChEMBL 외부 검증 세트는 제공 MoleculeNet BACE CSV와 standardized-parent 중복을 제거했지만, checkpoint 학습 데이터 전체와 학습 시점은 확인할 수 없어 checkpoint에 대해 완전히 독립된 외부 검증이라고 보증할 수 없다.

ADMET-AI는 실행하지 않았다.

## 산출물

- `bace_full_predictions.tsv.gz` — 2,501,910개 전체 모델 점수, 판정 및 benchmark 중복 플래그
- `bace_full_prediction_batches/` — 재개 가능한 251개 TSV shard와 manifest
- `bace_full_prediction_summary.json` — 임계값, 선택 개수, 중복 통계, 모델 및 입력 해시
- `bace_full_screen.py` — 파일럿, full run, resume 및 최종 요약 스크립트

