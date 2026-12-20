# ChEMBL BACE1 검증 세트 구축 및 기존 모델 평가

작성일: 2026-12-13

## 목표와 판정

기존 GCN, GAT, AttentiveFP 체크포인트는 재학습하지 않았다. ChEMBL의 사람 BACE1 실험 IC50 자료를 정제해 MoleculeNet BACE CSV의 구조와 겹치지 않는 검증 집합을 만들고, 임계값은 scaffold calibration 쪽에서만 선택했다. 같은 scaffold를 공유하지 않는 lockbox에서 한 번 평가했다. 이는 제공 benchmark 데이터와 구조 중복이 없는 검증이지만, 체크포인트 자체의 학습 자료가 알려지지 않아 완전한 독립 검증이라고 단정할 수 없다.

## 데이터 취득과 정제

ChEMBL 37 Web Services에서 target `CHEMBL4822`, `standard_type=IC50`으로 13,777 activity records를 받았다. ChEMBL API는 activity, assay, 문서 연도 및 화합물 구조를 제공한다 ([ChEMBL Web Services](https://chembl.gitbook.io/chembl-interface-documentation/web-services/chembl-data-web-services); [BACE1 IC50 query](https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id=CHEMBL4822&standard_type=IC50&limit=1)).

선정 조건은 사람 대상, assay type B, exact relation `=`, IC50 단위 nM, ChEMBL validity flag 없음이었다. RDKit Cleanup → FragmentParent → Uncharger 표준화 후 canonical isomeric SMILES를 비교해 제공된 BACE CSV 1,513개 구조 전체와 parent 구조가 동일한 화합물을 제외했다. 활성은 pIC50≥7 (IC50≤100 nM), 비활성은 pIC50≤6 (IC50≥1,000 nM)으로 정의했고 6<pIC50<7 구간은 불확실하므로 제외했다. 동일 parent 구조의 여러 적격 기록은 하나로 합쳤고, 활성/비활성 라벨이 충돌하는 구조는 제외했다.

| 정제 항목 | 건수 |
|---|---:|
| API IC50 기록 | 13,777 |
| 비정확 관계(예: `<`, `>`) | 863 |
| ChEMBL validity flag 제외 | 190 |
| 6<pIC50<7 회색 구간 | 2,969 |
| MoleculeNet BACE exact standardized-parent 중복으로 제외한 적격 activity 기록 | 945 |
| 동일 라벨 반복 측정의 추가 기록 | 2,589 |
| 라벨 충돌 parent 구조 제외 | 101 |
| 최종 고유 parent 구조 | **5,880** |

최종 세트는 활성 3,594, 비활성 2,286이며 Murcko scaffold 2,299종이다. 표의 탈락 수는 해당 필터 단계에서 제외된 activity 기록 수이지 항상 고유 분자 수는 아니다. 현재 ChEMBL 추출의 assay가 서로 다르고 측정 조건도 다를 수 있으므로, exact IC50 기준으로 엄격히 걸렀어도 단일 균질 실험에서 얻은 정답 세트는 아니다. pIC50 cutoff는 MoleculeNet `Class`와 100% 일치하지 않는다.

## Calibration/lockbox 설계

최종 5,880개를 Murcko scaffold 단위로 분할해 calibration 2,941개와 lockbox 2,939개를 만들었다. 두 쪽의 scaffold 교집합은 0이다. Calibration에는 활성 2,086/비활성 855, lockbox에는 활성 1,508/비활성 1,431이 포함됐다. 활성 비율이 달라지는 점은 scaffold별 화학공간과 activity가 함께 달라질 수 있음을 보여준다.

각 모델의 출력은 logit형 raw score이므로 sigmoid 변환 점수를 임계값 선택에 썼다. 이 값은 보정된 확률이 아니다. Calibration에서 Youden J=민감도+특이도−1을 최대화하는 모델별 임계값을 선택한 뒤 lockbox에 고정 적용했다. 모델 학습/가중치는 그대로 두었다.

## 모델별 결과

`0.5` 기준은 기존 모델 헤드의 raw score 0 경계에 해당한다. 두 번째 평가는 calibration에서 선택한 Youden 임계값을 lockbox에서 평가했다.

| 모델 | 고정 0.5 ROC-AUC | Calibration Youden 임계값 (sigmoid 점수) | Calibration J | Lockbox ROC-AUC | Lockbox PR-AUC/AP | Lockbox BA | 민감도 | 특이도 | Lockbox J | MCC |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| GCN | 0.810 | 0.244 | 0.489 | 0.790 | 0.791 | 0.709 | 0.758 | 0.660 | 0.418 | 0.420 |
| GAT | 0.827 | 0.325 | 0.541 | **0.810** | **0.792** | **0.738** | 0.773 | **0.704** | **0.476** | **0.478** |
| AttentiveFP | 0.790 | 0.349 | 0.501 | 0.770 | 0.754 | 0.677 | **0.842** | 0.513 | 0.354 | 0.376 |

세 모델 모두 lockbox에서 무작위보다 나은 분류 신호를 보였고, GAT가 이 scaffold lockbox의 단일 모델 중 가장 균형 잡힌 결과를 냈다. AttentiveFP는 높은 민감도와 낮은 특이도 조합이다. AP는 lockbox 활성 비율(51.3%)의 기준선과 함께 해석해야 한다. 임계값 최적화의 성능은 calibration에서 J가 가장 높아지도록 고른 뒤 lockbox에서 낮아진 값이므로, calibration 수치 자체를 최종 기대 성능으로 제시하지 않았다.

## 합의 규칙 평가

각 모델의 고정된 Youden 임계값을 사용해 lockbox에서 표를 만들었다.

| 규칙 | Balanced accuracy | 민감도 | 특이도 | Youden J | MCC |
|---|---:|---:|---:|---:|---:|
| 2-of-3 | 0.726 | 0.807 | 0.644 | 0.451 | 0.458 |
| GCN AND GAT (둘 다 양성) | 0.735 | 0.698 | 0.772 | 0.470 | 0.471 |
| GAT 단독 | **0.738** | 0.773 | **0.704** | **0.476** | **0.478** |
| 3-of-3 | 0.729 | 0.656 | 0.801 | 0.457 | 0.461 |
| 하나라도 양성 | 0.670 | 0.908 | 0.431 | 0.340 | 0.389 |

2-of-3은 GAT 단독보다 민감도가 3.4%p 높지만 특이도는 6.0%p, balanced accuracy는 1.2%p, Youden J는 2.5%p 낮았다. 합의 규칙은 회수율을 선호할 때의 선택지로는 해석할 수 있지만 전체 분류 성능을 개선했다는 근거는 없다. 기본 운영 판정으로 채택하지 않고, 과제에서는 GAT를 주 모델, 2-of-3을 민감도 우선 대안으로 비교하는 것이 결과에 맞다. 작은 차이에 대한 통계적 유의성은 별도 scaffold-cluster bootstrap 신뢰구간을 계산하지 않았으므로 단정하지 않는다.

## 독립성 및 해석 한계

- MoleculeNet BACE 전체 CSV와 standardized parent 기준 exact 구조 중복은 제거했다. 최종 파일 자체 중복도 확인 결과 0건이다.
- 체크포인트에 저장된 것은 모델명, epoch, validation loss, seed뿐이다. 실제 학습 구조 목록, 데이터 cutoff, 분할 manifest가 없다. 따라서 정제된 ChEMBL 화합물이 체크포인트 학습에 쓰이지 않았다는 보장은 할 수 없다. 이 결과는 **MoleculeNet CSV에 대해 구조 독립적인 ChEMBL 평가**이며 체크포인트에 대한 완전히 입증된 외부 검증은 아니다.
- ChEMBL 레코드는 다수 assay/문헌에서 모였고, 표적 구성, substrate, 측정 프로토콜 차이가 잔존한다. 활성/비활성 두 구간 사이의 회색 구간을 제거했지만 assay 간 측정 편차를 없애지는 못한다.
- Scaffold lockbox는 같은 ChEMBL 추출물의 일부다. threshold 재사용을 막는 평가 분할이지, 별도 기관/시점에서 수집한 완전히 독립된 cohort가 아니다. 체크포인트 학습 시점이 확인되기 전에는 문헌 연도를 사용한 시간 독립성도 주장하지 않는다.
- Youden 임계값은 민감도와 특이도에 같은 가중치를 둔다. 실제 실험량이나 활성 회수율 목표가 정해지면 그 비용에 맞춘 기준을 calibration 쪽에서 사전 선택하고 새 lockbox에서 재검증해야 한다.

## 산출물과 재현

- `chembl_bace_ic50_raw.jsonl` — 원 API activity 응답을 JSON Lines로 캐시
- `chembl_bace_external_validation.tsv` — 고유 parent 구조의 적격 라벨과 assay/문헌 추적 필드
- `chembl_bace_external_validation_predictions.tsv` — 3개 모델 원점수, sigmoid 점수, 고정 임계값 분류, calibration/lockbox 표시와 합의 결과
- `chembl_bace_external_validation_summary.json` — 정제 계수, 임계값, 지표 및 체크포인트 한계
- `build_bace_chembl_external_validation.py` — 다운로드, 표준화, 중복/충돌 제거, 기존 체크포인트 평가 스크립트

전체 2,501,910개 ChEMBL 후보의 예측은 실행하지 않았다. 보고서 작성 시 과학적 분석 절차 지침도 참고했다: Kassis et al. (2026), [Scientific Agent Skills](https://doi.org/10.48550/arXiv.2609.00065).

