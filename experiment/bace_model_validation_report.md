# BACE 모델 점수 검증 및 부분 예측 시간 추정

작성일: 2026-12-13

## 데이터와 라벨

`models/bace/moleculenet_bace.csv`에는 1,513개 분자와 `Class`, `pIC50`, `Model` 열이 있다. `Class=1`은 BACE 억제 활성, `Class=0`은 비활성 라벨이다. `Class=1` 691개 중 674개는 pIC50≥7이고 17개는 그 미만이며, `Class=0` 822개 모두 pIC50<7이다. 그러므로 Class를 기준 라벨로 쓰고 pIC50≥7은 활성의 근사 정의로 해석한다. MoleculeNet/DeepChem은 BACE를 Class 분류와 pIC50 회귀 태스크로 제공한다 ([DeepChem 문서](https://deepchem.readthedocs.io/en/latest/api_reference/moleculenet.html?highlight=qm7), [MoleculeNet 논문](https://pmc.ncbi.nlm.nih.gov/articles/PMC5868307/)).

분할은 Train 203, Valid 45, Test 1,265개다. Valid가 활성 44개, 비활성 1개로 매우 불균형해 ROC AUC 등도 불안정하고, 이 데이터에서 임계값을 최적화하면 사실상 거의 모든 분자를 활성으로 부르는 결과가 된다.

## 구조 중복·누출 점검

RDKit canonical isomeric SMILES로 CSV를 다시 검사했을 때 Train/Valid/Test 간 정확한 구조 중복은 0건이었다. 분할 사이 Murcko scaffold는 Train–Valid 5개, Train–Test 59개, Valid–Test 5개가 공유된다. Morgan radius 2, 2048-bit 지문에서 Train의 가장 가까운 이웃 Tanimoto 유사도가 0.5 이상인 분자는 Valid 14/45, Test 1,081/1,265였고, Test에서는 0.7 이상이 500/1,265였다. 따라서 benchmark 분할은 정확 중복을 막았지만, Test는 구조적으로 Train에 가까운 유사체를 많이 포함한다.

필터 통과 ChEMBL 후보와 benchmark 전체를 exact canonical SMILES로 대조했을 때 겹치는 후보는 433개였다: CSV Train 55, Valid 5, Test 373개. 이 55개를 현 체크포인트의 학습 누출이라고 단정할 수는 없다. 체크포인트의 훈련 데이터·시점·split manifest가 없어 실제 학습 범위를 확인할 수 없기 때문이다. 보수적으로 provenance가 확인될 때까지 benchmark 구조 433개는 외부 성능 검증/신규 후보 주장 대상에서 제외해야 한다. Test와 scaffold 또는 고유사도로 겹치는 구조도 외부 일반화 성능 계산에서 별도로 표시한다.

## 체크포인트와 점수 의미

세 체크포인트는 DGL-LifeSci 모델로 엄격히 로드되며 출력 텐서는 분자마다 스칼라 1개다. GCN은 입력 원자 특성 74개, hidden 128, residual, WeightedSumAndMax readout 및 predictor hidden 16이다. GAT는 원자 특성 74개, 64차원 head 8개, mean aggregation, WeightedSumAndMax 및 predictor hidden 128이다. AttentiveFP는 원자 특성 74개와 결합 특성 13개, 2개 graph layer, 4개 message-passing timestep, graph feature 16이다.

모든 출력 헤드는 선형 출력이며 sigmoid가 모델 안에 포함되지 않았다. 검증 원점수는 GCN [-3.37, 5.63], GAT [-5.05, 4.66], AttentiveFP [-2.42, 2.12] 범위였다. 따라서 모델 출력 자체는 확률이 아닌 raw score/logit이다. sigmoid 변환 후 0.5는 raw score 0과 동치인 분류 경계지만, 보정 검증이 되지 않았으므로 sigmoid 값은 **확률 추정 점수**로만 부르고 calibrated probability로 해석하지 않는다.

체크포인트에 기록된 validation loss는 각각 GCN 0.394, GAT 0.431, AttentiveFP 0.526이다. 현재 CSV의 Valid 행에서 동일 logits BCE를 재계산하면 1.069, 1.032, 1.127로 일치하지 않는다. 학습 코드와 split manifest가 없어 해당 차이의 원인을 확정할 수 없고, 현 CSV Valid에서의 점수 품질을 체크포인트 메타데이터만으로 보증할 수 없다.

## 검증 성능과 선별 기준 제안

현재 Valid에서 sigmoid 점수 0.5 기준 ROC AUC는 GCN 0.636, GAT 0.364, AttentiveFP 0.614, 단순 평균 0.568이다. 44/45가 활성인 분할에서 평균정밀도(AP)가 약 0.98이라는 값은 활성 비율 기준선 0.978과 거의 같아 모델의 강한 선별력을 보여주지 않는다. 2-of-3 다수결도 19개를 활성으로 불렀지만 실제 비활성은 단 1개라 일반화 성능 증거로 충분하지 않다.

따라서 이 Valid로 운영 임계값을 확정하지 않는다. 현재 근거로 제시할 수 있는 규칙은 검증을 마친 활성 판정치가 아니라, 다음 검증 절차를 통과했을 때 적용할 **조건부 기준**이다.

1. 독립 외부 세트에서 각 모델별 raw score 임계값을 선택한다. 기본 통계 기준은 Youden J(민감도+특이도−1)를 최대화하는 값으로 두고, 목적이 높은 활성 회수율이면 예를 들어 민감도 ≥90%를 만족하는 범위에서 특이도를 최대화한다. 선택 목적은 결과를 보기 전에 고정하고 bootstrap 신뢰구간을 함께 산출한다.
2. 모델별 점수를 각각 보정(Platt 또는 isotonic; 보정은 개발 검증 데이터에만 fit)하고, 동일 외부 세트에서 ROC-AUC, PR-AUC, balanced accuracy, 민감도, 특이도, MCC, Brier/log loss 및 신뢰구간을 보고한다. AP는 유병률 기준선과 함께 해석한다.
3. 합의 양성은 세 모델 중 2개 이상이 각자 검증에서 정한 양성 기준을 넘는 경우로 정의한다. 합의가 단일 모델 또는 GCN/GAT 쌍보다 독립 test에서 민감도·특이도 균형이나 PR 성능을 개선하고, 신뢰구간상 큰 악화가 없을 때만 운영 규칙으로 채택한다. 그렇지 않으면 검증에서 우수하고 안정적인 단일 모델을 쓴다. AttentiveFP는 현재 제공 Valid의 ROC AUC가 0.614로 낮고 ensemble 이득도 확인되지 않아, 검증 전에는 동등 가중치 투표의 신뢰도를 높여주는 모델로 간주하지 않는다.
4. 모든 판정에 applicability-domain 표시를 붙인다. 예를 들어 학습 구조와의 최대 ECFP4 Tanimoto가 충분하지 않거나 모델 간 점수 분산이 큰 화합물은 “불확실/외삽”으로 보류한다. AD의 유사도 경계도 별도 validation에서 성능 대 coverage 곡선으로 고른다.

독립 검증 데이터는 확보 가능하다. 확인 시점의 ChEMBL API (ChEMBL 37, 2026-05-01 release)에서 사람 BACE1 단백질 표적 CHEMBL4822와 IC50 endpoint 조합은 13,777개 활동 레코드를 반환했다. 이 수치는 assay record 수이지 고유 분자 수나 사용 가능한 독립 라벨 수가 아니다. 외부 세트는 사람 단백질에 대한 직접 biochemical assay를 우선하고, exact `=` IC50와 명시된 단위를 표준화해 pIC50 기준을 적용해야 한다. 권장 주 분석 정의는 pIC50≥7을 활성, pIC50≤6을 비활성으로 두고 6–7 구간 및 관계가 `<`, `>`, `~`인 결과는 제외하는 것이다. 여러 assay/문헌에서 반복 측정된 분자는 assay 조건을 층화해 모순 라벨을 검토하고 분자 단위로 묶어야 한다. 시간 외부 세트는 체크포인트의 실제 학습 종료 시점 이후 문헌으로 구성해야 한다. 체크포인트 시점이 밝혀지지 않으면 2016년 이후라는 조건만으로 시간 독립성을 보장할 수 없으므로, 외부 검증으로 인증하지 않는다. benchmark/알려진 학습 데이터와 exact 구조 중복도 제거한다. pIC50≥7이 MoleculeNet Class=1과 완전히 일치하지 않으므로 benchmark 라벨과 외부 IC50 라벨은 일대일 동일 endpoint가 아니라는 점도 보고해야 한다. ChEMBL 문서는 activity와 assay 세부정보를 API에서 조회할 수 있음을 설명한다 ([ChEMBL Web Services](https://chembl.gitbook.io/chembl-interface-documentation/web-services/chembl-data-web-services), [BACE1 IC50 API query](https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id=CHEMBL4822&standard_type=IC50&limit=1)).

현재 제공 Test의 0.5 sigmoid 기준 진단 성능은 GCN ROC AUC 0.931, GAT 0.902, AttentiveFP 0.801이다. 그러나 Test의 85%는 Train 대비 Morgan Tanimoto≥0.5이고 체크포인트 학습 provenance가 없으므로 이를 신규 scaffold 외부 성능으로 해석하지 않는다. 체크포인트를 같은 benchmark Train에서 재학습할 수 있다면 scaffold-grouped nested CV를 통해 임계값을 고르고, 완전히 분리한 시간/외부 test를 마지막에 한 번 평가하는 설계가 더 적합하다. QSAR 적용영역은 예측의 신뢰 범위를 정의하는 핵심 검토 대상이다 ([OECD QSAR applicability-domain guidance](https://www.oecd.org/content/dam/oecd/en/publications/reports/2014/09/guidance-document-on-the-validation-of-quantitative-structure-activity-relationship-q-sar-models_g1ghcc68/9789264085442-en.pdf)).

## 부분 예측 및 시간

Lipinski 통과 목록 `experiment/chembl_ro5_unique.tsv`에서 seed 20261213으로 균일 추출한 1,000개를 세 모델 모두에 CPU 예측했다. RDKit 그래프 생성과 세 모델 추론을 포함해 5.77초, 초당 약 173개였다. 이 속도로 2,501,910개를 선형 외삽하면 약 14,425초(4.01시간)다. 분자 크기 분포, 파일 기록, 시스템 부하에 따라 실제 시간은 달라질 수 있으며 결과 기록 및 후처리는 추정에 포함되지 않는다. 전체 예측은 실행하지 않았다.

## 산출물

- `bace_validation_sample_test.py`: 모델 로딩, 벤치마크 평가 및 1,000개 표본 예측 스크립트
- `bace_model_validation_sample_summary.json`: 라벨 분포, 체크포인트 정보, split별 지표, 시간 측정
- `bace_sample_prediction_test.tsv`: 1,000개 결과. `raw_score`와 `sigmoid_score` 열을 구분하며 sigmoid 점수는 보정 확률이 아님

