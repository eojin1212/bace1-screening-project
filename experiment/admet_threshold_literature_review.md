# ADMET-AI 분류·연속형 임계값 설정 근거 조사 보고서

작성일: 2026-12-13  
비고: 문헌·공식 문서·소스코드·내장 참조 분포 조사 보고서이며, 추가 필터링은 실행하지 않았다.

---

## 1. ADMET-AI 공식 논문·문서·소스코드 확인 결과

### 1-1. 공식 임계값 유무
ADMET-AI는 **31개 분류형 항목에 대해 공식적인 고정 이진 임계값(cutoff)을 정의하지 않는다.**

- **공식 논문** (Swanson et al., 2024, *Bioinformatics* 40(7):btae416, *"ADMET-AI: a machine learning ADMET platform for evaluation of large-scale chemical libraries"*):
  - Therapeutics Data Commons (TDC; Huang et al., 2021) 41개 벤치마크(분류 31개, 회귀 10개)에 대해 멀티태스크 Chemprop-RDKit 5-모델 앙상블을 학습했다.
  - 논문은 **임의의 절대 임계값 설정이 표적·질환·투여경로에 따라 타당하지 않음**을 명시하고, 대신 DrugBank 승인 약물 참조 집합(현재 v2.0.1 내장 **2,845개**, 논문 v1 시점 2,579개) 대비 백분위(`*_drugbank_approved_percentile`)와 **ATC 코드 기반 치료군별 상대 비교**(예: 신경계/CNS 약물 ATC `N`, 388개)를 공식 해석 방법으로 제시한다.
- **설치된 소스코드 및 체크포인트 직접 검증** (`admet-gpu-env/Lib/site-packages/admet_ai`, v2.0.1):
  - `admet_model.py`, `admet_predict.py`, `admet_info.py`, `plot.py`, `web/app/` 전체를 검색한 결과 **분류 확률 임계값(`0.5` 등)이 코드 어디에도 존재하지 않는다.**
  - 유일한 threshold 상수는 `web/app/config.py:10`의 `LOW_PERFORMANCE_THRESHOLD = 0.6`이나, 이는 예측값 컷오프가 아니라 **웹 UI에서 모델 자체의 TDC 성능(AUROC 또는 R²)이 0.6 미만인 항목에 주의 표시를 붙이는 기준**이다.
  - `resources/models/admet_classification/model_0.pt` 체크포인트 하이퍼파라미터 확인 결과:
    - `predictor`: `BinaryClassificationFFN` (`n_tasks=31`)
    - `metrics`: `[BinaryAUROC(), BinaryAUPRC()]` (임계값 비의존 순위 지표)
    - `criterion`: `None` (기본 비가중 BCE loss)
    - **`output_transform`: `None` (Platt scaling / Isotonic / Temperature scaling 등 사후 확률 보정 미적용)**
    - **`threshold`: `None` (임계값 미저장)**
- **주의 사항 (`plot.py:146`)**: ADMET-AI 웹 기본 방사형 차트(`plot_radial_summary`)는 말초 약물을 가정해 `100 - BBB_Martins_percentile`("Blood-Brain Barrier Safe")로 방향을 반전해 그린다. **알츠하이머 CNS BACE1 억제제에서는 반대로 높은 `BBB_Martins`가 필수**이므로 기본 차트 방향을 그대로 적용하면 안 된다.

---

## 2. `0.5` 일괄 적용의 타당성 검토

**결론: 31개 분류형 항목 전체에 `0.5`를 일괄 적용하는 것은 과학적으로 타당하지 않다.**

1. **사후 보정 부재 및 클래스 불균형에 따른 확률 편향**:
   - 체크포인트 확인 결과 ADMET-AI 분류 모델은 사후 확률 보정 없이 비가중 BCE로 학습되었다. TDC 31개 분류 태스크는 양성 비율(prevalence)이 5% 미만(`NR-AR`, `NR-ER-LBD`, `ClinTox` 등)부터 70–85% 이상(`HIA_Hou`, `BBB_Martins` 등)까지 크게 다르다.
   - **Esposito et al. (2021, *J. Chem. Inf. Model.*, GHOST)**은 불균형 신약개발 분류 데이터에서 기본 `0.5` 임계값이 거의 항상 비최적이며 다수 클래스를 과대 예측함을 입증하고, 모델 재학습 없이 검증 데이터로 임계값을 이동(threshold shifting)하는 절차를 제시했다.
2. **DrugBank 승인 약물(N=2,845) 및 승인 CNS 약물(ATC `N`, N=388) 실증 분포와의 괴리**:
   - `admet_ai` 내장 `drugbank_approved.csv` 분포를 직접 집계한 결과, **`0.5`는 항목별로 완전히 다른 엄격도**를 보인다:
     - **`hERG`**: 전체 승인 약물의 **37.2%**, **승인 CNS 약물(388개)의 53.9%**가 `hERG ≥ 0.5`(CNS 중앙값 **0.573**). `hERG < 0.5`를 일괄 적용하면 실제 시판 CNS 약물 절반 이상이 탈락한다.
     - **`DILI`**: 전체 승인 약물의 **44.3%**, 승인 CNS 약물의 **30.4%**가 `DILI ≥ 0.5`. 특히 본 과제 BACE1 후보 419,865개는 `DILI` 중앙값이 **0.936**(`≥0.5` 비율 **93.1%**)으로, `0.5` 적용 시 후보 대부분이 소실된다.
     - **`BBB_Martins`**: 전체 승인 약물의 **67.1%**가 `≥0.5`이나, **승인 CNS 약물(388개)**은 p25=**0.882**, 중앙값=**0.957**(`≥0.5` 비율 **93.0%**). CNS 약물 선별 관점에서는 `0.5`가 오히려 느슨한 하한에 가깝다.
     - **`ClinTox`**: 전체 승인 약물의 `≥0.5` 비율은 **7.6%**(p75=0.250)에 불과해, `hERG`/`DILI`와 정반대 방향의 엄격도를 보인다.
3. **선행 ADMET 플랫폼의 의사결정 체계**:
   - **ADMETlab 2.0 / 3.0** (Xiong et al., 2021 *Nucleic Acids Res.*; Fu et al., 2024 *Nucleic Acids Res.*)은 단일 `0.5` 이분법 대신 **0.3과 0.7을 경계로 한 3구간 경험적 기준**(`0.0–0.3`: 저확률 / `0.3–0.7`: 경계·불확실 구간 / `0.7–1.0`: 고확률)을 제시하며, `0.3–0.7` 구간은 단독 탈락보다 다중 지표·후속 실험 검토 대상으로 취급한다.
4. **오분류 비용(FP vs FN)의 비대칭성**:
   - 독성(AMES, hERG, DILI)은 위음성(독성 분자를 안전으로 오판) 비용이 큰 반면, 초기 가상 스크리닝에서 과도하게 낮은 단일 컷오프는 활성 스캐폴드를 과도하게 제거한다. 따라서 항목별 특성·검증 임계값·CNS 참조 백분위·다중 파라미터 우선순위(MPO/티어링)를 결합하는 설계가 합리적이다.

---

## 3. 핵심 4개 항목 집중 검토 (`BBB_Martins`, `hERG`, `DILI`, `AMES`)

| 항목 | 원 출처 및 TDC 라벨 정의 | TDC N / ADMET-AI AUROC·AUPRC | DrugBank 전체 (N=2,845) 중앙값 (≥0.5) | DrugBank CNS ATC-N (N=388) p25 / p50 / p75 (≥0.5) | 본 과제 BACE1 419,865개 중앙값 (≥0.5) | `0.5` 타당성 및 권고 방향 |
|---|---|---:|---:|---:|---:|---|
| **`BBB_Martins`** | Martins et al. (2012, *JCIM*); `logBB ≥ -1`을 BBB+(1), `<-1`을 BBB-(0) (양성 우세 ~65–76%) | 1,975 / **0.900** · 0.959 | 0.718 (67.1%) | **0.882 / 0.957 / 0.981** (93.0%) | 0.560 (58.1%) | `0.5`는 CNS 관점에서 느슨한 최소 하한. **최소 ≥0.5, 우수 CNS 후보 ≥0.7~0.85(또는 CNS 백분위 고려)** 계층화 권장 |
| **`hERG`** | Wang et al. (2016, *Mol. Pharm.*); hERG 차단제(1, 일반적으로 IC50 ≤ 10 μM) vs 비차단제(0) | 648 / **0.839** · 0.906 | 0.295 (37.2%) | **0.168 / 0.573 / 0.915** (**53.9%**) | **0.812** (**85.2%**) | **`0.5` 일괄 적용 부적합** (승인 CNS 약물 53.9% 탈락). ChEMBL `CHEMBL240` 외부 검증으로 임계값 재산정 또는 `<0.7`(고위험 배제) + `<0.5`(우수 티어) 계층화 권장 |
| **`DILI`** | Xu et al. (2015, *JCIM*, FDA NCTR/DILIrank); DILI 유발(1, 236개) vs 비유발(0, 239개, ~49.7%) | **475** / **0.881** · 0.878 | 0.403 (44.3%) | **0.152 / 0.306 / 0.655** (30.4%) | **0.936** (**93.1%**) | **`0.5` 일괄 적용 매우 부적합**. 소규모 약물 데이터(N=475) 학습으로 ChEMBL 화학공간에서 심각한 고점수 외삽 발생. DILIst 외부 검증 또는 고위험 완화 컷오프 + 순위화 병행 필요 |
| **`AMES`** | Xu et al. (2012, *JCIM*) / Hansen et al. (2009, *JCIM*); 박테리아 역돌연변이 양성(1) vs 음성(0) (균형 ~45–55%) | **7,255** / **0.882** · 0.896 | 0.220 (20.9%) | **0.112 / 0.213 / 0.394** (14.9%) | 0.306 (24.8%) | **4개 중 `0.5` 타당성이 가장 높음**. 대규모·균형 학습 데이터이며 유전독성은 임상 진입 치명 사유(ICH M7) → `<0.5`(또는 보수적 `<0.3`) 하드 컷오프 적용 근거 충분 |

### 항목별 핵심 보충 근거
- **`BBB_Martins`**: 원 데이터셋의 양성 정의 `logBB ≥ -1` 자체가 뇌/혈장 농도비 0.1 이상을 포함하는 완화된 기준이다(강한 CNS 투과 기준은 흔히 `logBB ≥ 0` 또는 `≥ -0.3`). 따라서 ADMET-AI `BBB_Martins ≥ 0.5`만으로 충분한 뇌 투과를 보장하지 못하며, **CNS MPO (MW, TPSA, HBD, logP/logD)** 및 **DrugBank ATC `N` 분포(p25=0.882)**와 병행 해석해야 한다.
- **`hERG`**: BACE1 억제제는 활성부위 아스파르트산(Asp32/Asp228)과 상호작용하기 위해 염기성 아민과 지용성 고리를 포함하는 경우가 많아, hERG 채널의 전형적 약리단과 구조적으로 겹친다(Wager et al., 2010/2016). 또한 TDC `hERG`는 N=648로 작고 10 μM 컷오프가 비교적 넓어, 실제 승인 CNS 약물에서도 절반 이상이 `≥0.5`로 예측된다.
- **`DILI`**: TDC `DILI`는 475개 승인·철수 약물만으로 학습되어 화학적 적용영역(applicability domain)이 좁다. 본 과제 BACE1 후보 419,865개는 DrugBank 대비 분자량(중앙 백분위 80.1%)과 지용성(72.8%)이 큰 편이어서 DILI 점수가 0.9 이상으로 치우친다. 따라서 `DILI < 0.5`를 1차 하드 컷오프로 쓰면 적용영역 외삽 편향에 의해 후보군이 과도하게 왜곡될 위험이 크다.
- **`AMES`**: 7,255개 화합물로 학습되어 ADMET-AI 독성 분류 모델 중 데이터 규모가 가장 크고 클래스 균형도 양호하며, DrugBank CNS 승인 약물의 85.1%가 `<0.5`에 분포한다. 유전독성(mutagenicity)은 알츠하이머 같은 만성 질환 치료제에서 허용 불가 리스크이므로 `AMES < 0.5`(또는 엄격 티어 `<0.3`) 적용이 가장 타당하다.

---

## 4. 검증 데이터를 활용한 항목별 임계값 산정 가능성

### 4-1. 결정적 주의: TDC 원본 재사용 시 데이터 누출(Data Leakage)
ADMET-AI의 5-모델 앙상블은 TDC의 5개 교차 분할 전체에 걸쳐 학습되었기 때문에(Swanson et al., 2024), **TDC 원본 데이터를 그대로 가져와 임계값을 최적화하면 학습 데이터 누출이 발생**하여 성능이 과대 추정되고 임계값이 왜곡된다. 따라서 반드시 **TDC 학습 구조와 standardized-parent 기준 exact 중복을 제거한 독립 외부 데이터셋**을 사용해야 한다(앞서 수행한 BACE1 ChEMBL 외부 검증과 동일한 원칙).

### 4-2. 항목별 외부 검증 데이터 확보 및 임계값 산정 가능성

| 항목 | 독립 외부 검증 데이터 소스 | 실현 가능성 | 비고 및 한계 |
|---|---|---|---|
| **`hERG`** | **ChEMBL 37 human hERG (`CHEMBL240`) IC50** (API 취득 가능, 수만 건) 또는 **Karim et al. (2021) CardioTox** (~13,445개) | **매우 높음** | TDC `hERG`(648개)와 standardized-parent 중복 제거 후에도 수천~1만 개 이상 외부 화합물 확보 가능. IC50 ≤ 10 μM(TDC 정의) 및 ≤ 1 μM(강력 차단) 기준별 보정·Youden J / 민감도 우선 임계값 산정 가능 |
| **`BBB_Martins`** | **B3DB** (Meng et al., 2021, *Sci. Data*, ~7,807개 화합물; `logBB` 및 BBB+/BBB- 포함) | **높음** | TDC `BBB_Martins`(1,975개)와 중복 제거 후 수천 개 순수 외부 구조 확보 가능. `logBB ≥ -1` 및 `≥ 0` 기준별 임계값 비교 가능 |
| **`DILI`** | **FDA DILIst** (Thakkar et al., 2020, *Arch. Toxicol.*, 1,279개 약물) / **DILIrank v2** (Chen et al., 2016) | **중간** | TDC `DILI`(475개) 중복 제거 후 약 600–800개 수준 외부 약물 확보 가능(임상 약물 중심이므로 ChEMBL 신규 스캐폴드 외삽 한계는 잔존; scaffold 분할 + bootstrap 신뢰구간 필요) |
| **`AMES`** | **ISSTY / OECD QSAR Toolbox / ChEMBL Ames** (Hansen et al., 2009는 TDC `AMES`와 상당 부분 중복) | **중간~낮음** | TDC `AMES`(7,255개)가 이미 주요 공개 Ames 데이터를 상당수 포함하므로 중복 제거 후 잔여 외부 표본 규모 사전 확인 필요 |
| **기타 27개 분류 항목** | 대부분 외부 균질 라벨 구축 비용 큼 (단, CYP 억제는 ChEMBL/PubChem 보강 가능) | **낮음~선택적** | 외부 검증이 어려운 항목은 **DrugBank 전체 / CNS ATC `N` 참조 백분위** + **ADMETlab 0.3/0.7 구간 기준** 적용이 현실적 |

### 4-3. 외부 검증 기반 임계값 산정 권장 프로토콜
외부 검증 세트를 구축해 임계값을 산정한다면, 앞서 BACE1 외부 검증에서 적용한 엄격한 절차를 그대로 확장할 수 있다:
1. RDKit 표준화(Cleanup → FragmentParent → Uncharger) 후 **TDC 원 학습 세트와 exact parent 중복 제거**.
2. 외부 데이터를 **Murcko scaffold 단위로 Calibration / Lockbox 분할** (scaffold 교집합 0).
3. Calibration에서 **확률 보정 진단(ECE, Brier score)** 및 목적별 임계값 선택:
   - 균형 기준: **Youden J** 또는 **MCC 최대화** (GHOST; Esposito et al., 2021).
   - 안전성 우선(hERG, DILI, AMES): 목표 민감도(예: ≥80–85%) 제약 하 특이도 최대화.
   - 뇌 투과 우선(BBB): 목표 정밀도 또는 균형 정확도 최대화.
4. Lockbox에서 단 한 번 고정 평가하여 성능과 bootstrap 신뢰구간을 보고.

---

## 5. 연속형 항목(물성 11개 + 회귀 10개)의 문헌 기반 선별 기준

### 5-1. 물리화학적 특성 (CNS MPO 중심; Wager et al., 2010 & 2016)
Wager et al. (2010, *ACS Chem. Neurosci.* 1:435–449; 2016, *ACS Chem. Neurosci.* 7:767–775)의 **CNS MPO**는 6개 물성을 0~1 선형 바람직도 함수로 점수화(총점 0–6, **목표 ≥ 4.0**)하며, BACE1 억제제 최적화에 널리 쓰였다.

| 컬럼명 | 문헌 기반 최적 범위 ($T_0=1.0$) | 허용 경계 ($T_0=0.0$ 또는 일반 상한) | DrugBank CNS (N=388) IQR | 출처 및 BACE1 적용 참고 |
|---|---|---|---|---|
| `molecular_weight` | **≤ 360 Da** | **≥ 500 Da** (CNS 확장 시 400–450 Da 선호) | 231 – 352 Da | Wager et al. (2010); BACE1 활성부위 특성상 450 Da 이하가 현실적 절충선 |
| `logP` | **≤ 3.0** (CNS 적정 1–3) | **≥ 5.0** (CNS 적정 1–4) | 1.51 – 3.84 | Wager et al. (2010); 지나치게 낮으면 BBB↓, 높으면 용해도↓·hERG↑ |
| `tpsa` | **40 – 90 Å²** (이상적 <60–70 Å²) | **< 20 또는 ≥ 120 Å²** | 29.5 – 66.4 Å² | Wager et al. (2010); Kelder et al. (1999, *Pharm. Res.*): CNS <60–70 Å², 일반 상한 <90 Å² |
| `hydrogen_bond_donors` | **0** (1→0.75, 2→0.5, 3→0.25) | **≥ 4** (CNS 권장 **≤ 2–3**) | 0 – 2 | Wager et al. (2010); BACE1 Asp dyad 결합으로 1–2 HBD가 흔함 |
| `hydrogen_bond_acceptors` | **≤ 7–8** | **≤ 10** (Lipinski) | - | Lipinski et al. (1997); CNS 약물은 극성 제한으로 ≤7–8 선호 |
| `Lipinski` | **4 / 4** | **≥ 3 / 4** (현재 라이브러리 하한) | - | Lipinski et al. (1997, *Adv. Drug Deliv. Rev.*) |
| `QED` | **≥ 0.60** (우수 CNS 수준) | **≥ 0.45–0.50** (일반 약물유사성) | 0.610 – 0.812 | Bickerton et al. (2012, *Nat. Chem.*) |
| `PAINS_alert` / `NIH_alert` / `BRENK_alert` | **모두 0** | PAINS=0, NIH=0, BRENK≤0(또는 ≤1) | - | Baell & Holloway (2010, *J. Med. Chem.*); Brenk et al. (2008, *ChemMedChem*) |
| `stereo_centers` | **≤ 2** | **≤ 3–4** | - | 합성 난이도·이성질체 분리 부담 경감 |

*(참고: Wager CNS MPO의 6번째 항목인 최강 염기성 `pKa`는 ADMET-AI 출력에 포함되지 않으므로, 나머지 5개 항목(`MW`, `logP`, `Lipophilicity_AstraZeneca` ≈ logD7.4, `tpsa`, `HBD`) 기반의 5-파라미터 CNS MPO(0–5점)로 재구성하거나 RDKit/외부 pKa 추정치와 결합할 수 있다.)*

### 5-2. ADMET 회귀 항목 10개 (모델 TDC R² 신뢰도 반영)

| 컬럼명 | ADMET-AI TDC R² | 문헌 기반 바람직 기준 | DrugBank CNS IQR | 활용 권고 |
|---|---:|---|---|---|
| `Solubility_AqSolDB` | **0.817** | **`log S > -4`** 양호 (최소 `> -5`, `<-6` 난용성 배제) | -3.96 ~ -1.85 | **적극 활용** (Sorkun et al., 2019 *Sci. Data*; ADMETlab 기준) |
| `Lipophilicity_AstraZeneca` | **0.771** | **logD7.4 1.0 – 3.5** (CNS MPO ≤2 최적, ≤4 상한) | 0.70 ~ 2.62 | **적극 활용** (Wager et al., 2010; AstraZeneca TDC) |
| `Caco2_Wang` | **0.707** | **`> -5.15`** log(10⁻⁶ cm/s) 양호 | -4.81 ~ -4.40 | **적극 활용** (Wang et al., 2016 *JCIM*; ADMETlab 기준) |
| `HydrationFreeEnergy_FreeSolv` | **0.888** | 극단적 음수(과도한 친수성) 회피 | - | 보조 물리 지표 (단독 컷오프 비권장; Mobley & Guthrie, 2014) |
| `LD50_Zhu` | **0.596** | **낮을수록 안전** (`< 3.0–3.5`, `> 4.0` 고독성 주의; 단위 `log(1/(mol/kg))`) | 2.29 ~ 2.93 | 보조 독성 지표 (Zhu et al., 2009 *Chem. Res. Toxicol.*) |
| `PPBR_AZ` | **0.589** | **`< 90%`** 이상적, **`< 95%`** 허용 (`>99%` 극고결합 주의) | 49.0 ~ 88.9% | 보조 지표 (비제약 외삽 `>100%`/음수 주의; ADMETlab `<90%` 기준) |
| `Clearance_Microsome_AZ` | 0.277 | 낮을수록 대사 안정성↑ (참고: `<50` μL/min/mg) | - | **R² 낮음 — 하드 컷오프 비권장**, 참고·순위 보조만 |
| `Clearance_Hepatocyte_AZ` | 0.264 | 낮을수록 대사 안정성↑ (참고: `<30` μL/min/10⁶ cells) | - | **R² 낮음 — 하드 컷오프 비권장**, 참고·순위 보조만 |
| **`VDss_Lombardo`** | **-1.211** | (문헌 일반 0.04–20 L/kg) | - | **필터링 제외 권고** (음의 R², 본 데이터에서도 음수 외삽 다수) |
| **`Half_Life_Obach`** | **-2.386** | (문헌 일반 >3 hr) | - | **필터링 제외 권고** (음의 R², 본 데이터에서도 음수 외삽 다수) |

---

## 6. 주요 참고 문헌

1. Swanson, K. et al. (2024). ADMET-AI: a machine learning ADMET platform for evaluation of large-scale chemical libraries. *Bioinformatics*, 40(7), btae416.
2. Huang, K. et al. (2021). Therapeutics Data Commons: Machine Learning Datasets and Tasks for Drug Discovery and Development. *NeurIPS Datasets and Benchmarks*.
3. Esposito, C., Landrum, G. A., Schneider, N., Stiefl, N., & Riniker, S. (2021). GHOST: Adjusting the Decision Threshold to Handle Imbalanced Data in Machine Learning. *J. Chem. Inf. Model.*, 61(6), 2623–2640.
4. Xiong, G. et al. (2021). ADMETlab 2.0: an integrated online platform for accurate and comprehensive predictions of ADMET properties. *Nucleic Acids Research*, 49(W1), W5–W14. (및 Fu, L. et al., 2024, ADMETlab 3.0, *Nucleic Acids Research*).
5. Wager, T. T., Hou, X., Verhoest, P. R., & Villalobos, A. (2010). Moving beyond rules: the development of a central nervous system multiparameter optimization (CNS MPO) approach to enable alignment of druglike properties. *ACS Chem. Neurosci.*, 1(6), 435–449; 및 (2016) *ACS Chem. Neurosci.*, 7(6), 767–775.
6. Martins, I. F. et al. (2012). A Bayesian approach to in silico blood-brain barrier penetration modeling. *J. Chem. Inf. Model.*, 52(6), 1686–1697; Meng, F. et al. (2021). B3DB. *Scientific Data*, 8, 289.
7. Wang, S. et al. (2016). ADMET evaluation in drug discovery. 16. Predicting hERG blockers by combining multiple pharmacophores and machine learning approaches. *Mol. Pharm.*, 13(8), 2855–2866; Karim, A. et al. (2021). CardioTox net. *J. Cheminform.*, 13, 60.
8. Xu, Y. et al. (2015). Deep learning for drug-induced liver injury. *J. Chem. Inf. Model.*, 55(10), 2085–2093; Chen, M. et al. (2016). DILIrank. *Drug Discov. Today*, 21(4), 648–653; Thakkar, S. et al. (2020). DILIst. *Arch. Toxicol.*, 94, 3051–3062.
9. Hansen, K. et al. (2009). Benchmark data set for in silico prediction of Ames mutagenicity. *J. Chem. Inf. Model.*, 49(9), 2077–2081; Xu, C. et al. (2012). *J. Chem. Inf. Model.*, 52(11), 2840–2847.
10. Sorkun, M. C. et al. (2019). AqSolDB. *Scientific Data*, 6, 143; Wang, N. N. et al. (2016). Caco-2. *J. Chem. Inf. Model.*, 56(4), 763–773; Zhu, H. et al. (2009). LD50. *Chem. Res. Toxicol.*, 22(12), 1913–1921; Bickerton, G. R. et al. (2012). QED. *Nature Chemistry*, 4, 90–98; Baell, J. B. & Holloway, G. A. (2010). PAINS. *J. Med. Chem.*, 53(7), 2719–2740.
