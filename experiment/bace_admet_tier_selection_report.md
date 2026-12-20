# 알츠하이머 BACE1 억제제 최종 2-Tier (Tier 1·Tier 2) 선별 보고서

실행일: 2026-12-13  
비고: 기존 원본 파일(`bace_admet_full_predictions.tsv.gz`, `bace_full_predictions.tsv.gz`, `chembl_ro5_unique.tsv` 등)은 수정하지 않았으며, 도킹은 실행하지 않았다 (`docking_executed: false`).

---

## 1. 핵심 조건 근거 최종 감사 및 수정 내역

이전 초안(안 2 + 안 2b)의 4개 항목 근거와 DILI 신뢰구간 해석을 재검토해 다음과 같이 정정·반영했다.

### 1-1. 조건별 근거 감사 결과
| 검토 항목 | 감사 결과 | 근거 및 최종 조치 |
|---|---|---|
| **`ClinTox < 0.5`** | **근거 부족 → 보조 지표로 전환** | TDC `ClinTox`는 극심한 클래스 불균형(양성 ~7–8%, AUPRC 0.607)이며 사후 보정(`output_transform=None`)과 외부 임계값 검증이 수행되지 않았다. 미검증 분류 항목에 `0.5` 하드 컷오프를 적용하는 것은 본 과제의 검증 원칙과 모순되므로 **필수 필터에서 제거하고 보조 평가·경고 주석(`clintox_tier`, `clintox_flag_ge_0_5`)으로 전환**했다. |
| **`HIA_Hou >= 0.5`** | **근거 부족 + 실증 중복 → 보조 지표로 전환** | 외부 임계값 검증이 없는 미보정 분류 항목(~86% 양성 편향)이며, 실제 필수 조건 통과 풀(21,724개) 중 `HIA_Hou < 0.5`인 화합물은 **0건(0.00%)**으로 완전히 중복된다. **보조 지표(`hia_flag_lt_0_5`)로 전환**했다(후보 수 변동 0건). |
| **`CNS_MPO_5 >= 3.5`** | **근거 부족 → 보조 연속형 지표로 전환** | 원 논문(Wager et al., 2010, *ACS Chem. Neurosci.* 1:435–449)은 6-파라미터(`pKa` 포함, 0–6점)에서 `≥4.0/6.0`(66.7%)을 제시했으며, 제목(*"Moving beyond rules"*)대로 하드 컷오프가 아닌 **연속형 우선순위 점수**다. `pKa`가 빠진 5-파라미터 `CNS_MPO_5`의 `3.5`는 원 논문 근거가 없는 반올림값이다(비례 환산 `10/3=3.333`, DrugBank CNS ATC-N 388개 p25=`3.394`, `≥3.333` 충족률 75.8% vs `≥3.5` 72.2%). **Tier 1 하드 컷오프에서 제거하고 `cns_mpo_5` 보조 연속형 점수로 보존**했다. |
| **`Caco2_Wang >= -5.15`** | **단위 오기 정정 + 근거 충분 → Tier 1 유지** | ADMET-AI `admet.csv`는 단위를 `log(10^-6 cm/s)`로 표기했으나, 실제 TDC `Caco2_Wang`(Wang et al., 2016, *JCIM* 56:763–773) 및 DrugBank 예측값 범위(`-5.5 ~ -4.1`)는 **$\log_{10}(P_{\text{app}}\text{ [cm/s]})$**이다($10 \times 10^{-6}\text{ cm/s} = 10^{-5}\text{ cm/s} \Rightarrow -5.0$). ADMETlab 2.0/3.0 공식 고투과 기준 `> -5.15 log10(cm/s)`($P_{\text{app}} > 7.08 \times 10^{-6}\text{ cm/s}$), TDC R² `0.707`, DrugBank CNS 승인 약물 **92.3%** 충족을 근거로 **단위를 `log10(cm/s)`로 정정해 Tier 1 조건으로 유지**했다. |

### 1-2. `DILI` 외부 검증 신뢰구간 해석 정정
이전 요약 문구에서 `"DILI (외부 Lockbox AUC 0.579, 95% CI 0 포함)"`으로 축약 표기되어 ROC-AUC의 신뢰구간이 0을 포함하는 것처럼 오독될 여지가 있었다. 실제 `admet_external_validation_summary.json` 기준 정확한 Lockbox 95% bootstrap 신뢰구간은 다음과 같다:
- **Lockbox `ROC-AUC`**: **`0.579` [95% CI: `0.518, 0.644`]** (무작위 기준선은 `0.5`이며, 0.5를 겨우 상회하는 저조한 판별력)
- **Lockbox `PR-AUC/AP`**: **`0.701` [95% CI: `0.640, 0.775`]** (Lockbox 유병률 기준선 **`0.650`**을 95% CI가 포함)
- **기본 `0.500` 기준**: `Youden J = 0.105` **[95% CI: `-0.011, 0.216`]**, `MCC = 0.100` **[95% CI: `-0.010, 0.209`]** → **두 지표 모두 95% CI가 0을 포함**
- **안전성 기준(`0.118`)**: `Youden J = 0.050` **[95% CI: `-0.038, 0.139`]**, `MCC = 0.062` **[95% CI: `-0.047, 0.168`]** → **두 지표 모두 95% CI가 0을 포함**
- **Calibration Youden J(`0.059`)**: `Youden J = 0.121` [95% CI: `0.055, 0.193`]로 0은 미포함이나 Lockbox 특이도가 **0.171**(90.8%를 양성 판정)에 불과해 실용적 변별이 불가능

→ 결론 동일: **`DILI`는 하드 필터에서 제외하고 경고 지표(`warning_dili_ge_0_5`)로만 보존**한다.

---

## 2. 최종 확정 2-Tier 선별 기준 및 근거

### 2-1. 공통 필수 조건 (적격 풀 = Tier 1 ∪ Tier 2, 임의 Top-N 없음)
> **핵심 원칙**: 머신러닝 분류 하드 컷오프는 외부 독립 검증을 통과한 **`BBB_Martins`와 `AMES` 2개만** 사용한다(원점수 반올림 전 exact 임계값 적용; Platt 보정 확률 기준과 419,865개 전체에서 불일치 0건으로 수학적 동치).

| 구분 | 항목 | 최종 기준 (정밀값) | 근거 |
|---|---|---|---|
| 외부 검증 분류(2) | `BBB_Martins` | **`>= 0.7518613934516907`** *(Platt ≥ 0.6139)* | B3DB 외부 검증(n=5,991) Lockbox ROC-AUC 0.884, Calibration Youden J |
| | `AMES` | **`< 0.48056650161743164`** *(Platt < 0.2644)* | OECD Ames 외부 검증(n=2,335) Lockbox ROC-AUC 0.917, Calibration Sens≥0.85 |
| 결정론적 경고(2) | `PAINS_alert` / `NIH_alert` | **`== 0`** / **`== 0`** | RDKit 결정론적 구조 필터(Baell & Holloway, 2010), 모델 오차 0 |
| 고신뢰 회귀(1) | `Solubility_AqSolDB` | **`>= -5.0`** log(mol/L) | TDC R² 0.817, DrugBank CNS 승인 약물 92.8% 충족 |
| CNS 핵심 물성(4) | `molecular_weight` / `tpsa` / `HBD` / `logP` | **`≤500 Da` / `≤90 Å²` / `≤3` / `≤5.0`** | RDKit 결정론적 계산, Wager CNS MPO (2010/2016) & Kelder (1999) |

### 2-2. Tier 1 vs Tier 2 상호배타적 구분 (`Tier 1 ∩ Tier 2 = ∅`)
- **Tier 1 (고우선 후보군)**: 공통 필수 조건 통과 **AND** 아래 4개 보조 우수 조건을 **모두** 충족:
  1. **`hERG < 0.7394779920578003`** *(Platt < 0.5783)* — ChEMBL 37 `CHEMBL240` 외부 검증(n=7,989) Calibration 안전성(Sens≥0.85) exact 임계값
  2. **`BRENK_alert == 0`** — RDKit 결정론적 Brenk 비약물성/반응성 경고 0건 (Brenk et al., 2008)
  3. **`QED >= 0.50`** — 광의 약물유사성 하한 (Bickerton et al., 2012, *Nat. Chem.*; DrugBank CNS 88.4% 충족)
  4. **`Caco2_Wang >= -5.15`** `log10(cm/s)` — ADMETlab 2.0/3.0 고투과 기준 (Wang et al., 2016; TDC R² 0.707; DrugBank CNS 92.3% 충족)
- **Tier 2 (2차 적격 후보군)**: 공통 필수 조건은 모두 충족했으나 Tier 1 보조 우수 조건 4개 중 1개 이상 미충족인 화합물(각 행의 `tier1_failed_criteria`에 미충족 사유 명시).

---

## 3. 기준 변경 전후 후보 수 비교 및 단계별 퍼널

### 3-1. 개정 전(초안 안 2 / 2b) vs 개정 후(최종 2-Tier) 비교

| 구분 | 전체 적격 풀 (Tier 1 + Tier 2) | Tier 1 (고우선) | Tier 2 (2차 적격) | 비고 |
|---|---:|---:|---:|---|
| **개정 전 (초안 안 2 / 안 2b)** | 13,107개 (8,275 scaffold) | 3,431개 (2,371 scaffold) | 9,676개 (6,307 scaffold) | 미검증 `ClinTox<0.5`·`HIA≥0.5` 필수 포함, `CNS_MPO_5≥3.5` Tier 1 포함 |
| **개정 후 (최종 2-Tier)** | **21,724개** (13,436 scaffold) | **4,367개** (2,912 scaffold) | **17,357개** (10,943 scaffold) | `ClinTox`·`HIA_Hou`·`CNS_MPO_5` 보조 전환 |
| **변화량 (Δ)** | **+8,617개** (+5,161 scaffold) | **+936개** (+541 scaffold) | **+7,681개** (+4,636 scaffold) | |

- **단계별 전환 영향 분해**:
  - `HIA_Hou >= 0.5` 보조 전환: 적격 풀 변동 **0건** (완전 중복 확인)
  - `ClinTox < 0.5` 보조 전환: 적격 풀 **+8,617건** 회복 (`13,107 → 21,724`); 단, Tier 1 증가는 **+54건**(`3,431 → 3,485`)에 불과(Tier 1의 4개 조건만으로 이미 `ClinTox ≥ 0.5` 비율이 1.40%로 자연 억제됨)
  - `CNS_MPO_5 >= 3.5` 보조 전환: Tier 1 **+882건**(`3,485 → 4,367`)

### 3-2. 최종 필수 조건 누적 통과 퍼널 (419,865개 → 21,724개)

| 단계 | 개별 통과 수 (%) | 누적 통과 수 (%) | 직전 유지율 | 고유 cyclic scaffold | GAT / 3-of-3 |
|---|---:|---:|---:|---:|---:|
| 0. 시작 풀 (2-of-3, benchmark 제외) | 419,865 (100.00%) | **419,865** (100.00%) | 100.0% | 176,778 | 325,912 / 224,762 |
| 1. `+ BBB >= 0.7518613934516907` | 104,627 (24.92%) | **104,627** (24.92%) | 24.9% | 54,237 | 81,602 / 43,542 |
| 2. `+ AMES < 0.48056650161743164` | 306,965 (73.11%) | **69,034** (16.44%) | 66.0% | 37,723 | 54,538 / 27,414 |
| 3. `+ PAINS == 0 & NIH == 0` | 369,682 (88.05%) | **65,251** (15.54%) | 94.5% | 35,795 | 51,760 / 26,019 |
| 4. `+ Solubility_AqSolDB >= -5.0` | 266,076 (63.37%) | **43,028** (10.25%) | 65.9% | 24,912 | 35,256 / 17,382 |
| 5. `+ CNS 물성 (MW≤500, TPSA≤90, HBD≤3, logP≤5)` | 84,263 (20.07%) | **21,724** (5.17%) | 50.5% | **13,436** | **16,911 / 7,386** |

---

## 4. Tier 1 vs Tier 2 프로파일 및 보존 컬럼 요약

| 지표 | Tier 1 (고우선 후보) | Tier 2 (2차 적격 후보) |
|---|---:|---:|
| 화합물 수 (전체 419,865 대비) | **4,367개** (1.04%) | **17,357개** (4.13%) |
| 고유 cyclic Murcko scaffold (singleton 비율 / 상위 10종) | **2,912종** (78.0% / 3.55%) | **10,943종** (77.4% / 2.33%) |
| BACE1 `GAT` 양성 / `3-of-3` 전체 합의 | **3,212개** / **1,146개** | **13,699개** / **6,240개** |
| `BBB_Martins` 중앙값 (Platt 보정) | 0.873 (0.766) | 0.880 (0.776) |
| `AMES` 중앙값 (Platt 보정) | 0.192 (0.082) | 0.252 (0.113) |
| `hERG` 중앙값 (Platt 보정) | **0.550 (0.472)** | 0.920 (0.736) |
| `ClinTox` 중앙값 (`≥0.5` / `≥0.7` 비율) | **0.124** (1.40% / 0.02%) | 0.495 (49.3% / 14.9%) |
| `MW` (Da) / `TPSA` (Å²) / `logP` 중앙값 | **398.5** / 75.6 / **3.05** | 443.6 / 71.5 / 3.74 |
| `Solubility` / `Caco2` (`log10(cm/s)`) / `QED` / `cns_mpo_5` 중앙값 | -4.09 / **-4.79** / **0.696** / **4.11** | -4.15 / -4.99 / 0.597 / 3.47 |
| 경고 플래그: `DILI≥0.5` / `CYP억제≥3` / `Tox21≥2` / `RegExtrap` | 95.6% / 31.1% / 1.9% / 33.8% | 74.3% / 35.4% / 3.9% / 17.4% |

- **Tier 2의 Tier 1 미충족 사유 (복수 집계)**: `hERG >= 0.739478` **15,806건 (91.1%)**, `Caco2 < -5.15` 4,802건, `QED < 0.50` 4,247건, `BRENK > 0` 3,460건.

### 저장 파일 및 보존 컬럼 (총 135개 컬럼, 결측 0건, 상호배타 검증 완료)
1. **기존 BACE1 예측값 (15열)**: `source_row`, `chembl_id`, `canonical_smiles`, `benchmark_exact_parent_duplicate`, `gcn_*`, `gat_*`, `attentivefp_*`, `positive_model_votes`, `consensus_2_of_3_active`
2. **ADMET-AI 전체 출력 (104열)**: 기본 52열 + DrugBank 승인약물 백분위 52열
3. **Scaffold (1열)**: `murcko_scaffold` (`chembl_ro5_unique.tsv` 매칭)
4. **Tier·보정 확률·보조·경고 주석 (15열)**: `candidate_tier`, `tier1_failed_criteria`, `BBB_Martins_platt_prob`, `AMES_platt_prob`, `hERG_platt_prob`, `cns_mpo_5`, `clintox_tier`, `clintox_flag_ge_0_5`, `hia_flag_lt_0_5`, `herg_risk_tier`, `cyp_inh_ge05_count`, `warning_dili_ge_0_5`, `warning_tox21_ge05_count`, `warning_unreliable_reg_extrapolation`, `warning_summary`

---

## 5. 산출물
- `experiment/bace_admet_tier1_candidates.tsv.gz` — **4,367행 × 135열** (2.52 MB, 결측 0건)
- `experiment/bace_admet_tier2_candidates.tsv.gz` — **17,357행 × 135열** (10.14 MB, 결측 0건)
- `experiment/bace_admet_tier_selection_summary.json` — 개정 전후 비교, 퍼널, 해시, 프로파일 요약 JSON
- `experiment/select_tier_candidates.py` — 재현 가능한 2-Tier 분리 저장 및 무결성 검증 스크립트
