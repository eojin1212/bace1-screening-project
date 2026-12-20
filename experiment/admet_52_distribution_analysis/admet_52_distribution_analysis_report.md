# ADMET-AI 기본 52개 항목 전체 7-코호트 분포도 분석 보고서

- **분석 일시**: 2026-12-14
- **분석 대상**: 알츠하이머병(AD) 인간 BACE1 억제제 발굴 파이프라인 — ADMET-AI 기본 출력 52개 항목(물리화학적 특성 8 + 구조경고/용해도 6 + 흡수/BBB 6 + 분포/배설 5 + 대사 CYP 8 + 핵심 독성 7 + Tox21 경로 12)
- **비교 코호트 (7개, 원본 및 확정 후보군 무수정·읽기 전용)**:
  1. **DrugBank 전체 승인 약물** (`2,845`개) — `admet_ai` 내장 승인 약물 레퍼런스 (`drugbank_approved.csv`)
  2. **CNS 승인 약물** (`388`개) — DrugBank 승인 약물 중 ATC 1단계 `NERVOUS SYSTEM` (`N`) 계열 전체
  3. **BACE1 2-of-3 활성 예측 풀** (`419,865`개) — Lipinski 3-of-4 및 GNN 2-of-3 합의 통과, 벤치마크 중복 제거
  4. **ADMET 통과군** (`21,724`개) — 필수 조건 통과 (`Tier 1 4,367 + Tier 2 17,357`)
  5. **Tier 1 우선 도킹군** (`4,367`개) — 필수 조건 + Tier 1 안전성/약물성 조건 통과
  6. **최종 예측 후보군 (안 C)** (`185`개) — 5HU1·4DJV 교차 도킹 및 다목적 파레토·안 B·표적 구출 통합 확정군
  7. **핵심 후보군 (Tier C1)** (`43`개) — 안 C 내 다중 근거 합의 핵심군 (40개 scaffold, 93.0% 다양성)
- **실행 스크립트**: [analyze_admet_52_distributions.py](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/analyze_admet_52_distributions.py) (`57.26s`, 경고 0건, 결측 0건)

---

## 1. 핵심 요약 (Executive Summary)

1. **7-코호트 데이터 완전성 및 무결성 검증 완료**:
   - 전체 52개 기본 항목 × 7개 코호트 = **364개 분포 셀**에서 결측값(`NaN`) **0건**을 확인하였다.
   - 기존 원본 데이터(`419,865`, `21,724`, `4,367`, `185`, `43`개 파일 및 DrugBank CSV)는 단 한 바이트도 수정하지 않았다.

2. **필터링 파이프라인의 CNS 승인 약물 분포 수렴 입증**:
   - 52개 항목 전체에 대한 **CNS 승인 약물(`388`개) 대비 평균 Kolmogorov-Smirnov(KS) 거리**가 `BACE1 풀(419,865)` **`0.3964`** → `ADMET 통과(21,724)` **`0.3000`** → `Tier 1(4,367)` **`0.3030`** → `최종 후보(185)` **`0.2988`**로 유의하게 감소하였다(`핵심 후보 43`개는 표본 크기 축소 및 BACE1 분자량 특성으로 `0.3429`).
   - **52개 항목 중 33개(63.5%)**가 `최종 후보 185`에서 초기 `BACE1 풀` 대비 CNS 승인 약물 분포에 더 근접하였다(`핵심 후보 43`에서는 **31/52개**).
   - `최종 후보 185`의 **CNS 승인 약물 P10–P90 구간 내 포함률 중앙값은 `84.6%`**, `핵심 후보 43`은 **`88.4%`**로, 실제 승인된 CNS 약물의 중앙 80% 분포 대역과 정합적으로 일치한다.

3. **직접 필터링하지 않은 항목(Tox21·P-gp·CYP·ClinTox)의 동반 정화(Collateral Safety Cleanup) 확인**:
   - 강제 컷오프를 걸지 않은 **Tox21 12개 경로 전부**가 물리화학/BBB/hERG/BRENK/QED 선별만으로 극적으로 감소하였다(`SR-ARE` `0.443 → 0.160`, `SR-MMP` `0.277 → 0.035 [CNS 0.034]`, `SR-p53` `0.176 → 0.031`, `SR-HSE` `0.050 → 0.012 [CNS 0.012]`, `NR-Aromatase` `0.195 → 0.039`).
   - `Pgp_Broccatelli` 유출 억제/기질 경향도 `0.722 → 0.195` (`CNS 0.136`, CNS P10–P90 포함률 `97.8%`)로 크게 개선되었으며, 보조 지표로 강등했던 `ClinTox`(`0.347 → 0.145`, CNS P10–P90 포함률 `95.7%`)와 `HIA_Hou`(최종 185개 최솟값 `0.9862`) 역시 자연스럽게 안전 구간으로 수렴하였다.

4. **자연스러운 분포 경계(이봉성/KDE 골짜기)와 분포 기반 임계값의 명확한 한계 규명**:
   - `DrugBank 2,845`에서는 11개 항목(`molecular_weight`, `HIA_Hou`, `Bioavailability_Ma`, `PAMPA_NCATS`, `Pgp_Broccatelli`, `CYP1A2/2D6/3A4`, `CYP3A4_Sub`, `hERG`, `DILI`)에서 KDE 골짜기가 검출되나, 실제 스크리닝 대상인 `BACE1 419,865`에서 진정한 내부 골짜기가 유지되는 항목은 **`PAMPA_NCATS`(골짜기 `0.157`) 단 1개**뿐이다.
   - `BACE1 419,865`에서 Sarle 이봉성 계수(`BC > 0.555`)를 초과하는 **18개 항목**은 두 개의 분리된 집단이 아니라 `0` 또는 `1` 경계면에 몰린 **J/L형 경계 포화 분포**이므로, 단순 분포 분위수·골짜기 기반 컷오프를 일괄 적용할 수 없다.
   - 특히 `VDss_Lombardo`(CNS P10 `-2.83 L/kg`), `Half_Life_Obach`(CNS P10 `-5.35 hr`), `Clearance_Microsome_AZ`(CNS P10 `-13.66 mL/min/g`)는 **실제 승인 CNS 약물의 10% 이상에 대해 물리적으로 불가능한 음수 PK 값**을 예측하여, 저-$R^2$ 회귀 모델을 필수 필터에서 제외한 설계의 정당성을 실증적으로 입증하였다.

---

## 2. 7개 코호트 구성 및 52개 ADMET-AI 항목 분류 체계

### 2.1 비교 코호트 정의 및 출처 (읽기 전용)

| 코드 | 코호트명 | 화합물 수 ($N$) | 결측치 | 데이터 출처 |
|---|---|---:|---:|---|
| `DrugBank_2845` | DrugBank Approved | 2,845 | 0 | `admet-gpu-env/.../drugbank_approved.csv` |
| `CNS_388` | CNS Approved (ATC `N`) | 388 | 0 | `DrugBank_2845` 중 `atc_name_1` = `NERVOUS SYSTEM` |
| `BACE1_419865` | BACE1 Pool (2-of-3) | 419,865 | 0 | [bace_admet_full_predictions.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/bace_admet_full_predictions.tsv.gz) |
| `ADMET_21724` | ADMET Pass (Tier 1 + 2) | 21,724 | 0 | [bace_admet_tier1_candidates.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/bace_admet_tier1_candidates.tsv.gz) + [bace_admet_tier2_candidates.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/bace_admet_tier2_candidates.tsv.gz) |
| `Tier1_4367` | Tier 1 Docking Pool | 4,367 | 0 | [bace_admet_tier1_candidates.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/bace_admet_tier1_candidates.tsv.gz) |
| `Final_185` | Final Option C | 185 | 0 | [final_candidates_optionC_185.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/final_candidates_optionC_185.tsv.gz) |
| `Core_43` | Core Tier C1 | 43 | 0 | [final_tierC1_core_43.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/final_tierC1_core_43.tsv.gz) |

### 2.2 52개 기본 항목의 7개 약리 도메인 및 기존 임계값 체계

기존 파이프라인에서 확정한 반올림 전 정확한 임계값([bace_admet_tier_selection_summary.json](file:///C:/Users/DS/deep-learning/experiment/bace_admet_tier_selection_summary.json))을 모든 히스토그램·KDE·박스플롯에 역할별로 색상/선종을 구분하여 표시하였다.

| 도메인 그룹 | 항목 수 | 포함 항목 및 기존 설정 임계값 / 역할 |
|---|---:|---|
| **G1. 물리화학적 특성** | 8 | `molecular_weight` (**필수 ≤500 Da**), `logP` (**필수 ≤5.0**), `tpsa` (**필수 ≤90 Å²**), `hydrogen_bond_donors` (**필수 ≤3**), `QED` (**Tier 1 ≥0.50**), `Lipinski` (사전필터 ≥3), `hydrogen_bond_acceptors` (참고 ≤10), `stereo_centers` (기술) |
| **G2. 구조 경고 및 용해도** | 6 | `PAINS_alert` (**필수 =0**), `NIH_alert` (**필수 =0**), `BRENK_alert` (**Tier 1 =0**), `Solubility_AqSolDB` (**필수 ≥-5.0**), `Lipophilicity_AstraZeneca` (보조), `HydrationFreeEnergy_FreeSolv` (보조) |
| **G3. 흡수 및 BBB 투과** | 6 | `BBB_Martins` (**필수 외부보정 ≥0.751861**; 기본선 0.50 병기), `Caco2_Wang` (**Tier 1 ≥-5.15**), `HIA_Hou` (보조 강등 0.50), `Bioavailability_Ma` (보조 0.50), `PAMPA_NCATS` (보조 0.50), `Pgp_Broccatelli` (보조 0.50) |
| **G4. 분포 및 배설 (PK)** | 5 | `PPBR_AZ` (보조 참고 90%), `VDss_Lombardo`, `Half_Life_Obach`, `Clearance_Hepatocyte_AZ`, `Clearance_Microsome_AZ` (모두 저-$R^2$ 경고 지표, 하드 컷오프 미적용) |
| **G5. 대사 (CYP450)** | 8 | `CYP1A2/2C19/2C9/2D6/3A4_Veith` (경고 0.50), `CYP2C9/2D6/3A4_Substrate_CarbonMangels` (보조 0.50) |
| **G6. 핵심 독성** | 7 | `AMES` (**필수 외부보정 <0.480567**), `hERG` (**Tier 1 외부보정 <0.739478**; 저위험 참고 <0.50), `DILI` (경고 전용 0.50), `ClinTox` (보조 강등 0.50), `Carcinogens_Lagunin` (보조 0.50), `Skin_Reaction` (보조 0.50), `LD50_Zhu` (보조) |
| **G7. Tox21 독성 경로** | 12 | `NR-AR`, `NR-AR-LBD`, `NR-AhR`, `NR-Aromatase`, `NR-ER`, `NR-ER-LBD`, `NR-PPAR-gamma`, `SR-ARE`, `SR-ATAD5`, `SR-HSE`, `SR-MMP`, `SR-p53` (모두 경고 0.50, 하드 컷오프 미적용) |

---

## 3. 필터링 단계별 분포 변화량 및 CNS 승인 약물 정합성 분석

전체 52개 항목의 7-코호트 기술통계(평균, 표준편차, 최소·5·10·25·50·75·90·95·최대 백분위수, IQR, 왜도, 초과첨도, 이상치 비율)는 [admet_52_descriptive_stats_7cohorts.tsv](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/admet_52_descriptive_stats_7cohorts.tsv) (`364행`)에, 단계별 변화량·KS 거리·이봉성·이상치 요약은 [admet_52_filtering_shifts_and_boundaries.tsv](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/admet_52_filtering_shifts_and_boundaries.tsv) (`52행`)에 전수 수록하였다.

### 3.1 핵심 15개 항목의 7-코호트 중앙값 추적 및 CNS P10–P90 포함률

| 항목 | 역할 / 임계값 | DB (2,845) | CNS (388) | BACE1 (420k) | ADMET (21.7k) | Tier 1 (4,367) | Final (185) | Core (43) | $\Delta/\text{IQR}$ (BACE1→Core43) | KS (BACE1→Final vs CNS) | Final 185 CNS P10–P90 포함률 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `BBB_Martins` | 필수 ≥0.752 | 0.718 | 0.957 | 0.560 | 0.879 | 0.873 | 0.866 | 0.851 | **+0.763** | 0.656 → 0.572 | **100.0%** |
| `QED` | Tier 1 ≥0.50 | 0.528 | 0.722 | 0.438 | 0.620 | 0.696 | 0.703 | 0.714 | **+1.295** | 0.594 → **0.156** | **94.1%** |
| `molecular_weight` | 필수 ≤500 Da | 334.0 | 292.4 | 479.6 | 435.6 | 398.5 | 407.8 | 415.4 | **-0.696** | 0.784 → 0.692 | 57.8% |
| `logP` | 필수 ≤5.0 | 2.367 | 2.695 | 3.733 | 3.599 | 3.046 | 2.804 | 2.804 | **-0.564** | 0.287 → **0.194** | **90.3%** |
| `tpsa` | 필수 ≤90 Å² | 74.60 | 46.21 | 103.07 | 72.53 | 75.63 | 81.45 | 84.04 | **-0.469** | 0.672 → 0.720 | 74.1% |
| `HBD` | 필수 ≤3 | 2 | 1 | 2 | 1 | 0 | 1 | 1 | **-0.500** | 0.330 → **0.209** | **100.0%** |
| `Solubility_AqSolDB` | 필수 ≥-5.0 | -3.119 | -2.933 | -4.685 | -4.136 | -4.086 | -4.002 | -4.167 | **+0.406** | 0.522 → **0.335** | **90.8%** |
| `Caco2_Wang` | Tier 1 ≥-5.15 | -4.934 | -4.580 | -5.125 | -4.947 | -4.794 | -4.850 | -4.824 | **+0.667** | 0.610 → **0.395** | **84.9%** |
| `AMES` | 필수 <0.481 | 0.220 | 0.213 | 0.306 | 0.240 | 0.192 | 0.191 | 0.237 | -0.201 | 0.167 → 0.175 | **87.6%** |
| `hERG` | Tier 1 <0.739 | 0.295 | 0.573 | 0.812 | 0.887 | 0.550 | 0.538 | 0.594 | **-0.747** | 0.315 → 0.420 | **100.0%** |
| `DILI` | 경고 전용 0.50 | 0.403 | 0.306 | 0.936 | 0.768 | 0.919 | 0.908 | 0.908 | -0.182 | 0.639 → 0.677 | 45.9% |
| `ClinTox` | 보조 강등 0.50 | 0.098 | 0.179 | 0.347 | 0.418 | 0.124 | 0.145 | 0.161 | **-0.479** | 0.246 → **0.182** | **95.7%** |
| `Pgp_Broccatelli` | 보조 0.50 | 0.077 | 0.136 | 0.722 | 0.646 | 0.315 | 0.195 | 0.246 | **-1.051** | 0.439 → **0.224** | **97.8%** |
| `CYP3A4_Veith` | 경고 0.50 | 0.051 | 0.069 | 0.697 | 0.616 | 0.466 | 0.271 | 0.368 | **-0.712** | 0.623 → **0.346** | 69.7% |
| `SR-MMP` (Tox21) | 경고 0.50 | 0.035 | 0.034 | 0.277 | 0.089 | 0.063 | 0.035 | 0.066 | **-0.530** | 0.546 → **0.100** | **85.9%** |

### 3.2 단계별 전이 메커니즘 해석 ([fig_S1](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_S1_core_admet_spotlight.png), [fig_S2](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_S2_filtering_shift_and_cns_alignment.png))

1. **1단계 (`BACE1 419,865 → ADMET 21,724`) — 거대·극성 분자 제거 및 양면성(Trade-off) 노출**:
   - 필수 물리화학(`MW≤500`, `TPSA≤90`, `HBD≤3`, `Solubility≥-5.0`) 및 외부 보정 `BBB≥0.752`, `AMES<0.481` 적용으로 `BBB_Martins` 중앙값이 `0.560 → 0.879` (`+0.835 IQR`), `QED`가 `0.438 → 0.620` (`+0.851 IQR`), `TPSA`가 `103.1 → 72.5 Å²` (`-0.753 IQR`)로 급격히 이동하였다.
   - 동시에 **CNS 약물 설계의 고전적 딜레마**가 정량적으로 포착되었다: BBB 투과성을 높이기 위해 `TPSA`를 낮추고 친유성·염기성 분자를 선별하자, `hERG` 중앙값이 오히려 **`0.812 → 0.887`**(`+0.256 IQR`), `CYP2D6_Veith`가 `0.126 → 0.271`(`+0.550 IQR`), `ClinTox`가 `0.347 → 0.418`로 일시 상승하였다.

2. **2단계 (`ADMET 21,724 → Tier 1 4,367`) — Tier 1 안전성·약물성 교정 효과**:
   - Tier 1 조건(`hERG < 0.739`, `BRENK = 0`, `QED ≥ 0.50`, `Caco2 ≥ -5.15`)이 1단계의 부작용을 정밀하게 상쇄하였다: `hERG` 중앙값이 **`0.887 → 0.550`**(`-1.152 IQR`)으로 급락하며 CNS 승인 약물(`0.573`) 수준으로 복원되었고, 직접 필터링하지 않은 **`ClinTox` (`0.418 → 0.124`, `-0.761 IQR`)**, **`Pgp_Broccatelli` (`0.646 → 0.315`, `-0.729 IQR`)**, **`CYP2D6_Veith` (`0.271 → 0.032`, `-0.907 IQR`)**가 동시에 대폭 정화되었다.
   - 이 결과는 2-Tier 구조(필수 통과 후 hERG·QED·Caco2·BRENK로 Tier 1 분리)가 단일 단계 필터 대비 심장독성·임상독성·유출 수송체 위험을 연쇄적으로 낮추었음을 보여준다.

3. **3·4단계 (`Tier 1 4,367 → Final 185 → Core 43`) — 도킹 결합력 최적화가 유발한 BACE1 특이적 물리화학 이동**:
   - GNINA 5HU1·4DJV 교차 도킹 및 촉매 Asp 상호작용 선별을 거치면서 `MW`가 `398.5 → 407.8 → 415.4 Da`, `TPSA`가 `75.6 → 81.5 → 84.0 Å²`, `HBD`가 `0 → 1`로 소폭 반등하였다.
   - 이는 **BACE1 활성 부위가 넓은 아스파르틸 프로테아제(aspartyl protease)**로서 촉매 `Asp32/Asp228`과의 수소결합 및 S1/S3 소수성 포켓 점유를 위해 일정 수준의 분자량과 극성 표면적이 필수적이기 때문이다. 실제로 `Core 43`의 중앙값(`MW 415.4 Da`, `TPSA 84.0 Å²`, `logP 2.80`)은 고전적 소분자 GPCR/이온채널 중심의 `CNS 388`(`MW 292.4 Da`, `TPSA 46.2 Å²`)보다 **임상 3상 진입 BACE1 억제제(Verubecestat `409 Da / TPSA 88`, Lanabecestat `413 Da`, Elenbecestat `437 Da`)의 물리화학 영역과 정확히 일치**한다.
   - 흥미롭게도 도킹 선별 과정에서도 `Pgp_Broccatelli` (`0.315 → 0.195`), `CYP3A4_Veith` (`0.466 → 0.271`), `CYP2C19_Veith` (`0.442 → 0.221`), `CYP2C9_Veith` (`0.346 → 0.167`), `Clearance_Hepatocyte_AZ` (`42.7 → 25.2`)가 추가로 개선되어 **결합 친화도 최적화가 대사·유출 프로파일 악화로 이어지지 않음**을 확인하였다.

4. **CNS 승인 약물 대비 KS 거리가 큰 상위 항목의 이중적 해석**:
   - `Final 185`에서 `CNS 388`과의 KS 거리가 가장 큰 항목은 `Skin_Reaction` (`KS=0.773`)이나, 이는 `Final 185`(`0.224`)가 기존 CNS 승인 약물(`0.602`)보다 **피부 과민성 위험이 훨씬 낮은 방향의 유리한 괴리(favorable divergence)**이다. `CYP2D6_Veith`(`Final 0.028` vs `CNS 0.204`, `KS=0.497`) 역시 고전적 삼환계/아민계 CNS 약물보다 약물상호작용(DDI) 위험이 낮은 유리한 괴리다.
   - 반면 `tpsa`(`KS=0.720`), `molecular_weight`(`KS=0.692`), `hydrogen_bond_acceptors`(`KS=0.577`)는 **표적 클래스 차이(BACE1 프로테아제 vs 일반 CNS 약물)**에서 기인하며, `DILI`(`KS=0.677`)는 아래 4장에서 분석하는 **모델 도메인 이동 포화(domain-shift saturation)** 현상이다.

---

## 4. 자연스러운 분포 경계(이봉성/KDE 골짜기) 및 이상치 분석

### 4.1 자연스러운 분포 경계 (Sarle 이봉성 계수 vs 실제 KDE 골짜기) ([fig_S3](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_S3_bimodality_valleys_and_outliers.png))

모든 연속·확률형 항목에 대해 Sarle 이봉성 계수($BC = (\gamma_1^2 + 1) / (\gamma_2 + 3)$, 기준선 `0.555`)와 256-그리드 Gaussian KDE 내부 극소값(양측 봉우리 대비 골짜기 깊이 `≥15%`)을 산출하여 비교하였다.

| 항목 | 역할 | DrugBank (2,845) KDE 골짜기 | BACE1 (419,865) Sarle BC | BACE1 KDE 골짜기 | 기존 설정 임계값 | 해석 |
|---|---|---:|---:|---:|---|---|
| `molecular_weight` | 필수 | **718.16 Da** | 0.328 | 없음 (단봉) | `≤ 500 Da` | DB의 저분자 vs 거대고리/펩타이드 경계; BACE1은 사전 Lipinski 필터로 단봉 |
| `PAMPA_NCATS` | 보조 | **0.353** | 0.688 | **0.157** (깊이 15.2%) | 참고 0.50 | **BACE1 52개 중 유일한 진정한 내부 KDE 골짜기** (극저투과 군집 분리) |
| `HIA_Hou` | 보조 강등 | **0.486** | **0.880** | 없음 (경계포화) | 보조 0.50 | BACE1의 95% 이상이 `0.95–1.00`에 밀집한 J형 포화; BC 높으나 이봉 아님 |
| `DILI` | 경고 전용 | **0.550** | **0.748** | 없음 (경계포화) | 경고 0.50 | DB는 `0.55` 골짜기가 있으나 BACE1은 `0.91–0.98`에 포화되어 경계 소실 |
| `CYP2D6_Veith` | 경고 CYP | **0.594** | 0.715 | 없음 (경계포화) | 경고 0.50 | BACE1은 `0` 근방 L형 포화 (`0.0–0.2` 밀집) |
| `CYP1A2_Veith` | 경고 CYP | **0.534** | 0.700 | 없음 (경계포화) | 경고 0.50 | BACE1은 `0` 근방 L형 포화 |
| `Pgp_Broccatelli` | 보조 | **0.554** | 0.651 | 없음 (경계포화) | 참고 0.50 | DB는 `0.554`로 선명히 이봉; BACE1은 고확률 우편향 |
| `hERG` | Tier 1 | **0.590** | 0.625 | 없음 (경계포화) | **Tier 1 < 0.739** | DB 골짜기(`0.590`)는 외부 보정 안전 참고선(`0.50`)·Tier1(`0.739`)과 조화 |
| `CYP3A4_Veith` | 경고 CYP | **0.643** | 0.611 | 없음 (경계포화) | 경고 0.50 | DB는 `0.643` 골짜기 존재; BACE1은 친유성 프로테아제 구조 특성상 우편향 |
| `Bioavailability_Ma` | 보조 | **0.217** | 0.524 | 없음 (단봉) | 참고 0.50 | DB에서만 저생체이용률 꼬리 분리 |
| `CYP3A4_Substrate` | 보조 | **0.357** | 0.530 | 없음 (단봉) | 참고 0.50 | BACE1 대부분이 CYP3A4 기질 영역(`0.70`)에 집중 |

- **핵심 발견**: `BACE1 419,865`에서 Sarle $BC > 0.555$인 항목이 **18개**에 달하지만, 실제 KDE 밀도 곡선([fig_hist_kde_G3](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_hist_kde_G3_absorption_bbb.png), [fig_hist_kde_G5](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_hist_kde_G5_metabolism_cyp.png), [fig_hist_kde_G6](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_hist_kde_G6_core_toxicity.png), [fig_hist_kde_G7](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_hist_kde_G7_tox21.png))을 검증한 결과 **`PAMPA_NCATS` (`0.157`) 1개만 진정한 내부 골짜기**를 가졌고, 나머지 17개는 확률 경계(`0` 또는 `1`)에 눌린 극단적 왜도(J/L형) 때문이었다. 따라서 **Sarle $BC$ 단일 지표나 히스토그램 시각적 인상만으로 자연 경계를 단정해서는 안 된다.**

### 4.2 이상치 진단 (Tukey `1.5×IQR` 및 극단 이상치 `3.0×IQR`)

1. **최종 후보군의 극단 이상치 부재 확인**:
   - **극단 이상치(`3.0×IQR`) 비율이 `0.0%`인 항목**이 `Final 185`에서 **41/52개(78.8%)**, `Core 43`에서 **47/52개(90.4%)**에 달한다.
   - 특히 모든 **물리화학적 특성(8개), 용해도/구조경고(6개), BBB/Caco2(2개), 분포/배설 PK(5개), 핵심 독성(AMES·hERG·ClinTox·Carcinogens·Skin·LD50)**에서 `Final 185`와 `Core 43` 모두 `3.0×IQR` 극단 이상치가 **단 1건도(`0.0%`) 존재하지 않는다.**

2. **`Final 185` / `Core 43`에서 `1.5×IQR` 이상치 비율이 높은 항목의 실체 (경계 압축 현상)**:
   - `HIA_Hou` (`Final 185` 16.22%, `Core 43` 18.60%): IQR이 `[0.9995, 1.0000]`(`IQR=0.0005`)으로 극도로 좁아져 **`0.9946` 이상인 완벽한 고흡수 화합물**까지 통계적 이상치로 분류되는 경계 압축 아티팩트이다(`Final 185` 최솟값 `0.9862`, `Core 43` 최솟값 `0.9946`).
   - `SR-ATAD5` (`15.68%`), `NR-PPAR-gamma` (`9.19%`), `SR-MMP` (`9.19%`), `NR-ER-LBD` (`7.03%`): Tox21 확률값이 `0.006–0.035` 근방에 매우 좁게 밀집하면서 중간값(`0.10–0.35`, 여전히 `<0.50` 안전권) 일부가 Tukey 상한을 초과한 것이다.
   - `DILI` (`Final 185` 7.03%, `Core 43` 4.65%): 분포가 `0.83–0.96`에 포화되어 오히려 **간독성 예측이 낮은 유리한 후보(`0.2585` 등 하측 꼬리)**가 이상치로 잡히는 역설적 현상이다.

3. **ADMET-AI 회귀 PK 모델의 비물리적 음수 예측 이상치 발견 (핵심 실증 근거)**:
   - 물리적으로 `0`보다 작을 수 없는 4개 약동학(PK) 회귀 항목에서 ADMET-AI가 승인 약물 및 후보군에 대해 **광범위한 음수 예측값**을 생성함을 확인하였다([fig_hist_kde_G4](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_hist_kde_G4_dist_excretion.png), [fig_boxplot_G4](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_boxplot_G4_dist_excretion.png)):

| PK 회귀 항목 (단위) | DrugBank (2,845) 최솟값 / P10 | CNS (388) 최솟값 / P10 | BACE1 (420k) 최솟값 / P10 | Final (185) 최솟값 / P10 | Core (43) 최솟값 / P10 |
|---|---:|---:|---:|---:|---:|
| `VDss_Lombardo` (`L/kg`) | `-25.45` / **`-2.97`** | `-5.90` / **`-2.83`** | `-18.39` / **`-2.19`** | `-4.27` / **`-1.79`** | `-3.40` / **`-1.14`** |
| `Half_Life_Obach` (`hr`) | `-83.10` / **`-7.87`** | `-29.19` / **`-5.35`** | `-52.55` / `+4.23` | `-22.41` / **`-6.21`** | `-22.41` / **`-4.71`** |
| `Clearance_Hepatocyte_AZ` (`µL/min/10⁶`) | `-315.85` / **`-7.96`** | `-31.12` / `+9.78` | `-298.35` / **`-0.10`** | `-16.89` / `+0.61` | `-5.70` / `+9.14` |
| `Clearance_Microsome_AZ` (`mL/min/g`) | `-60.65` / **`-17.49`** | `-38.08` / **`-13.66`** | `-224.54` / `+13.52` | `-7.84` / `+15.51` | `+9.18` / `+16.94` |

   - 즉, **실제 FDA 승인 CNS 약물(`388`개)의 10% 이상**에서 `VDss`, `Half_Life`, `Clearance_Microsome`이 음수로 예측된다. 이는 TDC 원시 선형 스케일 회귀 모델의 구조적 외삽 한계(낮은 $R^2$·비음수 제약 부재)를 명백히 보여주며, 본 연구에서 4개 PK 회귀 항목을 하드 필터에서 배제하고 참고·경고 지표로만 보존한 결정의 타당성을 뒷받침한다.

---

## 5. 분포 기반 임계값의 타당성과 한계 평가

### 5.1 분포 기반 임계값이 **타당하거나 보조적으로 유용한 경우**
1. **초기 품질 검증(Sanity Check) 및 약물성 대역 비교**: `CNS Approved P10–P90` 대역은 최종 후보군의 거시적 CNS 정합성을 평가하는 직관적 벤치마크로 매우 유용하다(본 연구 최종 185개 중앙 포함률 `84.6%`, 핵심 43개 `88.4%`).
2. **명확한 이봉 경계가 존재하고 모델 신뢰도가 높은 보조 스크리닝**: `DrugBank`에서 `Pgp_Broccatelli`(`0.554`), `CYP1A2/2D6/3A4`(`0.534–0.643`), `hERG`(`0.590`)처럼 실제 승인 약물 공간에서 이중 군집이 뚜렷한 항목은 기본 확률선 `0.50` 부근의 해석을 보조하는 근거가 된다.
3. **고도 외삽 화합물(Out-of-Domain) 탐지**: `BACE1 419,865`의 `MW > 1,000 Da`, `logP < -5` 또는 `> 8`, `Caco2 < -7` 같은 극단적 꼬리 영역을 사전에 식별하는 데 효과적이다.

### 5.2 분포 기반 임계값의 **4가지 실증적 한계** (단독 컷오프 사용 금지 근거)
1. **도메인 이동 포화(Domain-Shift Saturation) 오류 — `DILI` 사례**:
   - `DrugBank`은 `0.550`에 뚜렷한 골짜기가 있고 `CNS 388` 중앙값도 `0.306`이지만, `BACE1` 화학 공간에서는 저성능(`Lockbox AUC 0.579`) 모델이 `0.91–0.98`에 일괄 포화된다. 만약 `DrugBank` 골짜기(`0.55`)나 `CNS P75`(`0.655`)를 하드 컷오프로 적용했다면 `Final 185`의 90% 이상이 근거 없이 소실되었을 것이다.
2. **표적 클래스 편향(Target-Class Shift) 오류 — `MW`·`TPSA` 사례**:
   - `CNS 388`의 대부분은 소형 아민계 GPCR/이온채널 약물(`MW P75 = 351.7 Da`, `TPSA P75 = 66.4 Å²`)이다. `CNS P75` 같은 분포 기반 기준을 기계적으로 적용하면 **임상 3상에 진입한 모든 실제 BACE1 억제제(409–437 Da, TPSA 75–90 Å²)**까지 전부 탈락하는 치명적 위음성이 발생한다.
3. **확률 보정 부재 및 비물리적 외삽 — `PK 회귀 4종`·`HIA_Hou` 사례**:
   - `HIA_Hou`는 승인 약물과 후보군 모두 `0.999`에 몰려 백분위수 차이가 생물학적 의미를 잃고, `VDss`/`Half_Life`/`Clearance`는 음수 예측까지 발생해 분포 분위수 자체가 신뢰할 수 없다.
4. **외부 실험 보정 임계값의 명확한 우월성 — `BBB_Martins`·`AMES`·`hERG` 사례**:
   - 외부 비학습 데이터로 산정한 `BBB_Martins ≥ 0.752` (`B3DB AUC 0.884`), `AMES < 0.481` (`OECD AUC 0.917`), `hERG < 0.739` (`Tier 1`)은 **생물학적 실험 라벨에 직접 정박(anchoring)**되어 있으면서도, 사후 분포 검증 결과 `Final 185`에서 각각 **CNS P10–P90 포함률 `100.0%`, `87.6%`, `100.0%`**를 달성하였다. 이는 **외부 실험 보정 임계값(1차 기준) + 약물성 물리화학 기준(2차 기준) + 분포 비교 검증(3차 사후 감사)**의 3층 프레임워크가 가장 과학적으로 견고함을 입증한다.

---

## 6. 논문 및 기말보고서 활용 산출물 목록

모든 표와 고해상도(300 DPI) 그래프는 [experiment/admet_52_distribution_analysis/](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/) 아래에 저장되었다.

### 6.1 정량 통계 테이블 및 요약 JSON
- **전체 52개 항목 × 7코호트 기술통계 (`364행`)**: [admet_52_descriptive_stats_7cohorts.tsv](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/admet_52_descriptive_stats_7cohorts.tsv)
- **필터링 변화량·KS 정합성·이봉성·이상치 종합표 (`52행`)**: [admet_52_filtering_shifts_and_boundaries.tsv](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/admet_52_filtering_shifts_and_boundaries.tsv)
- **기계 판독용 핵심 요약 JSON**: [admet_52_analysis_summary.json](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/admet_52_analysis_summary.json)

### 6.2 본문 삽입 권장 핵심 종합 그래프 (3종, 300 DPI)
1. **핵심 12개 ADMET 항목 스포트라이트 (히스토그램 + KDE + 기존 임계값)**: [fig_S1_core_admet_spotlight.png](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_S1_core_admet_spotlight.png)
2. **52개 전체 항목 필터링 단계별 표준화 변화량 및 CNS 승인 약물 KS 수렴 히트맵**: [fig_S2_filtering_shift_and_cns_alignment.png](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_S2_filtering_shift_and_cns_alignment.png)
3. **자연 분포 경계(Sarle 이봉성·KDE 골짜기) 및 Tukey `1.5×IQR` 이상치 진단**: [fig_S3_bimodality_valleys_and_outliers.png](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_S3_bimodality_valleys_and_outliers.png)

### 6.3 도메인별 52개 전 항목 상세 그래프 (14종, 300 DPI — 부록/Supplementary Figure 활용)

| 도메인 | 항목 수 | 히스토그램 + KDE (임계값/골짜기 표시) | 7-코호트 박스플롯 (5–95% 수염 + 임계값) |
|---|---:|---|---|
| **G1. 물리화학적 특성** | 8 | [fig_hist_kde_G1_physicochemical.png](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_hist_kde_G1_physicochemical.png) | [fig_boxplot_G1_physicochemical.png](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_boxplot_G1_physicochemical.png) |
| **G2. 구조 경고 및 용해도** | 6 | [fig_hist_kde_G2_alerts_solubility.png](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_hist_kde_G2_alerts_solubility.png) | [fig_boxplot_G2_alerts_solubility.png](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_boxplot_G2_alerts_solubility.png) |
| **G3. 흡수 및 BBB 투과** | 6 | [fig_hist_kde_G3_absorption_bbb.png](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_hist_kde_G3_absorption_bbb.png) | [fig_boxplot_G3_absorption_bbb.png](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_boxplot_G3_absorption_bbb.png) |
| **G4. 분포 및 배설 (PK)** | 5 | [fig_hist_kde_G4_dist_excretion.png](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_hist_kde_G4_dist_excretion.png) | [fig_boxplot_G4_dist_excretion.png](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_boxplot_G4_dist_excretion.png) |
| **G5. 대사 (CYP450)** | 8 | [fig_hist_kde_G5_metabolism_cyp.png](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_hist_kde_G5_metabolism_cyp.png) | [fig_boxplot_G5_metabolism_cyp.png](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_boxplot_G5_metabolism_cyp.png) |
| **G6. 핵심 독성** | 7 | [fig_hist_kde_G6_core_toxicity.png](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_hist_kde_G6_core_toxicity.png) | [fig_boxplot_G6_core_toxicity.png](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_boxplot_G6_core_toxicity.png) |
| **G7. Tox21 독성 경로** | 12 | [fig_hist_kde_G7_tox21.png](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_hist_kde_G7_tox21.png) | [fig_boxplot_G7_tox21.png](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_boxplot_G7_tox21.png) |
