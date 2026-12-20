# 연구 정오표 및 과학적 해석 보완 부록 (`errata_and_scientific_addendum.md`)

- **작성일**: 2026-12-15 (KST)
- **목적**: 기존 원본 보고서 및 결과 파일을 1바이트도 수정하지 않은 상태에서, [final_research_audit.md](file:///C:/Users/DS/deep-learning/experiment/final_research_audit.md)에서 확인된 문서 오기·데이터 구분·통계 보정·과학적 한계 사항을 공식 정오표(Errata) 및 해석 지침으로 별도 기록한다.

---

## 1. 공식 정오표 (Document Errata)

| 번호 | 대상 원본 보고서 (미수정 보존) | 원문 표기 | 정정된 정확값 및 원본 코드 근거 |
|---|---|---|---|
| **E1** | `experiment/reinvent4_expansion/final_denovo_optionC/final_denovo_optionC_report.md` (8행) | `seed=42` | **`seed=20261213`**. 실제 실행 스크립트 4종(`run_tier1_docking.py`, `run_4djv_crossdock.py`, `dock_denovo_tier1_5hu1.py`, `dock_denovo_union601_4djv.py`) 및 Gate 2·3·전체 도킹 JSON 매니페스트 전체에서 **100% 일관되게 `seed=20261213`**이 적용되었음을 코드·로그로 검증 완료. |
| **E2** | `experiment/final_candidates_optionC/final_candidates_optionC_report.md` (ChEMBL 185종 및 대표 후보 4번) | `185`종 전체를 미실험 예측 후보로 포괄 기술 (`CHEMBL3965121` = 대표 4번) | **`185`종 = 미실험 신규 후보 `183`종 + ChEMBL 37 기지 인간 BACE1 실험 활성 재발견 `2`종(`CHEMBL3946221` 8.0 nM, `CHEMBL3965121` 176.6–177.0 nM)**. 통합 `647`종 기준 **미실험 신규 후보 `645`종(`183 + 462`) + 후향적 양성 검증 재발견 `2`종**. |
| **E3** | `murcko_scaffold` 컬럼 기반 ChEMBL 185 + DeNovo 462 단순 문자열 합집합 (`322`종) | ChEMBL 컬럼에 입체화학 태그(`@`) 9종 잔존, DeNovo는 비이성질체(`0`종) | 표준 비이성질체 Bemis-Murcko(`isomericSmiles=False`) 통일 기준: ChEMBL 185 `146`종, DeNovo 462 `240`종, 공유 `68`종, DeNovo 신규 `+172`종 → **통합 647종 정확값 `318`종 (`Tier C1 146`종 기준 `86`종)**. |

---

## 2. 과학적 해석 및 통계적 보고 지침 (Mandatory Interpretation Guardrails)

### 2.1 기존 BACE1 실험 활성 재발견 2종의 정확한 위상
- **`CHEMBL3946221` (`Tier C1 / C1_OptionB_DualConfirmed`)**: ChEMBL 37 인간 BACE1 FRET 어세이(`CHEMBL3887679`, `doc CHEMBL3886403`, 2015) 실측 **`IC50 = 8.0 nM` (`pIC50 = 8.10`)**. GNN 외부 임계값 보정셋(`threshold_calibration`, `n=2,941`)에 포함된 1건으로, 미실험 후보가 아닌 **기지 고활성 억제제의 후향적 재발견**으로 명시한다.
- **`CHEMBL3965121` (`Tier C1 / C1_4DJV_OpenFlap_Rescued`, ChEMBL 대표 4번)**: 2개 독립 어세이(`CHEMBL3887679` `176.6 nM`, `CHEMBL5734173` `177.0 nM`, `pChEMBL = 6.75`) 실측 억제제. `6 < pIC50 < 7` 회색지대로 GNN 외부 보정셋에서 완전히 제외되어 **데이터 누출 0** 상태에서 5HU1 충돌군으로부터 4DJV 개방형 도킹으로 **맹검 구출(blind rescue)**된 파이프라인 양성 검증 증거로 서술한다.
- **민감도 검증 완료**: 2종을 제외한 미실험 풀(`ChEMBL 183 vs DeNovo 462`, `Tier C1 41 vs 103`)에서도 모든 통계적 효과 크기와 결론이 동일하게 유지됨(`untested_only_sensitivity_check.tsv`).

### 2.2 다중검정(BH-FDR) 및 스캐폴드 군집 보정 기준
- **BH-FDR 보정 (`stage_matched_effect_sizes_fdr_corrected.tsv`)**:
  - `Option C Total (462 vs 185)`의 핵심 3D 친화도 우위(`2-State Max CNNaff` $\delta=+0.352, q=8.68\times 10^{-11}$; `5HU1 CNNaff` $\delta=+0.335, q=6.12\times 10^{-10}$; `5HU1 Any Asp` $h=+0.244, q=0.017$)는 강건하게 유지된다.
  - 반면 **`Tier C1 Core (103 vs 43)`의 `2-State Max CNNaffinity`**($p=0.0352 \to q_{\text{within}}=0.6588, q_{\text{global}}=0.1013$), `Option C BBB_Martins`($q_{\text{within}}=0.0506$), `Option C hERG 연속형`($q_{\text{within}}=0.0650$)은 BH-FDR 후 비유의이므로 **통계적 유의성 대신 방향성·효과 크기 경향**으로만 기술한다.
- **스캐폴드 군집 보정 (`scaffold_cluster_adjusted_sensitivity.tsv`)**:
  - 동족 RL 계열의 비독립성(pseudoreplication)을 제거하기 위해 비이성질체 Murcko 스캐폴드별 중앙값으로 축약(`240 vs 146` 스캐폴드)해도 **`Option C Max 2-State CNNaff` ($\delta=+0.273, p=6.94\times 10^{-6}, q_{\text{FDR}}=7.63\times 10^{-5}$)**와 **`5HU1 CNNaff` ($\delta=+0.252, p=3.24\times 10^{-5}, q_{\text{FDR}}=1.71\times 10^{-4}$)** 우위는 확고히 유지된다.
  - 반면 **`QED` ($p=0.893$), `5HU1 LLE_CNN` ($p=0.103$), `hERG` ($p=0.247$), `Tier C1 Max 2-State` ($p=0.156$)** 차이는 스캐폴드 군집 보정 시 통계적으로 소멸하므로, 보고서에서 해당 항목을 "유의한 개선"으로 단정하지 않는다.

### 2.3 적용 가능 영역(AD) 및 REINVENT4 RL 보상 순환성 분리 원칙
- **AD 현실**: GNN 학습역(MoleculeNet BACE `1,513`) 대비 `Low AD (<0.25)` 비율은 **ChEMBL 185종 `80.0%`**, **REINVENT4 462종 `84.6%`**, **통합 647종 `83.3%`** (`High AD ≥ 0.40` 각 `0.0%`). 확장 BACE1 실험 통합셋(`7,393`) 기준에서도 통합 647종의 `60.9%`가 `Low AD`이다. ADMET-AI 회귀 외삽 경고(`warning_unreliable_reg_extrapolation`)는 ChEMBL 185종 `36.8%`, REINVENT4 462종 **`23.4%`**(`Tier C1 25.2%`), 통합 647종 `27.2%`이다.
- **In-Loop vs Out-of-Loop 분리**: REINVENT4의 `GNN 평균 확률`, `GNN 3/3`, `BBB`, `AMES`, `hERG`, `QED`는 RL 보상 함수에 직접 포함된 **In-Loop 최적화 지표**이다. 따라서 생성 모델의 독립적 일반화 성능은 RL 루프에 전혀 사용되지 않은 **Out-of-Loop 3D GNINA 도킹(`5HU1`·`4DJV` `CNNaffinity`, 촉매 Asp 접촉, 4DJV 충돌 해소, 2-State Joint Pareto `84.5%`)**을 주 증거로 제시한다.

### 2.4 도킹 예측 및 물리화학적·안전성 한계
- **도킹 판별력 한계**: 외부 스캐폴드 홀드아웃 Lockbox(`n=120`)에서 `CNNaffinity` ROC-AUC는 **`0.627` (5HU1) / `0.656` (4DJV)**, Spearman $\rho = 0.228 \sim 0.262$로 중등도 수준이다. `CNNaffinity`는 실험 $pK_i$/$p\text{IC}_{50}$의 근사치일 뿐이며 생화학적 BACE1 효소 어세이 검증이 필수이다.
- **pH · 수용체 · 선택성 · 안전성 한계**: 엔도솜 산성 도킹(`pH 5.0`)과 혈중/심근 생리적 조건(`pH 7.4`) 간 이온화 차이; 강체 수용체 근사(보존 물분자·유도적합·MD 미반영); 상동 효소 **BACE2 / Cathepsin D·E 선택성 미평가**; 높은 `DILI ≥ 0.5` 경고율(`93.7%`, Lockbox AUC `0.579` 과다 양성 편향 포함); 통합 647종 중 `hERG ≥ 0.50` `61.2%`(`Tier C1 51.4%`) 및 미지정 입체중심 키랄 플래그 `67`종(`10.4%`, `Tier C1 24`종 `16.4%`)의 합성 전 거울상이성질체 분할 검증 필요성을 명시한다.
