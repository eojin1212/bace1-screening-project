# 최종 연구 감사 보완 및 재검증 결과 보고서 (`final_research_audit_resolution.md`)

- **작성일**: 2026-12-15 (KST)
- **기반 감사 문서**: [final_research_audit.md](file:///C:/Users/DS/deep-learning/experiment/final_research_audit.md)
- **보완 관리 원칙**:
  1. **기존 원본 계산 데이터·선정 결과·보고서 100% 보존** — 핵심 원본 파일 `15`종 전수 SHA-256 사전/사후 해시 대조 결과 **`15 / 15 (100.0%)` 0바이트 무변경 확인**.
  2. **추가 모델 계산 0건** — GNN, ADMET-AI, REINVENT4, GNINA 재추론·재도킹 없이 기존 저장 수치·이미 적합된 Platt 계수·표준화 규칙·통계 검정·메타데이터·락파일·이식성 템플릿으로만 보완.
  3. **별도 디렉터리 및 변경 이력 관리** — 모든 보완 산출물은 `experiment/final_audit_remediation/` 하위에 체계적으로 분리 저장하고 [changelog_manifest.json](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/changelog_manifest.json)에 자동 기록.

---

## 1. 감사 항목별 보완 및 재검증 결과 총괄표 (`R1 ~ R9`)

| ID | 감사 지적 사항 | 보완 조치 (별도 관리 산출물) | 재검증 결과 | 상태 |
|---|---|---|---|---|
| **R1** | ChEMBL Option C `185`종 내 기존 인간 BACE1 실험 활성 2종(`CHEMBL3946221` 8.0 nM, `CHEMBL3965121` 177 nM) 미구분 | 통합 `647`종 마스터 테이블에 `experimental_bace1_status` 등 5개 감사 컬럼 추가; **미실험 `645`종(`183+462`)** 및 **기지 재발견 `2`종** 별도 분리 저장; 2종 제외 민감도 재검정 수행 | `647 = 645(미실험) + 2(재발견)` 검증, `C1(146) ∩ C2(501) = 0`; 2종 제외 시에도 `Option C Max 2-State CNNaff` $\delta=+0.3524, q=2.04\times 10^{-11}$ 완전 유지 | **RESOLVED** |
| **R2** | `stage_matched_effect_sizes.tsv` 다중검정(BH-FDR) 및 동족 RL 계열 스캐폴드 군집 보정 미포함 | `69`개 전체 검정 BH-FDR(단계 내 23·전체 69)·Bonferroni·RL 축(`In-Loop` vs `Out-of-Loop`) 태깅 완료; 비이성질체 Murcko 스캐폴드별 `median`/`max` 군집 보정 검정(`66`행) 산출 | BH-FDR 통과 `22/25` (비유의 전환 3건 명시: `Tier C1 Max 2-State` $q=0.659$ 등); 스캐폴드 중앙값 보정(`240 vs 146`)에서 3D 친화도 우위($p=6.94\times 10^{-6}, q=7.63\times 10^{-5}$) 강건 유지, `QED`($p=0.893$)·`LLE`($p=0.103$)·`hERG`($p=0.247$) 소멸 명시 | **RESOLVED** |
| **R3** | `final_denovo_optionC_report.md` 8행 도킹 시드 오기 (`seed=42`, 실제 코드는 `seed=20261213`) | 원본 보고서 보존하에 공식 정오표(`errata_and_scientific_addendum.md`) 및 `docker_and_environment_manifest.json` 시드 레지스트리에 **`seed=20261213`** 정정·검증 기록 | 4개 도킹 스크립트 및 전체 JSON 로그 `seed=20261213` 100% 일치 확인 및 정오표 E1 등재 | **RESOLVED** |
| **R4** | `murcko_scaffold` 입체 태그(`@`) 불일치 (ChEMBL 9종 `@` 잔존 vs DeNovo 0종 → 합집합 `322` vs `318`) | 통합 647종 및 DeNovo 스키마 정렬 테이블 전체에 표준 비이성질체 컬럼 `murcko_scaffold_nonisomeric` (`isomericSmiles=False`) 통일 부여 | ChEMBL `146`, DeNovo `240`, 공유 `68`, DeNovo 신규 `172` → **통합 647종 정확값 `318`종 / 통합 Tier C1 `86`종** assert 통과 | **RESOLVED** |
| **R5** | 스키마 비대칭 (DeNovo 테이블에 `warning_unreliable_reg_extrapolation`, `Platt 확률 3열`, MoleculeNet AD 컬럼 부재) | 기존 적합 Platt 계수(`admet_filtering_sensitivity_summary.json`) 및 동일 외삽 규칙(`select_tier_candidates.py`)을 DeNovo 462종에 무추론 대수 적용 + 647종 전체 Morgan AD 산출 (`63`개 통일 컬럼) | ChEMBL 185 대수 재현 오차 `<1e-12` (일치 100%); **DeNovo 462 회귀 외삽률 `23.4%` (`C1 25.2%`) < ChEMBL 185 `36.8%` (`C1 30.2%`)** 신규 규명; 통합 647종 MoleculeNet Low AD `83.3%` (`Any7393 Low AD 60.9%`) 기록 | **RESOLVED** |
| **R6** | 가상환경별 의존성 락파일 부재 및 RDKit 패치 차이(`2026.09.2` vs `2026.09.3`) 미문서화 | `bace-env`, `admet-gpu-env`, `reinvent4-gpu-env` 3개 가상환경 `pip freeze` 락파일 저장 + Docker `gnina/gnina:v1.3.3` digest 및 RDKit 패치 노트 매니페스트 작성 | 3개 `requirements_*.txt` 생성 검증 + Docker digest `sha256:9da3dc61eef2...` 고정 기록 | **RESOLVED** |
| **R7** | TOML 13개 및 PyMOL `.pml` 2개에 `C:\Users\DS\deep-learning` 로컬 절대경로 하드코딩 | 원본 보존하에 13개 TOML(`{{REPO_ROOT}}` 템플릿) + 2개 PyMOL(저장소 루트 기준 상대경로) 이식성 사본 `15`종 및 원클릭 경로 생성기 `resolve_portable_configs.py` 구축 | 이식성 사본 `15`종 전체에서 `C:\Users\DS` 하드코딩 매치 **`0`건** 검증; `resolve_portable_configs.py` 드라이런 `13/13` 정상 생성 확인 | **RESOLVED** |
| **R8** | 출판용 PNG 39종 중 9종(RDKit 그리드 8종 + PIL 합성판 1종) PNG 헤더 `dpi=null` | 원본 보존하에 9종 전수의 **픽셀 100% 동일 300 DPI 메타데이터 부여 사본**을 `visualizations_300dpi/`에 생성 | `9 / 9` 픽셀 동일성(`np.array_equal == True`) 및 `dpi == [300.0, 300.0]` 전수 검증 완료 | **RESOLVED** |
| **R9** | 과학적 해석 한계(RL 2D 순환성, 도킹 Lockbox AUC `0.627`/`0.656`, pH 5.0 vs 7.4, 강체 수용체, BACE2/CatD 선택성, DILI/hERG/키랄성, 사전학습 GNN 분할 미상) 체계적 정리 필요 | 공식 부록 `errata_and_scientific_addendum.md` 및 통계표 `rl_evaluation_axis`·`audit_interpretation_note` 컬럼에 전 항목 반영 | 모든 통계표·통합 테이블·부록 문서에 해석 가드레일 일관 반영 완료 | **RESOLVED** |

---

## 2. 보완 과정에서 추가로 확인된 주요 재검증 수치

1. **ADMET-AI 회귀 외삽 경고율 (`warning_unreliable_reg_extrapolation`)**:
   - 스키마 정렬 결과, REINVENT4 최종 462종의 회귀 외삽 경고율은 **`23.4%`** (`Tier C1 103`: `25.2%`)로 기존 ChEMBL 185종의 **`36.8%`** (`Tier C1 43`: `30.2%`)보다 오히려 낮았다(통합 647종: **`27.2%`**).
2. **기지 2종 제외 미실험 풀 민감도 (`untested_only_sensitivity_check.tsv`)**:
   - `Option C Untested (462 vs 183)` 2-State Max `CNNaffinity`: 중앙값 `7.419 vs 7.169`, Cliff's $\delta = +0.3524$ (Medium), $p = 2.91 \times 10^{-12}$, $q_{\text{FDR}} = 2.04 \times 10^{-11}$ (전체 647 결과와 사실상 동일).
   - `Tier C1 Untested (103 vs 41)` 2-State Max `CNNaffinity`: 중앙값 `7.428 vs 7.278`, $\delta = +0.2164$ (Small), $p = 0.0433$, **$q_{\text{FDR}} = 0.3031$** (다중검정 후 비유의 경향 재확인).
3. **스캐폴드 군집 보정 (`scaffold_cluster_adjusted_sensitivity.tsv`, `scaffold_median` vs `scaffold_max`)**:
   - **Option C (`240 vs 146` 스캐폴드, `scaffold_median`)**: Out-of-Loop 3D `max_2state_CNNaffinity` ($\delta=+0.2728, q=7.63\times 10^{-5}$) 및 `5HU1 CNNaffinity` ($\delta=+0.2522, q=1.71\times 10^{-4}$)만 FDR 통과; `4DJV CNNaffinity` ($p=0.024, q=0.062$), `LLE_CNN` ($q=0.189$), `LE_CNN` ($q=0.909$), `hERG` ($q=0.388$), `QED` ($q=0.909$)는 비유의.
   - **Option C (`240 vs 146` 스캐폴드, `scaffold_max`)**: `max_2state_CNNaffinity` ($\delta=+0.2934, q=7.33\times 10^{-6}$), `5HU1 CNNaffinity` ($\delta=+0.2694, q=3.30\times 10^{-5}$), `4DJV CNNaffinity` ($\delta=+0.1949, q=0.0036$), `LLE_CNN_5HU1` ($\delta=+0.1344, q=0.0420$) 통과; `QED` ($q=0.569$)는 여전히 비유의.
   - **Tier C1 (`63 vs 40` 스캐폴드)**: `scaffold_median`·`scaffold_max` 모두 BH-FDR 통과 항목 `0`건 (`scaffold_max 4DJV` 원시 $p=0.017 \to q=0.189$) → Tier C1에서는 개별 분자·스캐폴드 수의 **2.40배 확장(`103 vs 43`, `63 vs 40` 스캐폴드)**과 **동등 이상의 결합력·낮은 hERG 위험(`0.499 vs 0.594`)·낮은 키랄 플래그(`13.6% vs 23.3%`)**가 핵심 강점임이 명확해짐.

---

## 3. 원본 불변성 검증 및 보완 파일 전체 목록

### 3.1 원본 파일 불변성 검증 (`15 / 15 SHA-256` 사전=사후 100% 일치)
- 검증 대상: `chembl_ro5_unique.tsv`, `bace_admet_full_predictions.tsv.gz`, `bace_admet_tier1_candidates.tsv.gz`, `bace_admet_tier2_candidates.tsv.gz`, `bace_admet_tier1_docking_5HU1_ASP289H.tsv.gz`, `final_candidates_optionC_185.tsv`, `final_tierC1_core_43.tsv`, `final_tierC2_expansion_142.tsv`, `final_candidates_optionC_report.md`, `denovo_tier1_candidates.tsv.gz`, `final_denovo_optionC.tsv`, `final_denovo_tierC1_core.tsv`, `final_denovo_tierC2_expansion.tsv`, `stage_matched_effect_sizes.tsv`, `final_denovo_optionC_report.md`
- 전체 SHA-256 기록: [changelog_manifest.json](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/changelog_manifest.json) (`original_files_100pct_unmodified: true`, `no_additional_model_inference_performed: true`).

### 3.2 보완 산출물 디렉터리 (`experiment/final_audit_remediation/`)
- **통합·감사 스키마 정렬 테이블 (`tables/`)**:
  - [final_unified_647_candidates_audited.tsv](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/tables/final_unified_647_candidates_audited.tsv) (`.tsv.gz` 동시 보존, `647 × 63`)
  - [final_unified_tierC1_146_audited.tsv](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/tables/final_unified_tierC1_146_audited.tsv) (`146 × 63`), [final_unified_tierC2_501_audited.tsv](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/tables/final_unified_tierC2_501_audited.tsv) (`501 × 63`)
  - [final_untested_645_candidates_audited.tsv](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/tables/final_untested_645_candidates_audited.tsv) (`645 × 63`), [known_bace1_experimental_rediscoveries_2.tsv](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/tables/known_bace1_experimental_rediscoveries_2.tsv) (`2 × 63`)
  - [final_denovo_462_schema_harmonized.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/tables/final_denovo_462_schema_harmonized.tsv.gz) (`462 × 250`)
- **보정 통계 테이블 (`statistics/`)**:
  - [stage_matched_effect_sizes_fdr_corrected.tsv](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/statistics/stage_matched_effect_sizes_fdr_corrected.tsv) (`69`행)
  - [scaffold_cluster_adjusted_sensitivity.tsv](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/statistics/scaffold_cluster_adjusted_sensitivity.tsv) (`66`행)
  - [untested_only_sensitivity_check.tsv](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/statistics/untested_only_sensitivity_check.tsv) (`14`행)
- **정오표·과학적 해석 부록 (`docs/`)**:
  - [errata_and_scientific_addendum.md](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/docs/errata_and_scientific_addendum.md)
- **재현성 락파일·Docker 매니페스트·이식성 설정 (`reproducibility/`)**:
  - [requirements_bace_env.txt](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/reproducibility/requirements_bace_env.txt), [requirements_admet_gpu_env.txt](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/reproducibility/requirements_admet_gpu_env.txt), [requirements_reinvent4_gpu_env.txt](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/reproducibility/requirements_reinvent4_gpu_env.txt)
  - [docker_and_environment_manifest.json](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/reproducibility/docker_and_environment_manifest.json)
  - [resolve_portable_configs.py](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/reproducibility/resolve_portable_configs.py) 및 `portable_configs/{pilots,production,pymol}/` (`13`개 TOML + `2`개 PyMOL, 하드코딩 경로 `0`건)
- **300 DPI 메타데이터 보강 시각화 사본 (`visualizations_300dpi/`)**:
  - 9종 전수 픽셀 동일 + `300.0×300.0 DPI` 부여 완료 ([representative_4_combined_plate.png](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/visualizations_300dpi/representative_4_combined_plate.png), [tierC1_core_43_grid.png](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/visualizations_300dpi/tierC1_core_43_grid.png), [denovo_flagship_and_rescued_grid.png](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/visualizations_300dpi/denovo_flagship_and_rescued_grid.png) 등 9종)
- **보완 실행 및 검증 스크립트**:
  - [apply_audit_remediations.py](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/scripts/apply_audit_remediations.py), [changelog_manifest.json](file:///C:/Users/DS/deep-learning/experiment/final_audit_remediation/changelog_manifest.json)
