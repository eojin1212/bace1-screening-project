# 데이터 계약 및 최우선 진실원천(SSOT) 참조 명세

**확정 제출 지침 (2026-12-20, v1.4.0)**: 정본은 `report/revisions/submission_final/final.*`의 사용자 확정22쪽이다. 수정·재렌더링하지 않는다. 마지막8개 교정은 `final_submission_revision.md`의 확정 절을 따른다. 정본 자산 선택과 해시는 `submission/file_manifest.json`을 따른다. 보고서 작성·재현 요청을 받으면 `SKILL.md`의 최우선 절차에 따라 별도 경로에 실제 MD·DOCX·PDF를 새로 생성한다.

## 1. 단일 진실원천(SSOT) 우선순위

보고서 작성 시 모든 수치와 파일 경로는 **`experiment/REPORT_DATA_INDEX.json`**을 진입점으로 삼고, 아래 1순위 보완 자료를 최우선 사용한다.

### 1순위: `experiment/final_audit_remediation/` (SSOT)
| 항목 | 상대경로 | 핵심 용도 |
|---|---|---|
| 통합 647종 마스터 | `experiment/final_audit_remediation/tables/final_unified_647_candidates_audited.tsv` | 최종 후보 전체(`185+462=647`), 비이성질체 스캐폴드(`318`), AD·Platt·회귀외삽·기지2종 플래그 |
| 통합 Tier C1 핵심 146종 | `experiment/final_audit_remediation/tables/final_unified_tierC1_146_audited.tsv` | 핵심 후보(`43+103=146`), 스캐폴드(`86`) |
| 통합 Tier C2 확장 501종 | `experiment/final_audit_remediation/tables/final_unified_tierC2_501_audited.tsv` | 확장 후보(`142+359=501`), `C1 ∩ C2 = 0` |
| 조사DB범위내활성기록미확인645종 | `experiment/final_audit_remediation/tables/final_untested_645_candidates_audited.tsv` | `ChEMBL 183 + REINVENT4 462`, 세계전체미실험/신규보장아님 |
| 기지 BACE1 재발견 2종 | `experiment/final_audit_remediation/tables/known_bace1_experimental_rediscoveries_2.tsv` | `CHEMBL3946221` (8.0 nM), `CHEMBL3965121` (176.6–177.0 nM) |
| BH-FDR 보정 효과크기 | `experiment/final_audit_remediation/statistics/stage_matched_effect_sizes_fdr_corrected.tsv` | 69개 검정(`p`, `q_within`, `q_global`, `rl_evaluation_axis`) |
| 스캐폴드 군집 보정 | `experiment/final_audit_remediation/statistics/scaffold_cluster_adjusted_sensitivity.tsv` | `240 vs 146` 스캐폴드 `median`/`max` 민감도 |
| 기존활성2종제외민감도 | `experiment/final_audit_remediation/statistics/untested_only_sensitivity_check.tsv` | `462 vs 183`·C1 `103 vs 41`, 각7검정BH·모든결과동일아님 |
| 공식 정오표·한계 부록 | `experiment/final_audit_remediation/docs/errata_and_scientific_addendum.md` | 정오표 E1~E3 및 해석 가드레일 |
| 300 DPI 보강 그림 9종 | `experiment/final_audit_remediation/visualizations_300dpi/*.png` | `representative_4_combined_plate.png` 및 2D 그리드 8종 |
| 환경·Docker·시드 매니페스트 | `experiment/final_audit_remediation/reproducibility/docker_and_environment_manifest.json` | 3개 venv 버전, Docker digest, 전체 시드 |

---

## 2. 정오표 기반 금지 표현 및 정확 대체값 (Errata Blocklist)

| 금지된 과거/오기 표기 | 정확한 SSOT 표기 | 근거 |
|---|---|---|
| 도킹 시드 `seed=42` | **`seed=20261213`** | 4개 도킹 스크립트·JSON 전수 확인 (`final_denovo_optionC_report.md` 8행 오기) |
| 통합 647종 스캐폴드 `322`종 | **`318`종** (`146` ChEMBL + `172` DeNovo 신규, 공유 `68`; `Tier C1 86`종) | 비이성질체 Murcko(`isomericSmiles=False`) 통일 검증 |
| ChEMBL `185`종 전체 "미실험 후보" | **조사DB범위내활성기록미확인183종+기존활성2종** (`647=645+2`) | 3946221은Calibration포함,3965121은외부분할제외·둘다사전학습미상 |
| "Tier C1 친화도가 통계적으로 유의하게 높다" | **분자δ0.2217/q23 0.658793·골격중앙값δ0.1667/p0.156304/q11 0.681543, 보정후유의성미확인** | 실제예측점수비교이며분석단위/p/q범위구별 |
| "REINVENT4가 QED/LLE를 모두 유의하게 개선/소멸" | **전체분자BH에서는유의, 골격중앙값QED q11 0.908630/LLE q11 0.189109에서는미확인** | 미확인은효과소멸/동등성입증아님 |
| "REINVENT4 GNN/ADMET 향상이 독립적 입증" | **보상적응·동일기준재선별·보상미포함사후도킹평가를구분. 도킹도실험검증은아님** | 최종Joint Pareto는보상포함GNN/hERG와혼합된분석 |
| "AD는표준화1512/Low AD는학습역과유사" | **AD원입력1513·모체1512별도, 낮은참조유사성·실제학습셋미확인** | 적용코드151~165행·R4-25 |
| "미지정입체전체67종" | **복수열거183종/큰점수차경고67종** | n_isomers>1/flag정의·R4-28 |

---

## 3. 보고서 전용 고가독성 300 DPI 한국어 그림 8종 (`generate_report_figures.py` 자동 생성, 중복 삽입 금지)

검증용 전체 v140 자산은 보존하되 **정본의 실제 그림1~7은 `report/figures/`, 그림8만 `report/preimplementation/v140/figures/`**다. 실제 선택은 `submission/file_manifest.json`을 따른다. 그림7·8은17·18쪽 전용 페이지·폭16.5cm로 확정되었다. 새 구조 준비·그림 생성·렌더링은 이번 정리에 포함하지 않는다. v140 figure_manifest는 해당 비교 자산의 원래 계약이며 정본8개 전체의 선택 manifest와 구분한다.

1. `report/figures/fig_01_pipeline_overview_funnel.png` — 2-레인 전체 연구 흐름 및 단계별 후보 선별 압축률 (`2,897,819 → 647`, `{width=16.5}`)
2. `report/figures/fig_02_admet_core6_distributions.png` — 핵심 ADMET 6지표(BBB·AMES·hERG·DILI·Caco-2·QED)의 7개 비교 집단 분포 및 임계값(개선 + 잔여 위험 균형 제시, `{width=16.2}`)
3. `report/figures/fig_03_admet_cns_alignment_balanced.png` — CNS 승인 약물(388종) 대비 비단조 평균 KS 변화 및 근접 상위 8개 vs 이탈 상위 8개 균형 비교(`33개 근접 / 19개 비근접`, `{width=16.2}`)
4. `report/figures/fig_04_chembl185_docking_landscape.png` — 왼쪽교차도킹306/오른쪽최종185=핵심43+확장142. 보완4종은핵심43에포함되어중복가산하지않음. 오른쪽LLE는전원5HU1이며표시폭/범례는R3-11을따름.
5. `report/figures/fig_05_reinvent4_chemspace_and_scaffolds.png` — Morgan PCA 화학 공간 확장(647종) 및 비이성질체 스캐폴드 다양성 확장(`146 → 318종`, `+117.8%`, `{width=16.0}`)
6. `report/figures/fig_06_stage_comparison_and_effect_sizes.png` — 동일 선별 단계 2-상태 결합 예측 점수 및 분자·스캐폴드 군집 보정 효과크기 포레스트(보상 미포함 3D vs 보상 포함 2D 분리, `{width=16.2}`)
7. `report/figures/fig_07_chembl_rep4_structures_and_poses.png` — ChEMBL 고정4종(`CHEMBL6193479`, `CHEMBL4209360`, `CHEMBL5925403`, `CHEMBL3965121`) 2D/보존3D·실제수용체Cα·해당수용체N/O–Asp산소거리 (`{width=16.5}`, 전용1쪽)
8. `report/preimplementation/v140/figures/fig_08_denovo_rep4_structures_and_poses.png` — 생성고정4종(`DENOVO_21483`, `DENOVO_19966`, `DENOVO_18642`, `DENOVO_21341`) 동일구성 (`{width=16.5}`, 전용1쪽). 3D재최적화없음·입체표기보존.

확정 그림8의 DENOVO_21341 실제4DJV N/O–Asp OD1/OD2 최소거리는3.0080437/3.4695695Å다. 모두≤3.5Å이므로 이중 근접이며 표시는3.01/3.47Å다. 이전 `report/figures/fig_08_denovo_rep4_structures_and_poses.png`는 로컬 역사 자산으로 보존하고 제출에서 제외한다.
