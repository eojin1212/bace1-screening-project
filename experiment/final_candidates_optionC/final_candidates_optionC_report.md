# 인간 BACE1 억제제 최종 예측 후보군 확정 패키지 보고서 (안 C: `185`종)

- **작성일**: 2026-12-14
- **최종 확정 규모**: **안 C 전체 `185`종** = **`Tier C1` 핵심 1차 후보군 `43`종** + **`Tier C2` 폐쇄형 특이 확장 풀 `142`종** (**상호배타적 분리**, 중복 `0`)
- **패키징 스크립트·무결성 JSON**: [build_final_optionC_package.py](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/build_final_optionC_package.py), [final_candidates_integrity_summary.json](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/final_candidates_integrity_summary.json)
- **준수 제약**: 기존 원본 파일(`bace_admet_tier1_candidates.tsv.gz` `4,367 × 135`, `bace_admet_tier1_docking_5HU1_ASP289H.tsv.gz` `4,367 × 160` 등) **무변경 유지**, **임의 가중치·임의 Top-N 절단·추가 필터링 미실행**

---

## 1. 최종 후보군 구성 · 교집합 · 데이터 무결성 검증

### 1.1 계층 및 교집합 검증 (`185 = 43 + 142`, 중복 `0`)

| 최종 계층 / 세부 코호트 | 후보 수 | 고유 Murcko Scaffold (`비율`) | 선정 근거 (무가중치 · 무Top-N) |
|---|---:|---:|---|
| **`Tier C1` 핵심 1차 후보군 (소계)** | **`43`** | **`40` (`93.0%`)** | 플래그십 교집합 + 2-상태 이중 확인 + `4DJV` 개방형 엄격 구출 |
| ├ `C1_Flagship_OptionB_AND_Pareto` | `12` | `12` (`100.0%`) | `안 B` ∩ `파레토 P3` (`4`종 `4DJV` 2-상태 확인 포함, 전원 확정 입체화학) |
| ├ `C1_OptionB_DualConfirmed` | `18` | `17` (`94.4%`) | `안 B` 단독 중 `4DJV` (`CNNaff ≥ 6.7674 + Vina < 0 + CS ≥ 0.50 + Asp ≤ 3.5Å`) 이중 확인 |
| ├ `C1_Pareto_DualConfirmed` | `9` | `8` (`88.9%`) | `파레토 P3` 단독 중 `4DJV` (`CNNaff ≥ 6.7674 + Vina < 0 + CS ≥ 0.50`) 이중 확인 |
| └ `C1_4DJV_OpenFlap_Rescued` | `4` | `4` (`100.0%`) | `5HU1` 충돌군(`93`) → `4DJV` (`GNN 3/3 + Vina<0 + CS≥0.5 + CNNaff≥6.7674 + Asp≤3.5Å`) 구출 |
| **`Tier C2` 폐쇄형 특이 확장 풀 (소계)** | **`142`** | **`114` (`80.3%`)** | `5HU1` 폐쇄형 특이 고친화도·기전·파레토 확장군 (`Tier C1`과 완전 상호배타) |
| ├ `C2_OptionB_ClosedFlap` | `87` | `69` (`79.3%`) | `안 B` 잔여 폐쇄형 특이 후보 |
| └ `C2_Pareto_ClosedFlap` | `55` | `46` (`83.6%`) | `파레토 P3` 잔여 폐쇄형 특이 후보 |
| **안 C 전체 확정 후보군 (`C1 + C2`)** | **`185`** | **`146` (`78.9%`)** | `안 B (117)` ∪ `파레토 P3 (76)` ∪ `4DJV 엄격 구출 (4)` (`C1 ∩ C2 = 0`, 공유 스캐폴드 `8`) |

### 1.2 데이터 무결성 · 입체이성질체 불확실성 · 경고 지표 점검
- **원본 무결성**: `bace_admet_tier1_candidates.tsv.gz` (`4,367 × 135`) 및 `bace_admet_tier1_docking_5HU1_ASP289H.tsv.gz` (`4,367 × 160`) 변동 없음 확인.
- **최종 테이블 완전성**: `final_candidates_optionC_185.tsv` **`185 × 230`열** (BACE1·ADMET 원본 `135`열 + `5HU1`·`4DJV` 도킹 점수/촉매 Asp/포즈 RMSD/선정근거/입체불확실성/경고/포즈·이미지 경로 전량 보존), 중복 `chembl_id = 0`, 핵심 24개 컬럼 결측 `0`.
- **입체이성질체 2-상태 통합 테이블**: [final_candidates_optionC_185_per_isomer_5HU1_4DJV.tsv](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/final_candidates_optionC_185_per_isomer_5HU1_4DJV.tsv) **`236`행** 보존.
  - 확정 입체화학(`1` 이성질체): **`146`종 (`78.9%`)** / 미지정 입체중심: `39`종 (`21.1%`)
  - **`chiral_resolution_flag` (`spread ≥ 0.50` pK)**: 전체 `18`종 (`Tier C1 10`종, `Tier C2 8`종) 명시적 경고 병기.
- **ADMET 안전성 경고 프로필 (`185`종 전체)**:
  - `hERG < 0.50` (저위험): **`87`종 (`47.0%`)**, `0.50–0.70` (중등도): `71`종 (`38.4%`), `≥ 0.70` (고위험 경고): `27`종 (`14.6%`)
  - `DILI ≥ 0.50` 경고: `175`종 (`94.6%` — 외부 검증 AUC `0.579` 한계에 따라 하드 제외 없이 경고 지표로 유지)
- **포즈 및 2D 이미지 1:1 무결성**: 개별 `5HU1` SDF **`185`개**, 개별 `4DJV` SDF **`185`개**, 개별 2D 구조 PNG **`185`개** 모두 확인 완료.

---

## 2. 안 C 전체 분포 시각화 및 2D 구조 그리드

- **안 C 3패널 통합 지형도** (`5HU1 vs 4DJV` 교차도킹, `2D GNN vs 3D CNNaffinity`, `LLE_CNN vs hERG`): [optionC_185_landscape_summary.png](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/visualizations/optionC_185_landscape_summary.png)
- **2D 구조 개요 그리드**:
  - `Tier C1` 플래그십 `12`종 + `4DJV` 구출 `4`종 하이라이트(`16`종): [tierC1_flagship12_and_rescue4_grid.png](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/structures/tierC1_flagship12_and_rescue4_grid.png)
  - `Tier C1` 전체 `43`종: [tierC1_core_43_grid.png](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/structures/tierC1_core_43_grid.png)
  - `Tier C2` 전체 `142`종 (3페이지): [p1](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/structures/tierC2_expansion_142_grid_p1.png), [p2](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/structures/tierC2_expansion_142_grid_p2.png), [p3](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/structures/tierC2_expansion_142_grid_p3.png)

---

## 3. 대표 후보 4종 결합 구조 및 수용체-리간드 상호작용 분석

안 C의 핵심 축(2-상태 플래그십, 고친화도 2-상태 플래그십, 폐쇄형 초고친화도 플래그십, 개방형 `4DJV` 구출)을 각각 대표하는 **`Tier C1` 대표 후보 4종**의 실제 3D 좌표(`5HU1_ASP93m_ASP289H` & `4DJV_aligned_ASP93H_ASP289m`) 기반 상호작용을 정밀 분석·시각화했다.

- 통합 4종 플레이트: [representative_4_combined_plate.png](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/visualizations/representative_4_combined_plate.png)
- 상호작용 원시 JSON: [representative_4_interactions.json](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/visualizations/representative_4_interactions.json)
- PyMOL 3D 인터랙티브 점검 스크립트: [inspect_rep4_in_pymol.pml](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/visualizations/inspect_rep4_in_pymol.pml)

| 대표 후보 (`subtier`) | 핵심 프로필 (`GNN` / `BBB` / `AMES` / `hERG`) | `5HU1` (폐쇄형) 도킹 및 주요 상호작용 (`≤3.5 Å` 극성) | `4DJV` (개방형) 도킹 및 주요 상호작용 (`≤3.5 Å` 극성) | 개별 시각화 / 3D 포즈 |
|---|---|---|---|---|
| **1. `CHEMBL6193479`**<br>*(2-상태 플래그십, `B∩P1∩P2∩P3`, 확정입체)* | `GNN 0.705` (3/3)<br>`BBB 0.913`, `AMES 0.370`<br>**`hERG 0.460` (저위험)**<br>`LLE 4.60` / 경고: `DILI` | `CNNaff 7.304`, `CS 0.550`, `Vina -6.97`<br>**극성 3건**: `Asp32 OD2 (3.29 Å)`, `Thr231 OG1 (3.15 Å)`, `Gln73 NE2 (3.16 Å)` + `Phe108/Tyr71` 소수성 | **`CNNaff 7.129`, `CS 0.817`, `Vina -7.57`**<br>**극성 6건 (이중 촉매 Asp!)**: **`Asp228 OD2 (2.87 Å) / OD1 (3.32 Å)`**, **`Asp32 OD2 (3.30 Å) / OD1 (3.33 Å)`**, `Gly34 O (3.04 Å)`, `Gly230 O (3.14 Å)` | [시각화 PNG](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/visualizations/rep1_CHEMBL6193479_binding.png)<br>[5HU1](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/poses/per_compound/CHEMBL6193479_5HU1.sdf) · [4DJV](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/poses/per_compound/CHEMBL6193479_4DJV.sdf) |
| **2. `CHEMBL4209360`**<br>*(고친화도 2-상태 플래그십, `B∩P2∩P3`, 확정입체)* | `GNN 0.683` (3/3)<br>`BBB 0.851`, **`AMES 0.081`**<br>**`hERG 0.447` (저위험)**<br>`LLE 4.31` / 경고: `DILI` | **`CNNaff 7.902`**, `CS 0.774`, `Vina -2.83`<br>**극성 4건**: `Gly230 O (2.77 Å)`, `Gln73 O (3.06 Å)`, `Lys107 O (3.11 Å)`, **`Asp32 OD2 (3.22 Å)`** + 불소 할로겐 접촉(`Gly11/Ile110`) | `CNNaff 6.877`, `CS 0.538`, **`Vina -8.24`**<br>**극성 4건**: `Thr232 OG1/N (2.86 / 3.01 Å)`, **`Asp32 OD2 (3.41 Å)`**, `Gly230 O (3.45 Å)` (양 수용체 `Asp32`+`Gly230` 보존) | [시각화 PNG](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/visualizations/rep2_CHEMBL4209360_binding.png)<br>[5HU1](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/poses/per_compound/CHEMBL4209360_5HU1.sdf) · [4DJV](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/poses/per_compound/CHEMBL4209360_4DJV.sdf) |
| **3. `CHEMBL5925403`**<br>*(폐쇄형 초고친화도 플래그십, `B∩P1∩P2∩P3`, 확정입체)* | `GNN 0.686` (3/3)<br>`BBB 0.893`, **`AMES 0.013`**<br>**`hERG 0.495` (저위험)**<br>**`LLE 5.58`** / 경고: `DILI, CYP3/5` | **`CNNaff 7.937`, `CS 0.941`, `Vina -7.92`**<br>**극성 5건**: `Thr232 OG1 (2.92 Å)`, `Ser35 OG (3.21 Å)`, `Ser10 O (3.40 Å)`, **`Asp32 OD2 (3.44 Å)`**, `Gly230 O (3.49 Å)` + `Ala335/Leu30/Ile110` 3중 불소 접촉 | `CNNaff 6.638`, `CS 0.361`, `Vina -7.94`<br>극성 3건(`Gly230 3.17`, `Thr231 3.30`, `Arg235 3.31 Å`) — 폐쇄형 `Tyr71` 플랩 안정화 의존적 결합 확인 (`RMSD 3.77 Å`) | [시각화 PNG](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/visualizations/rep3_CHEMBL5925403_binding.png)<br>[5HU1](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/poses/per_compound/CHEMBL5925403_5HU1.sdf) · [4DJV](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/poses/per_compound/CHEMBL5925403_4DJV.sdf) |
| **4. `CHEMBL3965121`**<br>*(개방형 `4DJV` 구출 대표, 스피로-아미노이미다졸론)* | `GNN 0.420` (3/3)<br>`BBB 0.841`, `AMES 0.453`<br>`hERG 0.721` *(고위험 경고)*<br>**`DILI = 0` (경고 없음)** | `CNNaff 6.180`, `CS 0.413`, **`Vina +4.64` (충돌)**<br>스피로-사이클로헥실기가 폐쇄형 `Ser35 (2.15 Å)`·`Gln73 (2.22 Å)`과 입체 충돌 | **`CNNaff 7.267 (+1.087)`, `CS 0.936`, `Vina -9.78`**<br>**극성 6건 (정통 4점 이중 Asp H-결합!)**: **`Asp228 OD2/OD1 (2.85/3.03 Å)`**, **`Asp32 OD1/OD2 (2.91/3.10 Å)`**, **`Trp76 NE1 (2.93 Å)`**, `Gly230 O (3.28 Å)` | [시각화 PNG](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/visualizations/rep4_CHEMBL3965121_binding.png)<br>[5HU1](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/poses/per_compound/CHEMBL3965121_5HU1.sdf) · [4DJV](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/poses/per_compound/CHEMBL3965121_4DJV.sdf) |

---

## 4. 최종 확정 산출물 전체 목록 (`experiment/final_candidates_optionC/`)

| 구분 | 파일 경로 | 규격 / 설명 |
|---|---|---|
| **최종 마스터 (`185`종)** | [final_candidates_optionC_185.tsv](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/final_candidates_optionC_185.tsv) ([.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/final_candidates_optionC_185.tsv.gz)) | `185 × 230` (전체 BACE1·ADMET·5HU1·4DJV·근거·경고) |
| **Tier C1 핵심 (`43`종)** | [final_tierC1_core_43.tsv](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/final_tierC1_core_43.tsv) ([.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/final_tierC1_core_43.tsv.gz)) | `43 × 230` (상호배타, 고유 스캐폴드 `40`) |
| **Tier C2 확장 (`142`종)** | [final_tierC2_expansion_142.tsv](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/final_tierC2_expansion_142.tsv) ([.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/final_tierC2_expansion_142.tsv.gz)) | `142 × 230` (상호배타, 고유 스캐폴드 `114`) |
| **입체이성질체 통합** | [final_candidates_optionC_185_per_isomer_5HU1_4DJV.tsv](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/final_candidates_optionC_185_per_isomer_5HU1_4DJV.tsv) | `236` 입체이성질체별 `5HU1`·`4DJV` 병렬 결과 |
| **통합 결합 포즈 SDF** | [optionC_185_5HU1](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/poses/final_optionC_185_5HU1_best_poses.sdf) / [4DJV](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/poses/final_optionC_185_4DJV_best_poses.sdf) · [tierC1_43_5HU1](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/poses/final_tierC1_43_5HU1_best_poses.sdf) / [4DJV](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/poses/final_tierC1_43_4DJV_best_poses.sdf) · [tierC2_142_5HU1](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/poses/final_tierC2_142_5HU1_best_poses.sdf) / [4DJV](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/poses/final_tierC2_142_4DJV_best_poses.sdf) | 전체·계층별 통합 `.sdf` 및 `.sdf.gz` + `poses/per_compound/` 개별 `370`개 SDF |
| **2D 구조 이미지** | `structures/per_compound/` (`185`개 PNG) + `tierC1_core_43_grid.png`, `tierC1_flagship12_and_rescue4_grid.png`, `tierC2_expansion_142_grid_p1~3.png` | 개별 고해상도 2D 구조 및 전체 그리드 |
| **대표 4종 및 지형도** | `visualizations/rep1~4_*_binding.png`, `representative_4_combined_plate.png`, `optionC_185_landscape_summary.png`, `inspect_rep4_in_pymol.pml` | 300 DPI 출판급 시각화 및 PyMOL 스크립트 |
