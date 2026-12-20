# REINVENT4 신규 Tier 1 (`2,758`종) GNINA `5HU1_ASP93m_ASP289H` 전체 도킹 및 통합 분석 보고서

- **작성일**: 2026-12-15
- **실행 프로토콜 (기존 ChEMBL Tier 1 `4,367`종과 100% 동일 동결)**:
  - 수용체: `5HU1_ASP93m_ASP289H.pdb` (성숙 인간 BACE1 `Asp32- / Asp228H`, 폐쇄형 플랩)
  - 오토박스: `5HU1_66F_native.sdf` (`--autobox_add 4.0`)
  - GNINA `v1.3.3` GPU: `--cnn default`, `--cnn_scoring rescore`, `--exhaustiveness 8`, `--num_modes 9`, `--seed 20261213`, `--workers 6`, `--cpu_per_worker 4`
  - 리간드 전처리: 미지정 입체이성질체 열거(`max=4, seed=20261213`) → OpenBabel `pH 5.0` 양성자화 → RDKit `ETKDGv3` + `MMFF94s/UFF` 다중 고리 퍼커(`max=2`) + 실패 자동 재처리(`obabel --gen3d`)
- **준수 제약**: 기존 ChEMBL 연구 산출물(`4,367`·`306`·`185`·`43`종 등) **100% 무변경 보존**, **`4DJV` 교차 도킹 및 최종 후보 확정은 아직 미실행(대기)**.

---

## 1. 실행 무결성 · 계산 자원 · 데이터 검증 결과

- 도킹 스크립트 및 요약 JSON: [dock_denovo_tier1_5hu1.py](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/scripts/dock_denovo_tier1_5hu1.py), [denovo_5HU1_ASP289H_summary.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/docking_5HU1_ASP289H/denovo_5HU1_ASP289H_summary.json)

| 검증 항목 | 결과 | 비고 |
|---|---:|---|
| **입력 신규 Tier 1 화합물 수** | **`2,758`** | `28`개 배치 (`100`종/배치, 마지막 배치 `58`종) |
| **도킹 성공 / 실패 (`커버리지`)** | **`2,758 / 0` (`100.0%`)** | 자동 재처리 대상 `0`건 (무결성 감사: 무리한 입체 에피머 `8`건만 스킵, 타 이성질체 정상 완료) |
| **도킹 완료 입체이성질체 / 인스턴스** | **`3,823` / `7,103`** | 매니페스트 `7,103`과 100% 일치 |
| **저장된 전체 결합 포즈 / 최적 포즈** | **`63,927` / `2,758`** | `.sdf.gz` 2종 전량 보존 (`sanitize=False` 파싱) |
| **중복 ID (`denovo_id` / `isomer_id` / `instance_id`)** | **`0` / `0` / `0`** | 마스터 테이블 규격 **`2,758 × 174`열** |
| **총 소요 시간 (GNINA GPU / 전처리 포함 합계)** | **`4.825시간` / `5.114시간`** | 평균 `2.446 s/inst` (`24.53 inst/min`), `6.298 s/cpd`, 피크 VRAM **`2,223 MiB`** |

---

## 2. 기존 ChEMBL Tier 1 (`4,367`종) 대비 `5HU1` 도킹 성능 비교

- 통합 분석 스크립트·요약 JSON: [analyze_denovo_5hu1_results.py](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/scripts/analyze_denovo_5hu1_results.py), [denovo_5HU1_analysis_summary.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/docking_5HU1_ASP289H/denovo_5HU1_analysis_summary.json)
- 300 DPI 4패널 분석 그래프: [fig_D1_denovo_5hu1_docking_analysis.png](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/figures/fig_D1_denovo_5hu1_docking_analysis.png)

### 2.1 코호트 및 트랙별 `5HU1` 결합력 · 포즈 신뢰도 · 촉매 Asp 접촉 · 입체 불확실성

| 코호트 ($N$) | 고유 스캐폴드 (신규 vs 185) | `CNNaffinity` 중앙 (최대) | `LLE_CNN` 중앙 | `LE_CNN` 중앙 | `CNNscore` 중앙 (`≥0.50%`) | `Vina` 중앙 | **Any Asp ≤3.5Å (%)** | **Dual Asp ≤3.5Å (%)** | `hERG<0.50` (%) | 확정 입체 (`spread≥0.5` 수) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **기존 ChEMBL Tier 1 (`4,367`)** | 2,912 (—) | `6.568` (`8.263`) | `3.527` | `0.2309` | `0.533` (`55.2%`) | `-7.63` | `36.9%` | `5.0%` | `40.9%` | `79.0%` (`267`) |
| **REINVENT4 전체 (`2,758`)** | **1,434 (`1,310`)** | **`6.896`** (`8.238`) | **`3.973`** | **`0.2385`** | **`0.631` (`72.6%`)** | **`-7.78`** | **`47.0%`** | **`7.5%`** | **`48.2%`** | `72.3%` (`199`) |
| ├ Track A Scaffold Hop (`739`) | 214 (`176`) | **`6.970`** (`8.154`) | `4.007` | `0.2393` | `0.608` (`72.4%`) | `-7.81` | `48.2%` | **`9.2%`** | `38.4%` | `78.2%` (`37`) |
| ├ Track B MMP/MedSim (`1,396`) | 648 (`532`) | **`6.973`** (`8.238`) | **`4.059`** | **`0.2412`** | **`0.662` (`77.7%`)** | **`-7.91`** | **`49.7%`** | `8.5%` | `46.5%` | `73.3%` (`97`) |
| └ Track C De Novo (`663`) | **641 (`638`)** | `6.656` (`8.068`) | `3.749` | `0.2307` | `0.575` (`62.3%`) | `-7.63` | `40.1%` | `4.1%` | **`62.4%`** | `64.7%` (`65`) |

### 2.2 핵심 과학적 발견 3가지
1. **RL 보상 함수에 포함되지 않은 독립 3D 도킹 지표에서의 압도적 향상**:
   - REINVENT4 RL 보상 함수에는 2D GNN과 ADMET-AI만 포함되었고 GNINA 3D 도킹은 전혀 사용되지 않았음에도, REINVENT4 신규 `2,758`종의 `5HU1 CNNaffinity` 중앙값은 **`6.896 pK`**로 기존 ChEMBL Tier 1 `4,367`종(`6.568 pK`) 대비 **`+0.328 pK` 유의하게 상승**(Mann-Whitney **$p = 3.07 \times 10^{-141}$**)하였다.
   - `LLE_CNN` 역시 `3.527 → 3.973` (**$p = 1.67 \times 10^{-87}$**), 포즈 신뢰도(`CNNscore ≥ 0.50`)는 `55.2% → 72.6%`, 촉매 Asp 접촉률(`≤3.5 Å`)은 **`36.9% → 47.0%`** (이중 Asp 접촉 `5.0% → 7.5%`, 총 `207`종!)로 모든 3D 구조 지표가 일제히 개선되었다.
   - 2D BACE1 3-GNN 평균 점수와 3D GNINA `CNNaffinity` 간 교차 모달 상관성도 **Spearman $\rho = +0.3148$ ($p = 1.70 \times 10^{-64}$)**로 뚜렷한 양의 정합성을 보였다.

2. **ChEMBL Tier 1 (`4,367`) + REINVENT4 (`2,758`) 통합 `7,125`종 공동 파레토 Front 1 경쟁 결과**:
   - 임의 가중치 없이 기존 ChEMBL 전체 Tier 1과 신규 REINVENT4 전체 Tier 1을 동일 공간(`Vina < 0 & CNNscore ≥ 0.50`)에 합쳐 비지배 파레토 Front 1을 산출한 결과:
     - **Joint P1 `(GNN, CNNaffinity, LLE)`**: 총 `34`종 중 REINVENT4 **`31`종 (`91.2%`)** vs ChEMBL `3`종
     - **Joint P2 `(GNN, CNNaffinity, -hERG)`**: 총 `45`종 중 REINVENT4 **`42`종 (`93.3%`)** vs ChEMBL `3`종
     - **Joint P3 `(GNN, CNNaffinity, LLE, -hERG)`**: 총 `83`종 중 REINVENT4 **`71`종 (`85.5%`)** vs ChEMBL `12`종
   - 즉, REINVENT4 생성 구조가 단순히 화학 공간의 양적 확장에 그치지 않고 **290만 개 ChEMBL 37 탐색의 다목적 최전선(Pareto Frontier) 자체를 질적으로 상향 이동**시켰음을 정량 입증하였다.

3. **적용 가능 영역(AD) 계층별 3D 도킹 검증 및 입체이성질체 민감도**:
   - BACE1 실험군(`7,393`종) 대비 유사도 계층별 `5HU1` 성능:
     - `High AD (≥0.40, n=26)`: `CNNaff 6.478`, **`Asp ≤3.5Å 65.4%`**, `Dual Asp 15.4%`
     - `Moderate AD (0.25–0.40, n=1,219)`: `CNNaff 6.869`, **`Asp ≤3.5Å 47.7%`**, `Dual Asp 7.1%`
     - `Low AD (<0.25, n=1,513)`: **`CNNaff 6.929`** (`max 8.238`), **`Asp ≤3.5Å 46.1%`**, `Dual Asp 7.7%`, `hERG < 0.50 51.3%`
   - 2D 지문 외삽 구간(`Low AD < 0.25`)에서도 3D 도킹 친화도와 촉매 Asp 결합률이 전혀 저하되지 않아(`AD vs CNNaff ρ = -0.048`), 독립 3D 도킹이 2D GNN 외삽 위험을 효과적으로 보완함을 확인하였다.
   - **입체이성질체 불확실성**: 다중 입체이성질체 화합물 `762`종(`27.6%`) 중 `isomer_CNNaffinity_spread ≥ 0.50 pK`인 **`chiral_resolution_flag = 1`** 화합물은 `199`종(`26.1%`, 중앙 spread `0.281`, 최대 `1.738`)으로 전량 태깅 보존하였다.

---

## 3. 기존 선별 기준 동일 적용 미리보기 및 `4DJV` 교차 도킹 대상·시간 산출 (대기)

기존 ChEMBL 안 C 선별 기준을 **100% 동일하게 미리보기 적용**한 코호트 현황(최종 후보 확정 및 `4DJV` 실행 전):

| 코호트 (기존 ChEMBL과 100% 동일 기준) | REINVENT4 후보 수 (`%`) | 고유 스캐폴드 (신규 vs 185) | `CNNaff` 중앙 | `LLE` 중앙 | `Asp ≤3.5Å` | `hERG <0.50` | 트랙 분포 (`A / B / C`) |
|---|---:|---:|---:|---:|---:|---:|---|
| **안 A 균형 풀 (`GNN 3/3 + Vina<0 + CS≥0.5 + CNNaff≥6.85`)** | `789` (`28.6%`) | 370 (`295`) | `7.300` | `4.295` | `59.4%` | `31.3%` | `258 / 460 / 85` |
| **안 B 기전 코어 (`GNN 3/3 + Vina<0 + CS≥0.5 + CNNaff≥7.0073 + Asp≤3.5Å`)** | **`395`** (`14.3%`)* | **191 (`137`)** | **`7.442`** | **`4.478`** | **`100.0%`** *(이중 18.5%)* | `28.9%` | `116 / 255 / 31` |
| **단독 파레토 Front 1 `P3` (`GNN, CNNaff, LLE, -hERG`)** | **`73`** (`2.65%`) | **55 (`38`)** | **`7.352`** | **`5.045`** | `54.8%` | **`79.5%`** | `13 / 40 / 20` |
| ├ `안 B ∩ 파레토 P3` 플래그십 교집합 | **`23`** | — | — | — | — | — | — |
| **표적 구출군 (`Clash Vina>0 [47]` ∪ `Elenbecestat형 [112]`)** | **`156`** (`5.66%`) | **119 (`97`)** | `6.730` | `3.541` | `42.3%` | `59.0%` | `47 / 52 / 59` |
| **`4DJV` 교차도킹 전체 합집합 (`안 B ∪ P3 ∪ 구출군`, 중복제거)** | **`601`** (`21.8%`) | **333 (`258`)** | **`7.268`** | **`4.310`** | `79.5%` | `40.8%` | `168 / 333 / 109` |

*\*참고: 기존 ChEMBL Tier 1에서 안 B 통과율은 `117 / 4,367 = 2.68%`였으나, REINVENT4 신규 Tier 1에서는 `395 / 2,758 = 14.32%`로 **5.3배 높은 기전 코어 적중률**을 달성함.*

- **`4DJV_aligned_ASP93H_ASP289m` 교차도킹 예상 소요 시간 (기존 `5HU1` 입력 SDF 인스턴스 100% 재사용)**:
  - **합집합 `601`종 전체** (`1,613` 인스턴스 × `2.33 s/inst`): **약 `62.6분` (`~1.04시간`)**
  - *(대안 참고)* 만약 `안 B ∪ P3 ∪ 충돌군(47)`만 우선 수행 시 약 `50분`, `공동 파레토 P3 (71) ∪ 플래그십 (23) ∪ 충돌군 (47)` 등 축소 시 `~15분`.

---

## 4. 저장된 산출물 전체 목록 (`experiment/reinvent4_expansion/docking_5HU1_ASP289H/`)

- **통합 마스터 테이블 (`2,758 × 174`열, 전 BACE1·ADMET 104열·AD·출처·5HU1 도킹·LE/LLE·입체불확실성)**: [denovo_tier1_docking_5HU1_ASP289H_master.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/docking_5HU1_ASP289H/denovo_tier1_docking_5HU1_ASP289H_master.tsv.gz)
- **분석 주석 테이블 (안 B·파레토 P1–P3·공동 파레토·구출군 미리보기 플래그 포함)**: [denovo_5HU1_integrated_analysis_annotated.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/docking_5HU1_ASP289H/denovo_5HU1_integrated_analysis_annotated.tsv.gz)
- **3계층 도킹 테이블**: [per_compound](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/docking_5HU1_ASP289H/denovo_5HU1_ASP289H_per_compound.tsv.gz) (`2,758`), [per_isomer](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/docking_5HU1_ASP289H/denovo_5HU1_ASP289H_per_isomer.tsv.gz) (`3,823`), [per_instance](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/docking_5HU1_ASP289H/denovo_5HU1_ASP289H_per_instance.tsv.gz) (`7,103`), [failures_audit.tsv](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/docking_5HU1_ASP289H/denovo_5HU1_ASP289H_failures_audit.tsv)
- **결합 포즈 SDF**: [all_poses.sdf.gz](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/docking_5HU1_ASP289H/denovo_5HU1_ASP289H_all_poses.sdf.gz) (`63,927` 포즈), [best_pose_per_compound.sdf.gz](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/docking_5HU1_ASP289H/denovo_5HU1_ASP289H_best_pose_per_compound.sdf.gz) (`2,758` 최적 포즈)
- **요약 JSON 및 300 DPI 시각화**: [denovo_5HU1_ASP289H_summary.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/docking_5HU1_ASP289H/denovo_5HU1_ASP289H_summary.json), [denovo_5HU1_analysis_summary.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/docking_5HU1_ASP289H/denovo_5HU1_analysis_summary.json), [fig_D1_denovo_5hu1_docking_analysis.png](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/figures/fig_D1_denovo_5hu1_docking_analysis.png)
