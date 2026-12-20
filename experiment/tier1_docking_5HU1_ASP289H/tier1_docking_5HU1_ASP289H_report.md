# Tier 1 BACE1 후보 4,367종 전체 GNINA 도킹 완료 보고서 (`5HU1_ASP93m_ASP289H`)

- **작성일**: 2026-12-14
- **실행 범위**: Tier 1 후보 **`4,367`종 전체** 전수 분자 도킹 및 기존 BACE1·ADMET 결과 병합 완료
- **준수 제약**: 기존 원본 파일(`bace_admet_tier1_candidates.tsv.gz` 등) **무변경 유지**, **임의의 Top-N 선별·추가 필터링 미실행**, **`4DJV` 전체 도킹 미실행**

---

## 1. 적용된 동결 프로토콜 및 체크포인트 아키텍처

- **실행 스크립트**: [run_tier1_docking.py](file:///C:/Users/DS/deep-learning/experiment/tier1_docking_5HU1_ASP289H/run_tier1_docking.py) (병렬 GPU 실행기: [docker_parallel_gnina.py](file:///C:/Users/DS/deep-learning/experiment/docking_prep/docker_parallel_gnina.py))
- **수용체 / 박스**: [5HU1_ASP93m_ASP289H.pdb](file:///C:/Users/DS/deep-learning/experiment/docking_prep/receptors/5HU1_ASP93m_ASP289H.pdb) (폐쇄형 플랩, 성숙서열 `Asp32- / Asp228H`) / [5HU1_66F_native.sdf](file:///C:/Users/DS/deep-learning/experiment/docking_prep/native_ligands/5HU1_66F_native.sdf) (`--autobox_add 4.0`)
- **GNINA 설정**: `gnina/gnina:v1.3.3` (CUDA 12.6, RTX 4060 `8,188 MiB`), `--cnn default`, `--cnn_scoring rescore`, `--exhaustiveness 8`, `--num_modes 9`, `--seed 20261213`, **`--workers 6`, `--cpu_per_worker 4`**
- **리간드 전처리**: 미지정 입체중심 열거(`maxIsomers=4`) → `obabel -p 5.0` 선양성자화 → RDKit `ETKDGv3` + `MMFF94s/UFF` → 비방향족 포화고리 이면각 기반 최대 `2`개 pucker 유지 → 출력 SDF `sanitize=False` 파싱(설폭사이드/설핀아미드 100% 복구)
- **중단/재개 체크포인트**: `100`종 단위 **`44`개 배치**(`batch_000` ~ `batch_043`, 마지막 배치 `67`종)마다 입력 SDF·도킹 SDF·타이밍 JSON·3계층 TSV 저장 후 원자적 `.done` 마커 기록 (`batch_000` 스모크 테스트 후 전체 실행에서 `[SKIP DONE]` 재개 동작 실증 완료)

---

## 2. 무결성 검증 (실패 · 누락 · 중복 · 원본 보존)

- 요약 JSON: [tier1_5HU1_ASP289H_summary.json](file:///C:/Users/DS/deep-learning/experiment/tier1_docking_5HU1_ASP289H/tier1_5HU1_ASP289H_summary.json)
- 감사 로그: [tier1_5HU1_ASP289H_failures_audit.tsv](file:///C:/Users/DS/deep-learning/experiment/tier1_docking_5HU1_ASP289H/tier1_5HU1_ASP289H_failures_audit.tsv)

| 검증 항목 | 결과 | 판정 |
|---|---:|---|
| Tier 1 입력 화합물 수 (`bace_admet_tier1_candidates.tsv.gz`) | `4,367` | 원본 불변 확인 (`4,367 × 135`) |
| 도킹 성공 화합물 수 (`docking_status == "ok"`) | **`4,367 / 4,367` (`100.0%`)** | **실패 0 · 누락 0** |
| 도킹 완료 입체이성질체 수 (`per_isomer`) | **`5,502`** (열거 `5,579` 중 `77`개 입체불가능 epimer 제외) | **결측 0 · 중복 0** |
| 도킹 완료 인스턴스 수 (`per_instance`, 고리 pucker 포함) | **`9,451 / 9,451`** | **결측 0 · 중복 0** |
| 저장된 전체 결합 포즈 수 (`all_poses.sdf.gz`) | **`85,059`** (`9,451 × 9` 포즈) | **100% 보존** |
| 저장된 화합물별 최적 포즈 수 (`best_pose_per_compound.sdf.gz`) | **`4,367`** (`CNNaffinity` 우승 인스턴스 Top-1) | **100% 보존** |
| 병합 마스터 테이블 (`bace_admet_tier1_docking_5HU1_ASP289H.tsv.gz`) | **`4,367 × 160`** (기존 `135`열 + 도킹 `25`열) | **1:1 행 순서·값 완전 일치, 도킹 결측 0** |
| 중복 ID (`chembl_id` / `isomer_id` / `instance_id`) | **`0` / `0` / `0`** | **중복 없음** |

- **감사 로그 상세 (`86`건, 화합물 단위 실패 `0`건)**:
  - `etkdg_embed / skipped_epimer` (`77`건): 동일 화합물의 다른 유효 입체이성질체가 이미 정상 임베딩된 상태에서 입체적으로 불가능한 고변형 epimer만 생략.
  - `obabel_protonate / fallback` (`9`건): OpenBabel `-p 5.0` 출력에서 비표준 원자가가 발생한 이성질체를 안전하게 중성 SMILES로 폴백하여 전량 정상 도킹.
  - GNINA 도킹 실패(`gnina_docking / error`): **`0`건**.

---

## 3. 전체 계산 시간 및 RTX 4060 GPU 실측 지표

| 구간 | 실측 시간 | 비고 |
|---|---:|---|
| 리간드 전처리 (44배치 합계: 입체열거 + pH 5.0 + ETKDGv3/MMFF94s) | `2,374.55 s` (`39.58 min`) | 배치당 평균 `54.0 s` |
| **GNINA GPU 도킹 순수 계산 (44배치 컨테이너 내부 합계)** | **`22,098.43 s` (`6.138시간`)** | Docker 오버헤드 포함 `22,139.15 s` |
| SDF 파싱 및 3계층 TSV 생성 (44배치 합계) | `41.30 s` | `sanitize=False` 파싱 |
| **44배치 누적 실행 합계** | **`24,555.10 s` (`6.821시간`)** | — |
| 최종 병합 + 85,059 포즈 gzip 압축 + 무결성 검증 | `33.96 s` | — |
| **전체 총 소요 시간** | **`24,589.06 s` (`6.830시간`)** | 사전 추정(`6.2~6.8시간`)과 정확히 일치 |
| 평균 GNINA 처리 속도 | **`2.338 s/inst`** (`5.060 s/cmp`, `25.66 inst/min`) | Gate 3 실측(`2.311 s/inst`)과 일치 |
| GPU 피크 VRAM / 평균 GPU 사용률 | **`1,869 MiB / 8,188 MiB`** / `14.1%` | 44배치 전 구간 안정 유지 |

---

## 4. 도킹 점수 분포 및 촉매 Asp 결합 요약 (기술 통계 — 필터링 미적용)

### 4.1 화합물 단위(`n = 4,367`) 주요 지표 분포

| 지표 (`5HU1_ASP93m_ASP289H`, `CNNaffinity` 주 기준) | 평균 ± 표준편차 | 최솟값 | P10 | P25 | 중앙값 | P75 | P90 | 최댓값 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`docking_CNNaffinity` (주 지표, pK)** | `6.554 ± 0.491` | 4.210 | 5.919 | 6.230 | **6.568** | 6.895 | 7.159 | **8.263** |
| `docking_CNNscore_at_best_CNNaff` | `0.533 ± 0.202` | 0.088 | 0.261 | 0.373 | **0.533** | 0.688 | 0.809 | 0.971 |
| `docking_CNN_VS_at_best_CNNaff` | `3.536 ± 1.457` | 0.474 | 1.620 | 2.377 | **3.490** | 4.626 | 5.518 | 7.599 |
| `docking_minimizedAffinity_at_best_CNNaff` (kcal/mol) | `-7.278 ± 2.457` | -10.556 | -8.956 | -8.346 | **-7.633** | -6.919 | -6.016 | +45.607* |
| `docking_min_minimizedAffinity` (전체 포즈 최저 Vina) | `-8.618 ± 0.768` | -10.932 | -9.587 | -9.164 | **-8.651** | -8.093 | -7.607 | -4.591 |
| `docking_ASP93_dist_A` (성숙 `Asp32`, Å) | `4.299 ± 1.160` | 1.16 | 3.14 | 3.43 | **4.02** | 4.87 | 6.00 | 10.33 |
| `docking_ASP289_dist_A` (성숙 `Asp228`, Å) | `5.366 ± 1.402` | 2.49 | 3.22 | 4.37 | **5.40** | 6.44 | 7.21 | 10.33 |

> `*` **입체 충돌 참고**: `CNNaffinity` 우승 포즈 중 `93`종(`2.13%`)은 `minimizedAffinity > 0 kcal/mol`(폐쇄형 플랩 `5HU1` 내 입체 충돌)을 보였으며(`ASP dist < 2.2 Å`는 `1`종), 향후 후보 우선순위화 단계에서 `minimizedAffinity`와 `CNNscore`를 함께 확인하거나 개방형 `4DJV` 보완 대상으로 검토할 수 있다.

### 4.2 촉매 Asp 극성 접촉 및 입체이성질체 민감도
- **촉매 Asp 극성 접촉 (`≤ 3.5 Å`, `CNNaffinity` 우승 포즈 기준)**:
  - `ASP93 (Asp32) ≤ 3.5 Å`: **`1,294`종 (`29.63%`)**
  - `ASP289 (Asp228) ≤ 3.5 Å`: **`538`종 (`12.32%`)**
  - **어느 한쪽 이상 Asp 접촉 (`≤ 3.5 Å`)**: **`1,612`종 (`36.91%`)**
  - **이중 Asp 동시 접촉 (`ASP93 ≤ 3.5 Å & ASP289 ≤ 3.5 Å`)**: **`220`종 (`5.04%`)**
  - 포즈 신뢰도 `CNNscore ≥ 0.5`: **`2,410`종 (`55.19%`)** (`Vina ≤ -7.0 & CNNscore ≥ 0.5`: `1,763`종)
- **임상 억제제 참고 범위 대비 기술 분포**(필터링 아님, `5HU1_ASP289H` 임상 6종 `CNNaffinity` 범위 `6.39~7.92`, 중앙 `7.20`):
  - `CNNaffinity ≥ 7.0`: `798`종 (`18.3%`), `≥ 7.5`: `87`종 (`2.0%`)
  - `CNNaffinity ≥ 7.0 & CNNscore ≥ 0.5`: `681`종 (`15.6%`) — 이 중 `any Asp ≤ 3.5 Å`: `331`종, `dual Asp ≤ 3.5 Å`: `49`종
- **입체이성질체 민감도**: 다중 입체이성질체 화합물 **`903`종**에서 동일 분자 내 이성질체 간 `CNNaffinity` 격차 중앙값 **`0.314` pK**, 최댓값 **`2.241` pK**, **`≥ 0.50` pK 격차 `267`종 (`29.57%`)**으로 입체이성질체별 결과 보존의 중요성을 재확인했다.
- **기존 2D GNN BACE1 예측 점수와의 독립 모달리티 일치도 (Spearman ρ, `n = 4,367`)**:
  - `AttentiveFP`: **`ρ = +0.2070` (`p = 1.73 × 10⁻⁴³`)**
  - `GAT`: **`ρ = +0.1291` (`p = 1.09 × 10⁻¹⁷`)**
  - `GCN`: **`ρ = +0.0400` (`p = 8.23 × 10⁻³`)**
  - *(참고: 분자량 상관 `ρ = +0.3236`으로 도킹 친화도의 크기 의존성이 존재하므로, 후속 우선순위화 시 리간드 효율 LE 보정 검토 권장)*

---

## 5. 생성 결과 파일 목록

| 파일 | 크기 | 내용 |
|---|---:|---|
| [bace_admet_tier1_docking_5HU1_ASP289H.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/bace_admet_tier1_docking_5HU1_ASP289H.tsv.gz) | `2.63 MB` | **최종 마스터 테이블** (`4,367 × 160`: 기존 BACE1·ADMET `135`열 + 도킹 `25`열) |
| [tier1_5HU1_ASP289H_per_compound.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/tier1_docking_5HU1_ASP289H/tier1_5HU1_ASP289H_per_compound.tsv.gz) | `0.20 MB` | 화합물별 도킹 요약 (`4,367 × 26`) |
| [tier1_5HU1_ASP289H_per_isomer.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/tier1_docking_5HU1_ASP289H/tier1_5HU1_ASP289H_per_isomer.tsv.gz) | `0.33 MB` | **입체이성질체별** 도킹 결과 (`5,502 × 27`) |
| [tier1_5HU1_ASP289H_per_instance.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/tier1_docking_5HU1_ASP289H/tier1_5HU1_ASP289H_per_instance.tsv.gz) | `0.54 MB` | **인스턴스(고리 pucker)별** 도킹 결과 (`9,451 × 29`) |
| [tier1_5HU1_ASP289H_all_poses.sdf.gz](file:///C:/Users/DS/deep-learning/experiment/tier1_docking_5HU1_ASP289H/tier1_5HU1_ASP289H_all_poses.sdf.gz) | `33.88 MB` | 전체 결합 포즈 (`85,059` 포즈) |
| [tier1_5HU1_ASP289H_best_pose_per_compound.sdf.gz](file:///C:/Users/DS/deep-learning/experiment/tier1_docking_5HU1_ASP289H/tier1_5HU1_ASP289H_best_pose_per_compound.sdf.gz) | `2.06 MB` | 화합물별 `CNNaffinity` 우승 Top-1 결합 포즈 (`4,367` 포즈, SD 태그 포함) |
| [tier1_5HU1_ASP289H_failures_audit.tsv](file:///C:/Users/DS/deep-learning/experiment/tier1_docking_5HU1_ASP289H/tier1_5HU1_ASP289H_failures_audit.tsv) | — | 입체 임베딩 생략(`77`) · 양성자화 폴백(`9`) 감사 로그 |
| [tier1_5HU1_ASP289H_summary.json](file:///C:/Users/DS/deep-learning/experiment/tier1_docking_5HU1_ASP289H/tier1_5HU1_ASP289H_summary.json) | — | 전체 무결성·시간·분포 요약 JSON |
| [progress_log.jsonl](file:///C:/Users/DS/deep-learning/experiment/tier1_docking_5HU1_ASP289H/progress_log.jsonl) | — | 44개 배치별 실행 시간·VRAM 체크포인트 로그 |
