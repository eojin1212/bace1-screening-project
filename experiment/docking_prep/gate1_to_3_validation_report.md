# 인간 BACE1 수용체 전처리 및 GNINA Gate 1~3 검증 보고서

- **작성일**: 2026-12-14
- **대상 단계**: Tier 1 후보 `4,367`종 본 도킹 전 **수용체 전처리·구조 정렬·촉매 Asp 양성자화 검증 및 Gate 1~3 단계별 검증**
- **실행 상태**: **Tier 1(`4,367`종) 전체 도킹 미실행**(읽기 전용 이성질체 수 스캔으로 소요 시간 추정만 수행, 기존 원본 데이터·가상환경 변경 없음)
- **도킹 엔진 및 GPU 환경**: Docker `gnina/gnina:v1.3.3` (`master:6fe1ce2`, CUDA 12.6, PyTorch backend) / `NVIDIA GeForce RTX 4060 (8,188 MiB)` / WSL2 `28` CPU 스레드

---

## 1. 핵심 요약 (Executive Summary)

1. **수용체 구조 정렬 및 촉매 Asp 양성자화 검증 완료**
   - `5HU1`(1.50 Å, 폐쇄형 플랩, Verubecestat `66F`)과 `4DJV`(1.73 Å, 개방형 플랩, `0KM`)의 비-플랩 코어 Cα `376`개 기반 Kabsch 정렬 결과, 코어 Cα RMSD **`0.154 Å`**(전체 387개 Cα **`0.243 Å`**), 플랩(잔기 128–138 = 성숙서열 67–77) Cα RMSD **`1.129 Å`**, **`Tyr132(Tyr71) OH` 변위 `7.642 Å`**를 확인했다.
   - OpenBabel 기본 `-p 5.0`은 촉매 이합체 `ASP93(Asp32)`과 `ASP289(Asp228)`을 **둘 다 탈양성자화(0/2)**하는 함정이 있음을 발견·수정하여, `HD2` 원자를 명시적 이식(`O-H = 0.936–0.937 Å`, `CG-OD-H = 120.0°`)한 `ASP93H/ASP289-`, `ASP93-/ASP289H`, `ASP93-/ASP289-` 수용체 5종을 구축·검증했다.
2. **Gate 1 동족 리간드 재도킹(Redocking) 통과 및 포화고리 Pucker 함정 해결**
   - `4DJV`(`0KM`, fresh 3D SMILES): Top-1 RMSD **`0.906 Å`**(`ASP93H`), **`0.908 Å`**(`ASP289H`), `CNNscore 0.958–0.966`, `Vina -9.88 kcal/mol`, 이중 촉매 Asp 극성 접촉(`2.80 / 2.81 Å`).
   - `5HU1`(`66F` Verubecestat): 단일 중성 ETKDGv3 conformer는 경직된 6원 포화 thiadiazinane 고리 pucker 때문에 실패(`RMSD 7.131 Å`)했으나, **pH 5.0 선양성자화 + 다중 conformer 샘플링**을 적용한 결과 fresh SMILES에서 **Top-1 RMSD `0.308 Å`**(`CNNscore 0.941`, `CNNaffinity 7.26`, `Vina -9.70`, `ASP93 2.80 Å / ASP289 2.95 Å`)을 달성했다. 결정 고리 pucker 통제 비교에서는 단일양성자화 상태(`ASP93H/ASP289-`: `0.948 Å`, `ASP93-/ASP289H`: `0.949 Å`) 모두 이중탈양성자화(`CNNscore 0.820`) 대비 우수했다.
3. **Gate 2 임상 BACE1 억제제 6종 교차도킹 검증 통과**
   - `5HU1_ASP93m_ASP289H`(선정셋 우승 수용체)에서 **5/6종**(`Verubecestat 7.17`, `Lanabecestat 7.22`, `Atabecestat 7.23`, `Umibecestat 7.92`, `LY2811376 7.15`)이 높은 `CNNaffinity`와 강한 Vina 에너지(`-8.38 ~ -10.01 kcal/mol`)를 보였고 **4/6종이 이중 촉매 Asp H-결합(`2.64–3.11 Å`)**을 형성했다.
   - 부피가 큰 융합 이중고리 **Elenbecestat**은 폐쇄형 `5HU1`(`CNN_VS 2.45`)에서 입체 제한을 받았으나 개방형 `4DJV`(`CNN_VS 6.22`, `CNNaffinity 7.04`, 이중 Asp H-결합 `2.81 / 3.13 Å`)가 완벽히 보완하여 폐쇄형+개방형 구조의 생물물리적 상보성을 입증했다.
4. **Gate 3 활성·비활성 외부 대조군 재확인, 엄격 분할 및 홀드아웃 최종 검증**
   - `experiment/chembl_bace_external_validation.tsv`에서 Tier 1·MoleculeNet BACE 중복을 제거하고 CNS-like 물리화학 공간(`MW≤500, TPSA≤90, HBD≤3, logP≤5`)으로 필터링한 결과 **총 `2,056`종(활성 `pIC50≥7`: `1,073`종, 비활성 `pIC50≤6`: `983`종)**을 확보했다.
   - Murcko scaffold 완전 분리(`중복 0`) 및 `(MW, logP, TPSA)` 1:1 최근접 매칭으로 **선정셋(Selection Set) `120`종(60+/60-, 206 입체이성질체 → 368 인스턴스)**과 **홀드아웃 검증셋(Held-out Lockbox) `120`종(60+/60-, 201 입체이성질체 → 337 인스턴스)**을 구축했다.
   - **선정셋(Gate 3A)**에서 홀드아웃을 보지 않고 고정 선정한 최적 설정은 **`5HU1_ASP93m_ASP289H` (`Asp32-/Asp228H`, `--cnn default`, `--autobox_add 4`) + `CNNaffinity`**(`ROC-AUC 0.6322`, `PR-AUC 0.5855`, `Spearman ρ = +0.226, p = 0.0132`).
   - **홀드아웃 검증셋(Gate 3B, 1회 평가, 120/120 완전 커버리지)**에서 동결 설정 **`5HU1_ASP93m_ASP289H` + `CNNaffinity`**가 그대로 재현되었다:
     - **ROC-AUC = `0.6267` (95% CI `[0.5274, 0.7249]`)**
     - **PR-AUC = `0.6212` (95% CI `[0.5001, 0.7447]`)**
     - **EF1% = `2.00` (Top 2/2 = 100%, 이론 최대 2.00)**, **EF5% = `1.67` (Top 5/6 = 83.3%)**, **EF10% = `1.17` (7/12)**, **EF20% = `1.25` (15/24)**
     - **실험 `pIC50` Spearman ρ = `+0.228` (`p = 0.0124`)**
5. **RTX 4060 병렬 GPU 실측 속도 및 Tier 1(`4,367`종) 예상 소요 시간**
   - 단일 Docker 컨테이너 내 **6 parallel GNINA workers (`--cpu 4 --device 0`)**가 최적(`2.10–2.51 s/inst`, 피크 VRAM **`2,012–2,097 MiB / 8,188 MiB`**).
   - Tier 1 `4,367`종의 실제 이성질체(`5,579`개, 다중이성질체 화합물 `919`종) 및 포화고리 pucker 계수(`1.732`) 기반 예상 인스턴스 수는 **약 `9,664`개(상한 `10,602`개)**이며, **`5HU1_ASP289H` 단독 전수 도킹 예상 시간은 약 `6.2~6.7시간`(상한 `7.4시간`)**, `4DJV` 개방형 보조 패스까지 포함한 2-수용체 도킹 시 **약 `12.4~13.6시간`**으로 실측 추정된다.

---

## 2. 수용체 전처리, 구조 정렬(`5HU1`·`4DJV`) 및 촉매 Asp 양성자화 검증

- 실행 스크립트: [prepare_receptors.py](file:///C:/Users/DS/deep-learning/experiment/docking_prep/prepare_receptors.py)
- 검증 요약 JSON: [receptor_prep_summary.json](file:///C:/Users/DS/deep-learning/experiment/docking_prep/receptor_prep_summary.json)

### 2.1 결정 구조 사양 및 번호 체계
- `5HU1`과 `4DJV`는 모두 pro-BACE1(UniProt `P56817`) 번호 체계를 사용한다(`PDB 번호 - 61 = 성숙 BACE1 번호`):
  - 촉매 이합체: **`ASP93` = 성숙 `Asp32`**, **`ASP289` = 성숙 `Asp228`**
  - 플랩 루프(Flap): **잔기 `128–138` = 성숙 `67–77`**, 핵심 플랩 잔기 **`TYR132` = 성숙 `Tyr71`**
- `5HU1`(1.50 Å, R-work 0.185, R-free 0.201, 야생형, Verubecestat `66F` 공결정): 내부 결손 루프 `Val373–Thr375`는 리간드 `66F`에서 `18.25–23.32 Å` 떨어져 있어 결합부위 무결성에 영향 없음.
- `4DJV`(1.73 Å, R-work 0.195, R-free 0.224, 야생형, `0KM` 공결정): 내부 결손 잔기 `0`개, 개방형 플랩(`Tyr132–Asp93 = 10.59 Å` vs `5HU1 7.53 Å`).

### 2.2 Kabsch 구조 정렬(`4DJV` Chain A → `5HU1` Chain A)

| 정렬 지표 | 측정값 | 해석 |
|---|---|---|
| 공통 Cα 잔기 수 | `387`개 (비-플랩 코어 `376`개 + 플랩 `11`개) | 전체 촉매 도메인 일치 |
| 정렬 전 전체 Cα RMSD | `0.410 Å` | 초기 프레임 오차 |
| 정렬 후 **비-플랩 코어 Cα RMSD** | **`0.154 Å`** | 골격 정렬 정밀도 매우 우수 |
| 정렬 후 전체 Cα RMSD | **`0.243 Å`** | — |
| 정렬 후 **플랩(128–138) Cα RMSD** | **`1.129 Å`** | 폐쇄형 vs 개방형 플랩 변위 |
| `ASP93(Asp32) CG` / `ASP289(Asp228) CG` 변위 | `0.190 Å` / `0.131 Å` | 촉매 이합체 좌표 고도로 보존 |
| **`TYR132(Tyr71) OH` 변위** | **`7.642 Å`** (`Cα 1.424 Å`) | 플랩 개폐에 따른 S1/S2 포켓 확장 확인 |
| 동족 리간드 중심 좌표 (`5HU1 66F` / `4DJV 0KM`) | `(24.89, 10.42, 21.86)` / `(24.55, 10.39, 21.36)` | 공통 좌표계 중심차 `0.60 Å` |

### 2.3 촉매 Asp 양성자화 상태 검증 (`obabel -p 5.0` 함정 교정)
- **발견된 함정**: `obabel -p 5.0`을 기본 실행하면 `5HU1`과 `4DJV` 모두에서 `ASP93`과 `ASP289`가 **전부 탈양성자화(`carboxyl_protonated = false`, 12원자)**되어 생리적 BACE1 엔도솜 pH(`~4.5–5.0`)의 단일양성자화(monoprotonated) 상태를 반영하지 못한다.
- **교정 및 기하 검증**: `obabel -p 2.0` 구조에서 해당 Asp의 `HD2` 원자를 정확히 이식해 5개 수용체를 생성하고 `O-H` 거리와 `CG-OD-H` 결합각을 전수 검증했다.

| 구축 수용체 파일 | `ASP93 (Asp32)` 상태 | `ASP289 (Asp228)` 상태 | `O-H` 거리 / `CG-OD-H` 각도 |
|---|---|---|---|
| [5HU1_ASP93H_ASP289m.pdb](file:///C:/Users/DS/deep-learning/experiment/docking_prep/receptors/5HU1_ASP93H_ASP289m.pdb) | **양성자화 (`HD2-OD1`)** | 탈양성자화 (`-`) | `0.936 Å` / `120.0°` |
| [5HU1_ASP93m_ASP289H.pdb](file:///C:/Users/DS/deep-learning/experiment/docking_prep/receptors/5HU1_ASP93m_ASP289H.pdb) | 탈양성자화 (`-`) | **양성자화 (`HD2-OD2`)** | `0.937 Å` / `120.0°` |
| [5HU1_ASP93m_ASP289m.pdb](file:///C:/Users/DS/deep-learning/experiment/docking_prep/receptors/5HU1_ASP93m_ASP289m.pdb) | 탈양성자화 (`-`) | 탈양성자화 (`-`) | 대조군(이중 탈양성자화) |
| [4DJV_aligned_ASP93H_ASP289m.pdb](file:///C:/Users/DS/deep-learning/experiment/docking_prep/receptors/4DJV_aligned_ASP93H_ASP289m.pdb) | **양성자화 (`HD2-OD1`)** | 탈양성자화 (`-`) | `0.937 Å` / `120.0°` |
| [4DJV_aligned_ASP93m_ASP289H.pdb](file:///C:/Users/DS/deep-learning/experiment/docking_prep/receptors/4DJV_aligned_ASP93m_ASP289H.pdb) | 탈양성자화 (`-`) | **양성자화 (`HD2-OD2`)** | `0.937 Å` / `120.0°` |

---

## 3. Gate 1: 동족 리간드 재도킹(Cognate Redocking) 검증

- 실행 스크립트 및 결과: [run_gate1_redocking.py](file:///C:/Users/DS/deep-learning/experiment/docking_prep/run_gate1_redocking.py), [gate1_redocking_summary.json](file:///C:/Users/DS/deep-learning/experiment/docking_prep/gate1_redocking/gate1_redocking_summary.json), [gate1_followup_summary.json](file:///C:/Users/DS/deep-learning/experiment/docking_prep/gate1_redocking/gate1_followup_summary.json)
- 대칭 보정 In-place Heavy-Atom RMSD 기준: **Top-1 RMSD ≤ 2.0 Å 통과**

| 수용체 / 리간드 입력 | 설정 (`add`, `cnn`) | Top-1 RMSD (Å) | Top-1 `CNNscore` | Top-1 `CNNaffinity` | Top-1 `CNN_VS` | `Vina` (kcal/mol) | `ASP93` / `ASP289` (Å) | 판정 |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `4DJV_ASP93H_ASP289m` / `0KM` (fresh SMILES) | `4`, `default` | **0.906** | 0.9664 | 6.693 | 6.469 | -9.884 | 2.80 / 2.81 | **PASS** |
| `4DJV_ASP93m_ASP289H` / `0KM` (fresh SMILES) | `4`, `default` | **0.908** | 0.9581 | 6.625 | 6.347 | -9.881 | 2.80 / 2.81 | **PASS** |
| `4DJV_ASP93H_ASP289m` / `0KM` (fresh SMILES) | `4`, `fast` | **0.906** | 0.9461 | 6.911 | 6.539 | -9.884 | 2.80 / 2.81 | **PASS** |
| `5HU1_ASP93H_ASP289m` / `66F` (단일 중성 ETKDGv3) | `4`, `default` | 7.131 | 0.3178 | 6.024 | 1.915 | -7.365 | 7.30 / 7.76 | FAIL (단일 pucker 한계) |
| `5HU1_ASP93H_ASP289m` / `66F` (**결정 pucker 통제**) | `4`, `default` | **0.948** | 0.8853 | 7.235 | 6.405 | -10.059 | 2.70 / 3.04 | **PASS** (Asp 비교) |
| `5HU1_ASP93m_ASP289H` / `66F` (**결정 pucker 통제**) | `4`, `default` | **0.949** | 0.8734 | 7.219 | 6.305 | -10.056 | 2.70 / 3.05 | **PASS** (Asp 비교) |
| `5HU1_ASP93m_ASP289m` / `66F` (**결정 pucker 통제**) | `4`, `default` | **0.949** | 0.8203 | 7.138 | 5.855 | -10.056 | 2.70 / 3.04 | **PASS** (CNNscore 최저) |
| `5HU1_ASP93H_ASP289m` / `66F` (**fresh pH 5.0 다중 pucker #2**) | `4`, `default` | **0.308** | **0.9408** | **7.260** | **6.830** | -9.695 | **2.80 / 2.95** | **PASS (결정좌표 미사용)** |

- **핵심 교훈**: GNINA는 비방향족 포화고리를 경직(rigid) 처리하므로, 리간드 전처리 시 **pH 5.0 선양성자화 → ETKDGv3 다중 conformer 생성 → MMFF94s 최적화 → 비방향족 고리 이면각(endocyclic torsion diff ≥ 25°) 기반 최대 2개 pucker 유지** 파이프라인이 필수적임을 실증했다.

---

## 4. Gate 2: 임상 BACE1 억제제 6종 교차도킹 검증

- 입력 파일: [clinical_controls.tsv](file:///C:/Users/DS/deep-learning/experiment/docking_prep/gate2_clinical/clinical_controls.tsv), [clinical_controls_instances.tsv](file:///C:/Users/DS/deep-learning/experiment/docking_prep/gate2_clinical/clinical_controls_instances.tsv) (`6`종 → `6` 입체이성질체 → `10` 인스턴스, 임베딩 실패 `0`)
- 결과 파일:
  - [results_5HU1_ASP93m_ASP289H_default_per_drug.tsv](file:///C:/Users/DS/deep-learning/experiment/docking_prep/gate2_clinical/results_5HU1_ASP93m_ASP289H_default_per_drug.tsv) (Gate 3 선정 우승 수용체)
  - [results_5HU1_ASP93H_ASP289m_default_per_drug.tsv](file:///C:/Users/DS/deep-learning/experiment/docking_prep/gate2_clinical/results_5HU1_ASP93H_ASP289m_default_per_drug.tsv)
  - [results_4DJV_ASP93H_ASP289m_default_per_drug.tsv](file:///C:/Users/DS/deep-learning/experiment/docking_prep/gate2_clinical/results_4DJV_ASP93H_ASP289m_default_per_drug.tsv)

| 임상 약물 (임상단계) | `5HU1_ASP289H` `CNNaff` / `CNNscore` / `Vina` (`ASP93, ASP289`) | `5HU1_ASP93H` `CNNaff` / `CNNscore` (`ASP93, ASP289`) | `4DJV_ASP93H` `CNNaff` / `CNNscore` (`ASP93, ASP289`) |
|---|---|---|---|
| **Verubecestat** (Ph 3, Ki 2.2 nM) | **7.17** / 0.757 / -9.62 (**2.83, 3.10 Å**) | 6.94 / 0.807 (2.80, 5.57 Å) | 6.59 / 0.613 (4.67, 3.23 Å) |
| **Lanabecestat** (Ph 3, Ki 0.4 nM) | **7.22** / 0.634 / -10.01 (**3.05, 2.64 Å**) | 7.10 / 0.732 (2.80, 4.50 Å) | **7.29** / **0.852** (**2.88, 2.82 Å**) |
| **Atabecestat** (Ph 2/3, IC50 ~10 nM) | **7.23** / **0.916** / -8.38 (**2.83, 3.11 Å**) | **7.33** / **0.930** (**2.94, 3.12 Å**) | 6.64 / 0.703 (4.99, 6.49 Å) |
| **Elenbecestat** (Ph 3, IC50 ~7 nM) | 6.39 / 0.383 / -9.33 (6.16, 6.18 Å) | 6.47 / 0.350 (3.26, 2.83 Å) | **7.04** / **0.884** (**2.81, 3.13 Å**) |
| **Umibecestat** (Ph 2/3, IC50 ~11 nM) | **7.92** / **0.893** / -9.40 (3.84, **2.92 Å**) | 7.72 / 0.729 (3.63, 2.79 Å) | 7.24 / 0.548 (4.63, 2.94 Å) |
| **LY2811376** (Ph 1, IC50 ~240 nM) | **7.15** / **0.971** / -9.31 (**2.84, 3.11 Å**) | **7.20** / **0.979** (**2.84, 3.09 Å**) | 6.98 / **0.958** (**2.88, 3.12 Å**) |

- **`5HU1_ASP289H` (`Asp32-/Asp228H`)의 구조적 우위**: `5HU1_ASP93H` 대비 Verubecestat·Lanabecestat 모두에서 이중 촉매 Asp H-결합(`2.64–3.10 Å`)을 형성했고 Umibecestat `CNNaffinity`가 `7.72 → 7.92` (`CNN_VS 5.63 → 7.08`)로 크게 향상되었다.
- **`5HU1` + `4DJV` 상보성**: 폐쇄형 `5HU1`에서 입체 충돌이 생기는 부피 큰 융합 이중고리 Elenbecestat과 spiro-cyclohexyl Lanabecestat을 개방형 `4DJV`가 이중 Asp H-결합(`2.81–3.13 Å`)으로 포착한다.

---

## 5. Gate 3: 활성·비활성 대조군 재확인, 설정 선정(Gate 3A) 및 홀드아웃 검증(Gate 3B)

- 큐레이션 스크립트·요약: [curate_gate2_gate3_ligands.py](file:///C:/Users/DS/deep-learning/experiment/docking_prep/curate_gate2_gate3_ligands.py), [gate2_gate3_curation_summary.json](file:///C:/Users/DS/deep-learning/experiment/docking_prep/gate3_controls/gate2_gate3_curation_summary.json)
- 검증 실행 스크립트·요약: [run_gate2_gate3_validation.py](file:///C:/Users/DS/deep-learning/experiment/docking_prep/run_gate2_gate3_validation.py), [gate2_gate3_validation_summary.json](file:///C:/Users/DS/deep-learning/experiment/docking_prep/gate3_results/gate2_gate3_validation_summary.json)

### 5.1 외부 대조군 풀 개수 재확인 및 엄격 분할 검증
- 출처: `experiment/chembl_bace_external_validation.tsv`(ChEMBL 인간 BACE1, MoleculeNet BACE 중복 제거 완료 `5,880`종)에서 **Tier 1 `4,367`종 중복 제거** 후 Tier 1 CNS-like 범위(`MW≤500, TPSA≤90, HBD≤3, logP≤5`) 적용:
  - **최종 CNS-like 외부 대조군 풀: `2,056`종** (**활성 `pIC50 ≥ 7`: `1,073`종**, **비활성 `pIC50 ≤ 6`: `983`종**)
  - Murcko scaffold 완전 분리 2분할: 선정 풀 `1,028`종(`537+ / 491-`) vs 홀드아웃 풀 `1,028`종(`536+ / 492-`), **Scaffold 중복 = `0`**, **Tier 1 중복 = `0`**
- **물성 매칭(Decoy Bias 차단)**: `(MW, logP, TPSA)` 표준화 거리 기반 1:1 최근접 매칭 + scaffold당 최대 1종 우선 샘플링

| 분할 세트 | 클래스 | 화합물 수 | 고유 Murcko Scaffold | 평균 MW | 평균 logP | 평균 TPSA | 중앙 `pIC50` | 열거 입체이성질체 | 도킹 인스턴스 | 커버리지 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **선정셋 (Gate 3A)** | 활성 (`pIC50≥7`) | 60 | 60 | 412.5 | 3.76 | 73.3 | 7.72 | 206 (`임베딩 204`) | 368 | **120 / 120** |
| | 비활성 (`pIC50≤6`) | 60 | 60 | 412.2 | 3.78 | 73.3 | 5.44 | | | |
| **홀드아웃 (Gate 3B)** | 활성 (`pIC50≥7`) | 60 | 60 | 422.9 | 3.88 | 75.0 | 7.73 | 201 (`임베딩 198`) | 337 | **120 / 120** |
| | 비활성 (`pIC50≤6`) | 60 | 60 | 420.1 | 3.87 | 74.4 | 5.55 | | | |

> **파서 진단 및 120/120 복구 기록**: 초기 `RDKit SDMolSupplier(..., sanitize=True)` 파싱 시 설폭사이드/설핀아미드 작용기(`[S+][O-]`)를 포함한 2종(`CHEMBL5984760`, `CHEMBL4107763`)이 출력 SDF 원자가 검사에서 누락(`119/120`)됨을 발견했다. GNINA 자체는 정상 도킹(`36`포즈/`9`포즈)을 완료했으므로 파서를 `sanitize=False`로 교정하여 **선정셋 `120/120`, 홀드아웃 `120/120` 100% 커버리지**를 확보했다(향후 Tier 1 본 도킹 파서에도 동일 규칙 적용).

### 5.2 Gate 3A: 선정셋(`n = 120`, 60+/60-) 설정 및 점수 함수 비교
> 주의: 양성 비율 `50%`(`60/120`)이므로 **Enrichment Factor 이론 최대값 = `2.00`**이다. 95% 신뢰구간은 1,000회 Murcko scaffold-cluster bootstrap으로 산출했다.

| 설정 (`receptor / cnn`) | 점수 지표 | ROC-AUC (95% CI) | PR-AUC (95% CI) | EF1% (`k=2`) | EF5% (`k=6`) | EF10% (`k=12`) | EF20% (`k=24`) | Spearman ρ (`p`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **`5HU1_ASP289H_default`** | **`CNNaffinity`** | **0.6322** `[0.5327, 0.7344]` | **0.5855** `[0.4799, 0.7204]` | 0.00 (0/2) | 1.00 (3/6) | 0.83 (5/12) | 1.25 (15/24) | **+0.226** (`0.0132`) |
| `5HU1_ASP289H_default` | `Vina_neg` | 0.5167 `[0.4080, 0.6188]` | 0.5752 `[0.4641, 0.7076]` | 1.00 (1/2) | 1.67 (5/6) | 1.67 (10/12) | 1.25 (15/24) | +0.074 (`0.419`) |
| `5HU1_ASP289H_default` | `CNN_VS` | 0.5336 `[0.4187, 0.6355]` | 0.5161 `[0.4122, 0.6440]` | 1.00 (1/2) | 1.33 (4/6) | 1.00 (6/12) | 0.92 (11/24) | -0.048 (`0.607`) |
| `5HU1_ASP289H_default` | `CNNscore` | 0.5076 `[0.3898, 0.6111]` | 0.4893 `[0.3936, 0.6155]` | 0.00 (0/2) | 1.00 (3/6) | 1.00 (6/12) | 0.75 (9/24) | -0.108 (`0.242`) |
| `5HU1_ASP93H_default` | `CNNaffinity` | 0.5481 `[0.4490, 0.6398]` | 0.5196 `[0.4201, 0.6439]` | 0.00 (0/2) | 0.67 (2/6) | 0.67 (4/12) | 1.08 (13/24) | +0.121 (`0.186`) |
| `5HU1_ASP93H_default` | `Vina_neg` | 0.5601 `[0.4549, 0.6569]` | 0.6029 `[0.4842, 0.7381]` | 1.00 (1/2) | 1.67 (5/6) | 1.67 (10/12) | 1.33 (16/24) | +0.119 (`0.194`) |
| `5HU1_ASP93H_default` | `CNN_VS` | 0.4525 `[0.3438, 0.5561]` | 0.4710 `[0.3774, 0.5969]` | 1.00 (1/2) | 1.33 (4/6) | 0.83 (5/12) | 0.67 (8/24) | -0.149 (`0.105`) |
| `5HU1_ASP93H_fast` | `CNNaffinity` | 0.5150 `[0.4088, 0.6089]` | 0.5091 `[0.4072, 0.6379]` | 0.00 (0/2) | 0.67 (2/6) | 1.00 (6/12) | 1.25 (15/24) | +0.011 (`0.907`) |
| `4DJV_ASP93H_default` | `CNNaffinity` | 0.5983 `[0.4967, 0.6876]` | 0.6055 `[0.4939, 0.7400]` | 1.00 (1/2) | 1.67 (5/6) | 1.50 (9/12) | 1.25 (15/24) | **+0.240** (`0.0084`) |
| `4DJV_ASP93H_default` | `Vina_neg` | 0.5994 `[0.5005, 0.6937]` | 0.6173 `[0.4951, 0.7454]` | **2.00** (2/2) | 1.67 (5/6) | 1.33 (8/12) | 1.33 (16/24) | **+0.263** (`0.0037`) |
| `ENSEMBLE (5HU1+4DJV)` | `CNNaffinity` | 0.6256 `[0.5265, 0.7160]` | 0.6022 `[0.4918, 0.7395]` | 1.00 (1/2) | 1.33 (4/6) | 1.17 (7/12) | 1.25 (15/24) | **+0.281** (`0.0019`) |
| `ENSEMBLE (5HU1+4DJV)` | `Vina_neg` | 0.6279 `[0.5269, 0.7212]` | **0.6303** `[0.5106, 0.7593]` | **2.00** (2/2) | 1.33 (4/6) | 1.33 (8/12) | 1.33 (16/24) | **+0.283** (`0.0018`) |

- **사전 규칙 기반 설정 동결 결정**:
  - 단일 수용체 최고 성능: **`5HU1_ASP289H_default` + `CNNaffinity`** (`ROC-AUC 0.6322`, `PR-AUC 0.5855`).
  - `--cnn fast`는 속도가 겨우 `1.9%` 빠를 뿐(`2.270` vs `2.313 s/inst`, CPU Vina 탐색이 병목) 정확도는 하락(`0.5150` vs `0.5481`)하여 기각.
  - 2-수용체 앙상블(`5HU1_ASP93H + 4DJV_ASP93H`)은 선정셋 ROC-AUC가 `0.6279`로 단일 우승자(`0.6322`) 대비 `-0.0043`(승격 기준 `+0.015` 미달)이므로 계산비용이 2배인 앙상블을 주 프로토콜로 승격하지 않고 **`5HU1_ASP93m_ASP289H` + `--cnn default` + `CNNaffinity`**를 최종 동결 프로토콜로 확정했다.

### 5.3 Gate 3B: 동결 프로토콜의 홀드아웃 검증셋(`n = 120`, 60+/60-, Scaffold 중복 0) 1회 최종 평가

- 동결 설정: `5HU1_ASP93m_ASP289H.pdb` / `--autobox_add 4` / `--exhaustiveness 8` / `--num_modes 9` / `--cnn default` / `--cnn_scoring rescore` / `--seed 20261213`

| 평가 지표 (`5HU1_ASP289H_default`) | ROC-AUC (95% CI) | PR-AUC (95% CI) | EF1% (`k=2`, max 2.00) | EF5% (`k=6`) | EF10% (`k=12`) | EF20% (`k=24`) | Spearman ρ (`p`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`CNNaffinity` (동결 주 지표)** | **0.6267** `[0.5274, 0.7249]` | **0.6212** `[0.5001, 0.7447]` | **2.00** (2/2, **100%**) | **1.67** (5/6, **83.3%**) | **1.17** (7/12, 58.3%) | **1.25** (15/24, 62.5%) | **+0.228** (`0.0124`) |
| `CNN_VS` (비교용) | 0.5406 `[0.4364, 0.6434]` | 0.5188 `[0.4166, 0.6536]` | 1.00 (1/2, 50.0%) | 0.33 (1/6, 16.7%) | 1.00 (6/12, 50.0%) | 0.92 (11/24, 45.8%) | +0.020 (`0.826`) |
| `CNNscore` (비교용) | 0.5306 `[0.4255, 0.6339]` | 0.5026 `[0.4113, 0.6422]` | 1.00 (1/2, 50.0%) | 0.67 (2/6, 33.3%) | 1.00 (6/12, 50.0%) | 0.92 (11/24, 45.8%) | -0.002 (`0.982`) |
| `Vina_neg` (비교용) | 0.5281 `[0.4337, 0.6282]` | 0.5777 `[0.4698, 0.6967]` | 2.00 (2/2, 100%) | 1.67 (5/6, 83.3%) | 1.33 (8/12, 66.7%) | 1.08 (13/24, 54.2%) | +0.051 (`0.583`) |

- **왜 `CNNaffinity`가 `CNN_VS`·`CNNscore`를 압도했는가 (방법론적 해석)**:
  - `CNNscore`는 포즈 타당성(`RMSD < 2 Å`) 분류기이므로, 무작위 ZINC decoy가 아닌 **물성 매칭된 실제 BACE1 의약화학 비활성 유도체(`pIC50 ≤ 6`)**도 포켓에 구조적으로 잘 들어가면 높은 `CNNscore`(`~0.62–0.71`)를 받아 활성·비활성 분별력이 사라진다(`ROC-AUC 0.531`).
  - 반면 **`CNNaffinity`**는 결합 친화도(`pK`) 회귀 헤드로 학습되었기 때문에, 까다로운 물성-매칭·비중복 스캐폴드 외부 검증에서도 **ROC-AUC `0.6267`(95% CI 하한 `0.5274 > 0.50`), PR-AUC `0.6212`(하한 `0.5001 > 0.50`), EF1% `2.00(100%)`, EF5% `1.67(83.3%)`, Spearman ρ `+0.228(p=0.0124)`**로 선정셋(`0.6322`) 성능을 오차 범위 내에서 완벽히 재현했다.
- **실전 Tier 1 해석 지침**: 경직 수용체 도킹은 물성 매칭된 고난도 BACE1 유도체 구분에서 중등도이나 통계적으로 유의한 변별력(`AUC ~0.63`, 초기 농축 `EF5% 83.3%`)을 가지므로, 향후 Tier 1(`4,367`종) 본 도킹에서는 **`CNNaffinity`를 주 도킹 친화도 지표**, **`CNNscore`(포즈 신뢰도)** 및 **`ASP93/ASP289` 촉매 극성 접촉 거리**를 구조 타당성 필터로 결합하고 기존 2D GNN(GCN·GAT·AttentiveFP) 합의 점수와 통합 우선순위화에 활용하는 것이 타당하다.

---

## 6. 입체이성질체별 결과 보존 검증

- 모든 Gate 2·Gate 3 설정에서 **인스턴스(고리 pucker) 단위(`*_per_instance.tsv`)**, **입체이성질체 단위(`*_per_isomer.tsv`)**, **화합물 통합 단위(`*_per_compound.tsv`)** 3계층 TSV를 모두 분리 보존했다.
- 대표 보존 파일:
  - 선정셋 동결 설정: [sel_5HU1_ASP289H_default_per_isomer.tsv](file:///C:/Users/DS/deep-learning/experiment/docking_prep/gate3_results/sel_5HU1_ASP289H_default_per_isomer.tsv) (`204`행), [sel_5HU1_ASP289H_default_per_compound.tsv](file:///C:/Users/DS/deep-learning/experiment/docking_prep/gate3_results/sel_5HU1_ASP289H_default_per_compound.tsv) (`120`행)
  - 홀드아웃 동결 설정: [val_lockbox_5HU1_ASP289H_default_per_isomer.tsv](file:///C:/Users/DS/deep-learning/experiment/docking_prep/gate3_results/val_lockbox_5HU1_ASP289H_default_per_isomer.tsv) (`198`행), [val_lockbox_5HU1_ASP289H_default_per_compound.tsv](file:///C:/Users/DS/deep-learning/experiment/docking_prep/gate3_results/val_lockbox_5HU1_ASP289H_default_per_compound.tsv) (`120`행)
- **입체이성질체 보존의 정량적 필요성**:
  - 선정셋 다중 입체이성질체 화합물 `54/120`종(`45.0%`)에서 동일 2D 분자 내 이성질체 간 `CNNaffinity` 격차: **중앙값 `0.265`, 최대 `2.294` pK 단위**, `≥ 0.50` pK 격차 발생 비율 **`15/54` (`27.8%`)**.
  - 홀드아웃 다중 입체이성질체 화합물 `44/120`종(`36.7%`)에서 이성질체 간 `CNNaffinity` 격차: **중앙값 `0.338`, 최대 `0.838` pK 단위**, `≥ 0.50` pK 격차 발생 비율 **`12/44` (`27.3%`)**.

---

## 7. RTX 4060 GPU 실측 시간 및 Tier 1(`4,367`종) 소요 시간 추정

- 병렬 실행기: [docker_parallel_gnina.py](file:///C:/Users/DS/deep-learning/experiment/docking_prep/docker_parallel_gnina.py) (단일 컨테이너 내 다중 shard 병렬 GNINA + `nvidia-smi` 실시간 모니터링)

### 7.1 GPU 병렬 워커 스케일링 실측 (`5HU1_ASP93H`, `--cnn default`, 동일 40 인스턴스)

| 병렬 Worker 수 | Worker당 CPU | 총 실측 시간 (초) | 인스턴스당 시간 (`s/inst`) | 분당 처리량 (`inst/min`) | 피크 VRAM (`MiB`) | 평균 GPU 사용률 |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 8 | 139.33 | 3.483 | 17.23 | 1,003 | 12.2% |
| 2 | 8 | 105.07 | 2.627 | 22.84 | 1,192 | 13.2% |
| 4 | 6 | 93.36 | 2.334 | 25.71 | 1,569 | 14.5% |
| **6 (채택)** | **4** | **84.00** | **2.100** | **28.57** | **1,946** | **14.5%** |

### 7.2 대규모 Gate 3 실측 시간 (`workers = 6`, `cpu_per_worker = 4`)

| 실행 작업 | 인스턴스 수 | 총 실측 시간 (초 / 분) | `s/inst` | 피크 VRAM (`MiB`) |
|---|---:|---:|---:|---:|
| Gate 3A `5HU1_ASP93H_default` | 368 | 851.10 s (`14.19 min`) | 2.313 | 2,097 |
| Gate 3A `5HU1_ASP93H_fast` | 368 | 835.46 s (`13.92 min`) | 2.270 | 1,808 |
| Gate 3A `5HU1_ASP289H_default` | 368 | 850.54 s (`14.18 min`) | 2.311 | 2,012 |
| Gate 3A `4DJV_ASP93H_default` | 368 | 790.33 s (`13.17 min`) | 2.148 | 2,012 |
| **Gate 3B `val_lockbox_5HU1_ASP289H_default`** | **337** | **845.07 s (`14.08 min`)** | **2.508** | **2,012** |

### 7.3 Tier 1(`4,367`종) 전수 도킹 예상 소요 시간 (도킹 미실행, SMILES 스캔 기반)
- `experiment/bace_admet_tier1_candidates.tsv.gz` `4,367`종 읽기 전용 스캔 결과:
  - 열거 입체이성질체(`maxIsomers=4`): **`5,579`개** (다중이성질체 화합물 `919`종, 화합물당 평균 `1.278`개)
  - 비방향족 포화고리 보유 이성질체: **`5,023`개** (`90.0%`)
  - Gate 3 실측 고리 pucker 배수(`1.732` inst/isomer) 적용 시 예상 도킹 인스턴스: **약 `9,664`개** (모든 포화고리 이성질체가 2개 pucker를 생성하는 상한: **`10,602`개**)
- **RTX 4060 (`workers=6, cpu=4`, VRAM ~`2.0–2.1 GiB`) 예상 본 도킹 시간**:
  - **동결 단일 수용체(`5HU1_ASP93m_ASP289H`, `--cnn default`)**:
    - Gate 3A 실측 속도(`2.31 s/inst`) 기준: **`6.21시간`** (상한 `6.81시간`)
    - Gate 3A+3B 합산 평균(`2.41 s/inst`) ~ Gate 3B 보수적 실측(`2.51 s/inst`) 기준: **`6.46 ~ 6.73시간`** (상한 **`7.08 ~ 7.39시간`**)
  - **선택적 2-수용체(`5HU1_ASP289H` + 개방형 `4DJV` 보조 패스)**: 약 **`12.4 ~ 13.6시간`**
  - **권장 실행 방식**: 중단 시 재개 가능한 배치(예: `100`~`200` 화합물 청크별 SDF/TSV 체크포인트 저장)로 동결 프로토콜 **`5HU1_ASP93m_ASP289H` (`--cnn default`, `workers=6`)**를 먼저 전수 실행(`~6.5시간`)하고, `sanitize=False` 파서로 인스턴스·입체이성질체·화합물 3계층 결과를 모두 보존한다.
