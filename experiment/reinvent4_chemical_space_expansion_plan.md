# REINVENT4 기반 인간 BACE1 억제제 화학 공간 확장(De Novo / Scaffold Hopping) 수행 계획서

- **작성일**: 2026-12-14
- **목적**: 기말과제 추가 점수 항목인 **화학 공간 확장(Chemical Space Expansion)**을 위해 기존 ChEMBL 37 탐색으로 확정한 최종 후보 **185종**(`Tier C1 43` + `Tier C2 142`)을 시드로 활용하여, **ChEMBL에 존재하지 않는 신규(novel) BACE1 억제제 후보 구조**를 생성하고 기존 후보와 **100% 동일한 평가 기준(BACE1 GNN · ADMET-AI · GNINA 2-상태 도킹)**으로 검증하는 실행 계획 수립.
- **실행 상태**: **계획 수립 완료 (실제 생성·모델 다운로드·환경 변경 미실행, 기존 연구 산출물 100% 무변경 보존)**.

---

## 1. 로컬 하드웨어 · 가상환경 · 기존 자원 실사 결과

계획 수립 전 로컬 시스템 및 기존 파일 구조를 읽기 전용으로 점검한 결과, 다음의 핵심 기술 제약과 즉시 활용 가능한 자원을 확인하였다.

### 1.1 하드웨어 및 디스크 자원
- **GPU**: NVIDIA GeForce RTX 4060 (**VRAM `8,188 MiB`**, 현재 가용 `~7,023 MiB`, 드라이버 `610.88`)
- **디스크 여유 공간**: C 드라이브 **`149.7 GB`** (`160.7 GB` bytes) — 모델/도킹 포즈/체크포인트 저장 충분
- **Docker / WSL2**: `docker-desktop` (WSL2) 및 `gnina/gnina:v1.3.3` 기존 검증 완료

### 1.2 가상환경 및 소스코드 현황 (**중요 기술 발견 2건**)

| 가상환경 | Python | PyTorch / CUDA | 핵심 패키지 | 현황 및 조치 계획 |
|---|---|---|---|---|
| `reinvent4-env` (기존) | 3.12.10 | **`2.12.0+cpu` (`CUDA: False`)** | `REINVENT 4.8.24`, RDKit `2026.09.1` | **보존(무변경)** — CPU 전용 상태 확인 |
| `bace-env` (기존) | 3.12.10 | `2.3.0+cpu` (`CUDA: False`) | `DGL 2.2.1`, `dgllife 0.3.2`, RDKit `2026.09.2` | **보존(무변경)** — BACE1 3-GNN 추론 전용 |
| `admet-gpu-env` (기존) | 3.12.10 | **`2.14.1+cu130` (`CUDA: True`)** | `admet_ai`, RDKit `2026.09.2` | **보존(무변경)** — ADMET-AI GPU 추론 (`~631 mol/s`) |
| **`reinvent4-gpu-env` (신규 구축 권장)** | **3.12.10** | **PyTorch CUDA 12.6/12.8 (`CUDA: True`)** | `reinvent4-source` (`4.8.24`) editable/wheel 설치 | **신규 분리 환경**으로 RTX 4060 가속 확보 |

> [!IMPORTANT]
> **로컬 소스코드 실사에서 확인된 2가지 필수 주의사항**:
> 1. **`.prior` 사전학습 가중치 미설치**: `reinvent4-source` 저장소(v4.8.24)는 로컬에 클론되어 있으나 `*.prior` 파일은 아직 다운로드되지 않았다(`REINVENT4/` 폴더 비어 있음). 공식 Zenodo DOI **`10.5281/zenodo.15641296`**(`reinvent4-source/README.md` 명시)에서 사전 다운로드 및 SHA-256 검증이 필요하다.
> 2. **REINVENT 4.8.24 내장 `REST` 컴포넌트 업스트림 버그 확인**: [comp_generic_rest.py](file:///C:/Users/DS/deep-learning/reinvent4-source/reinvent_plugins/components/comp_generic_rest.py#L62-L70)의 `zip(smilies_list, ...)`에 미정의 변수(`smilies_list`) 및 언패킹 개수 불일치(7→6) 버그가 존재한다. 따라서 내장 `REST` 대신 정상 동작이 검증된 **`ExternalProcess`**([comp_external_process.py](file:///C:/Users/DS/deep-learning/reinvent4-source/reinvent_plugins/components/comp_external_process.py))를 사용하는 아키텍처로 설계한다.

### 1.3 기존 최종 후보 185종의 REINVENT4 시드 적합성 점검
[final_candidates_optionC_185.tsv](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/final_candidates_optionC_185.tsv) (`Tier C1 43` + `Tier C2 142`) 전수 점검 결과:
- **SMILES 길이**: 최소 `32`, 중앙 `52`, 최대 **`72`** → REINVENT4 `max_sequence_length = 128` 이내 **100% 적합**.
- **원소 구성**: `C (3,695), N (923), F (353), O (342), S (42), Cl (32), Br (1)` — 표준 의약화학 7개 원소만 존재(희귀원소 OOV 토큰 위험 **0건**).
- **구조 복잡도**: 최대 고리 수 `6`, 최대 중원자 `36`, 입체표기(`@`) 포함 `41/185`종.
- **스캐폴드 분포**: 고유 Murcko Scaffold **`146`개** (`Tier C1 43`은 `40`개), 2종 이상 보유 스캐폴드 `20`개 (상위 3개: 10종·7종·4종) → **Scaffold Hopping + MMP 최적화 + De Novo TL/RL** 3-트랙 전략에 이상적인 구조 다양성 보유.

---

## 2. 신규 구조 생성 전략 및 사전학습 모델(Prior) 선정

단일 생성기만 사용하면 "기존 후보와 거의 비슷한 유도체만 생성(탐색 부족)"하거나 "활성 없는 이질적 구조만 생성(유효 적중률 급감)"하는 양극단이 발생한다. 이를 방지하기 위해 **탐색 반경(Exploration Radius)이 상호보완적인 3-트랙 포트폴리오**를 설계한다.

| 트랙 | 목표 (화학 공간 확장 축) | 공식 사전학습 모델 (`.prior`) | 입력 시드 (`smiles_file`) | 실행 모드 및 핵심 설정 |
|---|---|---|---|---|
| **Track A**<br>*(주력 1: Scaffold Hopping)* | BACE1 약리단·CNS 물성 유지 + **신규 핵심 골격 창출** | `mol2mol_scaffold.prior`<br>`mol2mol_scaffold_generic.prior` | **`Tier C1` 핵심 `43`종**<br>*(보조: `185`종 샘플링)* | `staged_learning` (RL)<br>`sample_strategy="multinomial"`, `T=1.0`, `batch_size=64`, `max_steps=150~200`, `IdenticalMurckoScaffold (bucket=15)` |
| **Track B**<br>*(주력 2: MMP / 국소 다목적 최적화)* | 기존 185종(특히 `hERG 0.50–0.74` 경고군·`TPSA` 경계군)의 **ADMET·LLE 개선 신규 유도체** | `mol2mol_mmp.prior`<br>`mol2mol_medium_similarity.prior` | **안 C 전체 `185`종**<br>*(비입체 정규화 SMILES)* | `staged_learning` (RL) + 제어 샘플링<br>`batch_size=64`, `max_steps=120~150`, `distance_threshold` 제어, `IdenticalMurckoScaffold (bucket=10)` |
| **Track C**<br>*(주력 3: De Novo 전이학습 + 강화학습)* | 시드 구조 제약 없는 **완전 신규(De Novo) BACE1-CNS 화학 공간 탐색** | `reinvent.prior`<br>*(ChEMBL 사전학습 RNN)* | **TL 학습**: 안 C `185`종 + (선택) Tier 1 기전 코어 `323`종 중복제거<br>**Inception**: `Tier C1 43`종 | 1) `transfer_learning` (`8~12 epochs`, `batch_size=32`, 조기종료로 과적합 방지)<br>2) `staged_learning` (RL, `batch_size=128`, `max_steps=250~300`, `IdenticalMurckoScaffold (bucket=15)`, `[inception]`) |
| *(선택 Track D)*<br>*(보조 R-group 장식)* | 다중 활성 스캐폴드 상위 5–10개 기반 국소 SAR 확장 | `libinvent.prior` | 185종 내 빈출 스캐폴드 상위 5–10개(`*` 부착점 마킹) | 시간 여유 시 `sampling`/`staged_learning` 보조 수행 (신규 스캐폴드 창출 목적이 아니므로 A·B·C 우선) |

- **사전학습 모델 출처**: REINVENT4 공식 Zenodo 레코드 (`https://doi.org/10.5281/zenodo.15641296`), Apache 2.0 라이선스.
- **저장 위치**: `experiment/reinvent4_expansion/priors/` (`REINVENT_PRIOR_BASE` 환경변수로 바인딩하고 전 파일 SHA-256 해시 기록).
- **시드 전처리 원칙**: 생성 모델 학습/시드 입력 시 `isomeric_smiles = false` 평면 정규화 SMILES를 사용하여 불필요한 입체 토큰 붕괴를 방지하고, 후속 GNINA 3D 도킹 단계에서 기존 파이프라인과 동일하게 `max_stereoisomers = 4` 열거 및 이성질체 불확실성(`spread ≥ 0.50`) 평가를 적용한다.

---

## 3. GPU 환경 및 BACE1 GNN · ADMET-AI · GNINA 연동 아키텍처

### 3.1 GPU 환경 구축 (`reinvent4-gpu-env`) 및 RTX 4060 (8 GB) VRAM 예산
- **환경 분리 원칙**: 기존 `reinvent4-env`, `bace-env`, `admet-gpu-env`는 건드리지 않고 별도 `reinvent4-gpu-env` 생성:
  ```powershell
  python -m venv reinvent4-gpu-env
  .\reinvent4-gpu-env\Scripts\python.exe -m pip install --upgrade pip
  cd reinvent4-source
  ..\reinvent4-gpu-env\Scripts\python.exe install.py cu126 -d none
  ```
  *(드라이버 `610.88`은 CUDA 12.6/12.8/13.0 모두 호환; `-d none`으로 불필요한 OpenEye/Chemprop2 의존성 충돌 회피)*
- **VRAM 동시 운용 예산 (총 `8,188 MiB`)**:
  - **Phase 1 (RL 생성 루프 중)**: `REINVENT4` (`~1.2–2.0 GB`) + `ADMET-AI GPU 데몬` (`~1.6–2.2 GB`) = **총 `~3.0–4.2 GB`** (여유 `~3.8 GB`, 안정적 동시 실행 가능; `BACE1 GNN`은 `bace-env` CPU 상주 데몬으로 VRAM `0 MB`).
  - **Phase 2 (Post-RL 도킹)**: RL 및 ADMET 데몬 종료 후 VRAM 100% 회수 → `GNINA v1.3.3` Docker GPU (`~1.9–2.1 GB`, `workers=6`) 단독 실행.

### 3.2 BACE1 GNN · ADMET-AI 고속 연동 설계 (`ExternalProcess` + 상주 로컬 데몬)

`ExternalProcess`가 매 RL 스텝마다 `bace-env`와 `admet-gpu-env` 파이썬 프로세스를 새로 기동하면 매 스텝 `8~12초`의 모델 로딩 오버헤드가 누적된다(`500스텝 ≈ 70~100분` 낭비). 반면 REINVENT 4.8.24의 내장 `REST` 컴포넌트는 업스트림 코드 버그가 있으므로, 다음의 **2-계층 브리지 아키텍처**가 가장 안정적이고 빠르다:

```text
[REINVENT4 (reinvent4-gpu-env, RTX 4060)]
   ├── 내장 RDKit 컴포넌트 (0.02s/batch): MW, TPSA, SlogP, HBD, QED, SAScore, CustomAlerts
   └── ExternalProcess (단일 호출, ~50ms 클라이언트 기동)
          └─▶ score_bridge_client.py (표준 urllib, 다중 property 1회 JSON 반환)
                 ├── HTTP POST (127.0.0.1:18101) ─▶ bace_gnn_daemon.py (bace-env, CPU 상주)
                 │     · gcn/gat/attentivefp_canonical_bace.pth 상주 로드 (~0.25s / 128 mol)
                 │     · 반환: gcn_sig, gat_sig, afp_sig, bace_vote_frac, bace_mean_sig
                 └── HTTP POST (127.0.0.1:18102) ─▶ admet_gpu_daemon.py (admet-gpu-env, GPU 상주)
                       · ADMETModel 상주 로드 (~0.30s / 128 mol)
                       · 반환: BBB_Martins, AMES, hERG, Solubility_AqSolDB, Caco2_Wang
```

- **Windows 안정성 보장**:
  - `ExternalProcess`는 1회 호출당 단일 `executable`과 `args`로 **복수의 `property` 키를 동시에 추출**(`comp_external_process.py` 108–116행)할 수 있어, BACE1 + ADMET-AI 전체 지표를 **스텝당 1회 프로세스 호출(`~0.5–0.8초/스텝`)**로 처리한다.
  - TOML 경로는 모두 슬래시(`/`) 표기를 사용하고, Windows 멀티프로세싱 충돌을 막기 위해 `stage.scoring.parallel = 1`로 고정한다.

### 3.3 RL 다목적 보상 함수 (`geometric_mean`, Curriculum 2-Stage)

보상 함수는 **기존 최종 선별 기준의 연속 완화 버전(smooth sigmoid/double-sigmoid)**으로 설계하여 보상 해킹(reward hacking)을 방지한다. **임의의 단일 지표 폭주를 막기 위해 기하평균(`geometric_mean`)**을 채택한다.

| 스코어링 컴포넌트 | 출처 | 변환 함수 및 목표 구간 (기존 기준 정합) | 가중치 (예시) |
|---|---|---|---:|
| `bace_mean_sig` + `bace_vote_frac` | `ExternalProcess` (`bace-env`) | `sigmoid` (`0.25 → 0.70`, 3-of-3 합의 시 보너스) | **2.0** |
| `BBB_Martins` | `ExternalProcess` (`admet-gpu-env`) | `sigmoid` (`low=0.55, high=0.85` → `≥0.752` 유도) | **1.5** |
| `AMES` | `ExternalProcess` (`admet-gpu-env`) | `reverse_sigmoid` (`low=0.20, high=0.55` → `<0.481` 유도) | **1.2** |
| `hERG` | `ExternalProcess` (`admet-gpu-env`) | `reverse_sigmoid` (`low=0.35, high=0.75` → `<0.739` 및 저위험 `<0.50` 유도) | **1.2** |
| `Solubility_AqSolDB` & `Caco2_Wang` | `ExternalProcess` (`admet-gpu-env`) | `sigmoid` (`Sol -5.5→-3.5`, `Caco2 -5.4→-4.6`) | **각 0.8** |
| `MolecularWeight` / `TPSA` / `SlogP` / `HBD` | 내장 RDKit | `double_sigmoid` (`MW 300–480`, `TPSA 55–88`, `SlogP 1.5–4.2`, `HBD 0–2`) | **각 0.6** |
| `Qed` & `SAScore` | 내장 RDKit / `SAScore` | `Qed sigmoid (0.45→0.75)`, `SAScore reverse_sigmoid (2.5→4.8)` | **각 0.8** |
| `CustomAlerts` (Filter) | 내장 RDKit SMARTS | PAINS · NIH · BRENK 패턴 매칭 시 점수 `0.0` (전역 필터) | Filter |

- **왜 GNINA는 RL 루프 내부가 아닌 Post-RL 2-단계로 연동하는가?**
  - 실측 GNINA 속도는 `5HU1` **`5.06초/화합물`** (`4,367종 = 6.14시간`), `4DJV` **`5.16초/화합물`** (`306종 = 26.31분`)이다. RL 300스텝(`~19,200`분자) 내부에 GNINA를 직접 연결하면 **약 27시간**이 소요되고, 초기 저품질 분자 도킹에 대부분의 GPU가 낭비된다.
  - 대신 **Phase 1 (RL)**에서 2D BACE1 3-GNN + ADMET-AI + SA Score로 고품질 신규 풀을 빠르게 생성한 뒤, **Phase 2 (Post-RL)**에서 중복 제거·BACE1·ADMET Tier 1 기준을 100% 통과한 신규 후보(`목표 500~1,000종`)에만 기존 동결 GNINA 프로토콜(`5HU1` → `4DJV`)을 적용하여 **정확성·동일성·시간 효율**을 동시에 달성한다.

---

## 4. 중복 검증 · 유효성 · Scaffold 다양성 · 기존 후보 동일 평가 기준

### 4.1 4계층 신규성(Novelty) 및 ChEMBL 37 중복 검증 프로토콜
입체표기나 염(salt)/양성자화 상태만 살짝 바뀐 "위장 신규(pseudo-novel)" 구조를 철저히 걸러내기 위해, 기존 파이프라인([bace_full_prediction_report.md](file:///C:/Users/DS/deep-learning/experiment/bace_full_prediction_report.md))과 동일한 **RDKit 표준화 파이프라인(`Cleanup → FragmentParent → Uncharger`)**을 적용하여 **3가지 키(Canonical Isomeric SMILES, Standardized Parent SMILES, InChIKey 첫 14자리 연결성 블록)**로 전수 대조한다.

| 대조 데이터베이스 | 규모 | 출처 파일 | 판정 기준 |
|---|---:|---|---|
| **1. ChEMBL 37 원시 전체** | **`2,897,819`행** | [chembl_37_id_smiles.txt](file:///C:/Users/DS/deep-learning/chembl_37_id_smiles/chembl_37_id_smiles.txt) | Parent SMILES 또는 InChIKey-14 일치 시 `in_chembl37=1` (신규 제외) |
| **2. ChEMBL Ro5 고유 풀** | `2,501,910`행 | [chembl_ro5_unique.tsv](file:///C:/Users/DS/deep-learning/experiment/chembl_ro5_unique.tsv) | 사전 인덱스 교차 검증 (`chembl37` 부분집합 재확인) |
| **3. BACE1 벤치마크 · 외부검증** | `1,513` + `2,941`행 | `models/bace/moleculenet_bace.csv`, [chembl_bace_external_validation.tsv](file:///C:/Users/DS/deep-learning/experiment/chembl_bace_external_validation.tsv) | 학습/검증 누수 방지 (`in_bace_benchmark=1` 제외) |
| **4. 승인 약물 & 기존 최종 185종** | `2,845` + `185`행 | `drugbank_approved.csv`, [final_candidates_optionC_185.tsv](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/final_candidates_optionC_185.tsv) | 시드 복제·기승인 약물 재발견 분리 + 최인접 유사도(`NN-Tanimoto`) 기록 |

- **사전 해시 인덱스 구축**: `chembl_37_id_smiles.txt` (`2.9M`행)의 Parent SMILES + InChIKey-14 세트를 1회만 구축해 압축 저장(`chembl37_novelty_index.parquet` 또는 `.pkl.gz`, 구축 ~3–5분, 조회 <1초)하여 모든 트랙에서 재사용한다.

### 4.2 생성 구조 유효성(Validity) · 합성 가능성 · Scaffold 다양성 지표
트랙별(Track A / B / C / 통합)로 표준 생성모델 벤치마크 지표와 의약화학 건전성 지표를 모두 보고한다:
1. **기본 생성 품질**: `Validity` (RDKit sanitization 통과율), `Uniqueness` (유효 구조 중 고유 비율), `Novelty vs ChEMBL 37` (표준화 Parent & InChIKey-14 기준 완전 신규 비율), `Single-Fragment & Organic-7` 통과율.
2. **화학 공간 확장성 & 다양성**:
   - **Murcko Scaffold & Generic Murcko Scaffold** 수, 스캐폴드 비율(`Unique Scaffolds / N`).
   - **신규 스캐폴드 비율(Novel Scaffold Rate)**: 기존 최종 185종의 `146`개 스캐폴드 및 BACE1 활성 419,865종 스캐폴드 외부 비율.
   - **내부 다양성(`IntDiv1`, `IntDiv2`)**: Morgan fingerprint (`r=2, 2048-bit`) 쌍별 `1 - Tanimoto` 평균.
   - **시드 대비 거리 분포(`NN-Tanimoto to 185 seeds`)**: Track B(MMP: `0.55–0.85` 예상) vs Track A(Scaffold Hop: `0.35–0.65` 예상) vs Track C(De Novo: `0.25–0.55` 예상)의 탐색 반경 차이를 정량 시각화(UMAP/PCA 화학 공간 투영 포함).
3. **합성 접근성(SA Score) 및 구조 경고**:
   - Ertl `SA Score` 분포를 기존 최종 185종 분포와 직접 비교(`SA ≤ 4.5` 비율 및 분포 중첩도 제시, 단 임의 하드 탈락이 아닌 정량 비교/경고 지표로 투명 보고).

### 4.3 기존 최종 후보 185종과 100% 동일한 4단계 평가 기준 (Apples-to-Apples Parity)

생성된 신규(ChEMBL 37 미존재) 구조는 **임의의 완화된 기준이 아닌, 기존 연구에서 동결·검증된 동일한 평가 파이프라인**을 그대로 통과시킨다:

| 평가 단계 | 실행 환경 / 프로토콜 | 기존 185종과 100% 동일한 통과 기준 (반올림 전 원값) |
|---|---|---|
| **Stage 1: BACE1 2D GNN** | `bace-env` · `models/bace/{gcn,gat,attentivefp}_canonical_bace.pth` | `GCN ≥ 0.24384154454834556`, `GAT ≥ 0.3246713823524972`, `AttentiveFP ≥ 0.3489111322869449` → **2-of-3 합의** (안 B 기준 **3-of-3 만장일치**) |
| **Stage 2: ADMET-AI 전체 104열 & 2-Tier** | `admet-gpu-env` (RTX 4060) | **필수**: `BBB_Martins ≥ 0.7518613934516907`, `AMES < 0.48056650161743164`, `PAINS=0`, `NIH=0`, `Solubility ≥ -5.0`, `MW ≤ 500`, `TPSA ≤ 90`, `HBD ≤ 3`, `logP ≤ 5.0`<br>**Tier 1**: `hERG < 0.7394779920578003`, `BRENK=0`, `QED ≥ 0.50`, `Caco2 ≥ -5.15`<br>*(경고 지표 보존: `DILI`, `CYP`, `Tox21`, `ClinTox`, `HIA`)* |
| **Stage 3: 5HU1 폐쇄형 GNINA 도킹** | `gnina/gnina:v1.3.3` · `5HU1_ASP93m_ASP289H` (`--cnn default`, `exhaustiveness=8`, `num_modes=9`, `seed=20261213`, `pH 5.0`, `max_iso=4`, `max_pucker=2`, `workers=6`) | **안 B 기전 코어**: `GNN 3/3 + Vina < 0 + CNNscore ≥ 0.50 + CNNaffinity ≥ 7.0073 + any Asp ≤ 3.5 Å`<br>**파레토 확장 평가**: 기존 Tier 1(`4,367`) + 신규 Tier 1 통합 공간에서 **무가중치 파레토 Front 1 (`P1/P2/P3`) 진입 여부** 및 기존 185종 대비 지배율(dominance) 계산 |
| **Stage 4: 4DJV 개방형 교차도킹** | `gnina/gnina:v1.3.3` · `4DJV_aligned_ASP93H_ASP289m` (동일 입체이성질체·인스턴스 SDF) | **2-상태 이중 확인**: `4DJV CNNaffinity ≥ 6.7674 + Vina < 0 + CNNscore ≥ 0.50` (+ 기전/구출 시 `Asp ≤ 3.5 Å`)<br>→ 신규 후보도 **`DeNovo Tier C1` (핵심 2-상태/플래그십/구출)** 및 **`DeNovo Tier C2` (폐쇄형 확장)**으로 동일 계층 분류 + `chiral_resolution_flag (spread ≥ 0.50)` 병기 |

> [!TIP]
> **추가 점수 극대화 비교 지표**: 최종 보고서에서 **기존 ChEMBL 185종(Tier C1 43) vs REINVENT4 신규 후보군**을 (1) BACE1 3-GNN 점수, (2) 52개 ADMET 분포(CNS P10–P90 포함률·hERG 저위험 비율·LLE), (3) `5HU1`/`4DJV` `CNNaffinity`·이중 촉매 Asp 접촉률, (4) UMAP 화학 공간 커버리지 및 신규 스캐폴드 비율, (5) 대표 신규 후보 2–4종의 3D 결합 포즈 시각화로 나란히 비교할 수 있다.

---

## 5. 계산 자원 및 예상 소요 시간 (본 PC 실측 벤치마크 기반)

기존 파이프라인에서 RTX 4060으로 직접 측정한 처리 속도(`ADMET-AI GPU 631 mol/s`, `GNINA 5HU1 5.06 s/cpd`, `GNINA 4DJV 5.16 s/cpd`)를 근거로 산출한 단계별 소요 시간이다.

| 단계 | 작업 내용 | 사용 장치 / VRAM | 예상 규모 | 예상 소요 시간 |
|---|---|---|---|---:|
| **0. 환경 · 사전 준비** | `reinvent4-gpu-env` 구축 + Zenodo `.prior` 5종 다운로드(`~0.5–1.0 GB`) + ChEMBL 37 (`2.9M`) Novelty 해시 인덱스 생성 | CPU / 네트워크 | 5 priors + 2.9M SMILES | **~15–20분** |
| **1. 스코어링 데몬 검증** | `bace_gnn_daemon` + `admet_gpu_daemon` 기동 및 185종 시드 대상 오프라인 예측값 100% 일치(`max diff < 1e-6`) 검증 | CPU + GPU (`~2.0 GB`) | 185종 단위 테스트 | **~2분** |
| **2. Track A (Scaffold Hop)** | `mol2mol_scaffold` + `mol2mol_scaffold_generic` RL (`150스텝 × 64` × 2모델) | GPU (`~3.8 GB`) + CPU | 원시 ~19,200개 생성 | **~12–16분** |
| **3. Track B (MMP / Medium)** | `mol2mol_mmp` + `mol2mol_medium_similarity` RL (`120스텝 × 64` × 2모델) | GPU (`~3.8 GB`) + CPU | 원시 ~15,360개 생성 | **~10–14분** |
| **4. Track C (De Novo TL+RL)** | `reinvent.prior` TL (`10 epochs`, ~1분) + RL (`250스텝 × 128`, ~10–14분) | GPU (`~3.5 GB`) + CPU | 원시 ~32,000개 생성 | **~12–15분** |
| **5. 중복·유효성·GNN·ADMET 일괄 재평가** | 4계층 ChEMBL 37 중복 제거 + 유효성/다양성/SA Score + 전체 104열 ADMET-AI + Tier 1 판정 | CPU + GPU (`~2.0 GB`) | 고유 신규 ~15,000–25,000개 → Tier 1 **~500–1,000개** 예상 | **~5–8분** |
| **6. GNINA `5HU1` 도킹** | 신규 Tier 1 전체 (배치 체크포인트 `100개/배치`, 중단 재개 가능) | Docker GPU (`~2.0 GB`, `workers=6`) | **500~1,000개** (`5.06 s/cpd` + 전처리 `0.54 s/cpd`) | **~47–93분** |
| **7. GNINA `4DJV` 교차도킹** | 신규 `안 B ∪ 파레토 ∪ 충돌구출` 대상군 | Docker GPU (`~2.0 GB`, `workers=6`) | **100~200개** (`5.16 s/cpd`) | **~9–18분** |
| **8. 통합 분석 · 시각화 · 보고서** | 기존 185종 vs 신규 비교, UMAP 화학공간, 대표 3D 결합 시각화, 보고서 | CPU | 전 트랙 통합 | **~5분** |
| **총 예상 소요 시간** | **전 과정 일괄 수행 기준 (단일 RTX 4060 PC)** | 피크 VRAM **`≤ 4.5 GB`** | **신규 최종 후보 50~150종 목표** | **약 2.0 ~ 3.2시간** |

> **규모 조절 안전장치**: 신규 Tier 1 통과 구조가 예상보다 크게 많을 경우(예: `>1,500`개) 임의 Top-N 절단 대신 **BACE1 3-of-3 합의 + 신규 스캐폴드 대표성** 또는 **트랙별 동등 배치 체크포인트**로 도킹 범위를 투명하게 사전 합의한 뒤 실행한다.

---

## 6. 보고서 재현을 위한 코드 · 설정 · 시드 · 결과 저장 계획

모든 신규 산출물은 기존 `experiment/` 하위 결과와 완전히 분리된 전용 디렉토리 **`experiment/reinvent4_expansion/`** 아래에 저장한다.

```text
experiment/reinvent4_expansion/
├── manifests/
│   ├── env_and_seeds_manifest.json          # 전체 시드, OS/GPU/드라이버, 3개 venv pip freeze, 파일 SHA-256
│   ├── priors_sha256_manifest.json          # Zenodo DOI, 다운로드 시각, 5개 .prior 파일 SHA-256
│   └── run_lineage_log.jsonl                # 모든 스크립트 실행 명령어, 시작/종료 시각, 종료코드
├── priors/                                  # Zenodo 공식 .prior 원본 (읽기 전용 보존)
│   ├── reinvent.prior
│   ├── mol2mol_scaffold.prior
│   ├── mol2mol_scaffold_generic.prior
│   ├── mol2mol_mmp.prior
│   └── mol2mol_medium_similarity.prior
├── inputs/
│   ├── seeds_optionC_185_canonical.smi      # 안 C 185종 평면 정규화 시드 (Track B/TL)
│   ├── seeds_tierC1_43_canonical.smi        # Tier C1 43종 핵심 시드 (Track A/Inception)
│   └── chembl37_novelty_index.pkl.gz        # ChEMBL 37 (2.9M) + BACE 벤치마크 + DrugBank 해시 인덱스
├── configs/                                 # 실행 TOML 원본 + REINVENT 자동 생성 json_out_config
│   ├── trackA_m2m_scaffold_rl.toml          (+ trackA_m2m_scaffold_rl_resolved.json)
│   ├── trackA_m2m_scafgen_rl.toml           (+ resolved.json)
│   ├── trackB_m2m_mmp_rl.toml               (+ resolved.json)
│   ├── trackB_m2m_medsim_rl.toml            (+ resolved.json)
│   ├── trackC_reinvent_tl.toml              (+ resolved.json)
│   └── trackC_reinvent_rl.toml              (+ resolved.json)
├── scripts/                                 # 재현 가능한 전체 실행·검증 코드
│   ├── build_novelty_index.py               # ChEMBL 37 4계층 중복 인덱스 생성
│   ├── bace_gnn_daemon.py                   # bace-env 상주 HTTP 스코어링 서버
│   ├── admet_gpu_daemon.py                  # admet-gpu-env 상주 HTTP 스코어링 서버
│   ├── score_bridge_client.py               # ExternalProcess 경량 클라이언트
│   ├── run_all_reinvent_tracks.py           # 시드 고정(--seed) + 3-트랙 순차 실행 오케스트레이터
│   ├── evaluate_novelty_and_tier1.py        # 유효성/중복/스캐폴드/SA/GNN/ADMET 104열 전수 평가
│   ├── dock_denovo_5hu1_4djv.py             # 기존 동결 프로토콜 기반 체크포인트 2-상태 GNINA 도킹
│   └── analyze_and_compare_with_optionC.py  # 기존 185종 vs 신규 비교·시각화·통계 생성
├── runs/                                    # REINVENT4 원시 출력 (트랙별 CSV, 체크포인트, TensorBoard 로그)
│   ├── trackA_scaffold/                     # summary_*.csv, stage_1.chkpt, tb_logs/
│   ├── trackA_scafgen/
│   ├── trackB_mmp/
│   ├── trackB_medsim/
│   └── trackC_denovo/                       # tl_bace1.model, summary_*.csv, stage_1.chkpt
├── evaluation/
│   ├── denovo_raw_dedup_novelty_audit.tsv.gz        # 전체 생성분 유효성·ChEMBL 중복·유사도 감사표
│   ├── denovo_novel_gnn_admet_full.tsv.gz           # ChEMBL 미존재 신규 구조 전체 BACE1+ADMET 104열
│   ├── denovo_tier1_candidates.tsv.gz               # 기존 Tier 1 동일 기준 통과 신규 구조
│   └── generation_metrics_by_track.json             # Validity, Uniqueness, Novelty, IntDiv, Scaffold 통계
├── docking/
│   ├── batches_5hu1/ & denovo_5hu1_per_compound.tsv.gz (+ per_isomer, poses .sdf.gz)
│   ├── batches_4djv/ & denovo_4djv_per_compound.tsv.gz (+ per_isomer, poses .sdf.gz)
│   └── denovo_final_candidates_optionC_parity.tsv   # 기존 185종과 동일 컬럼(230+열)·계층(DeNovo C1/C2)
├── figures/                                 # 300 DPI 논문/보고서용 그래프
│   ├── fig_R1_rl_learning_curves_and_track_metrics.png
│   ├── fig_R2_chemical_space_umap_chembl_vs_denovo.png
│   ├── fig_R3_property_and_docking_parity_185_vs_denovo.png
│   └── fig_R4_top_denovo_candidates_2d_and_3d_binding.png
└── reinvent4_chemical_space_expansion_report.md     # 최종 결과 보고서
```

### 시드(Seed) 및 결정론적 재현성 통제 규칙
1. **REINVENT4 공식 CLI 시드 고정**: 모든 실행에 `reinvent -s <SEED> -d cuda -l <logfile> <config.toml>` 명시 (`Track A1: 20261214`, `Track A2: 20261215`, `Track B1: 20261216`, `Track B2: 20261217`, `Track C TL/RL: 20261218/20261219`).
2. **설정 동결(`json_out_config`)**: 모든 TOML에 `json_out_config`를 활성화해 기본값까지 확장된 완전 설정 JSON을 자동 저장.
3. **도킹·전처리 시드 일치**: RDKit 3D 임베딩 및 GNINA 도킹에 기존 연구와 동일한 `seed = 20261213` 고정.
4. **소프트웨어·모델 해시 고정**: `reinvent4-gpu-env`, `bace-env`, `admet-gpu-env` 3개 환경의 `pip freeze`, 3개 BACE1 체크포인트 SHA-256, 5개 `.prior` 파일 SHA-256을 `env_and_seeds_manifest.json`에 일괄 기록.

---

## 7. 실행 전 의사결정 확인 사항 (승인 후 진행)

본 계획대로 실행을 진행할 경우, 다음 2가지만 확인되면 즉시 **1단계(GPU 환경 구축 · Zenodo 사전학습 모델 다운로드 · Novelty 인덱스 & 스코어링 데몬 단위 검증)**부터 착수할 수 있습니다.
1. **실행 범위**: 3개 주력 트랙(**Track A Scaffold Hop + Track B MMP/Medium + Track C De Novo TL→RL**) 전체 실행 여부 (예상 총 ~2.0–3.2시간) — 또는 선택 Track D(`libinvent.prior`) 포함 여부.
2. **신규 Tier 1 도킹 상한 정책**: 신규 Tier 1 통과 구조가 `1,000`개를 초과할 경우 전체 도킹을 진행할지, 아니면 `GNN 3-of-3 합의` 기준(안 B 필수 요건)을 먼저 적용해 도킹 대상을 정밀화할지 여부.
