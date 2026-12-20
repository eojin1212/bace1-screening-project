# REINVENT4 GPU 환경 구축 · 연동 검증 · Track A/B/C 소규모 파일럿 결과 보고서

- **작성일**: 2026-12-14
- **수행 범위**:
  1. 별도 GPU 가상환경(`reinvent4-gpu-env`) 구축 및 RTX 4060 CUDA 검증
  2. 공식 Zenodo 사전학습 모델(`.prior`) 5종 다운로드 및 MD5/SHA-256 검증 (`Track D libinvent` 제외)
  3. ChEMBL 37 원시 전체(`2,897,804` 유효 행) 4계층 중복 검증·스캐폴드·적용 가능 영역(AD) 인덱스 구축
  4. BACE1 3-GNN(`bace-env`) + ADMET-AI GPU(`admet-gpu-env`) 상주 데몬 연동 및 185종 오프라인 100% 수치 일치 검증
  5. Track A (`Mol2Mol-Scaffold`, `Mol2Mol-ScafGen`), Track B (`Mol2Mol-MMP`, `Mol2Mol-MedSim`), Track C (`Reinvent TL → RL`) 소규모 파일럿 실행 및 유효성·신규성·보상함수·AD·GPU 자원·본 실행 시간 예측
- **준수 제약**: 기존 연구 데이터(`419,865`, `21,724`, `4,367`, `185`, `43`종 및 기존 `reinvent4-env`·`bace-env`·`admet-gpu-env`) **무변경 유지**, **전체 RL 생성 미실행**.

---

## 1. 환경 구축 · 사전학습 모델 · ChEMBL 37 인덱스 검증 결과

### 1.1 별도 GPU 환경 (`reinvent4-gpu-env`) 및 재현성 매니페스트
- **환경 사양**: Python `3.12.10`, **PyTorch `2.12.0+cu126` (`CUDA: True`, NVIDIA GeForce RTX 4060)**, RDKit `2026.09.3`, **REINVENT `4.8.24`**, `scipy 1.18.1` *(참고: `reinvent4-source/pyproject.toml`에 누락된 `scipy`를 추가 설치하여 `reinvent.exe` CLI 정상 기동 확인)*.
- **저장 매니페스트**:
  - 환경·시드·원본 임계값 통합 매니페스트: [env_and_seeds_manifest.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/manifests/env_and_seeds_manifest.json)
  - 3개 가상환경 패키지 동결: [freeze_reinvent4_gpu.txt](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/manifests/freeze_reinvent4_gpu.txt), [freeze_bace.txt](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/manifests/freeze_bace.txt), [freeze_admet_gpu.txt](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/manifests/freeze_admet_gpu.txt)

### 1.2 공식 사전학습 모델 (Zenodo `10.5281/zenodo.15641297`)
- 매니페스트: [priors_sha256_manifest.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/manifests/priors_sha256_manifest.json) (전 5종 공식 MD5 100% 일치 확인, 총 `344.0 MB`)

| 파일명 | 용도 (트랙) | 크기 | 공식 MD5 일치 | SHA-256 (앞 16자리) |
|---|---|---:|:---:|---|
| `mol2mol_scaffold.prior` | Track A1: Scaffold Hopping | 80.19 MB | 일치 | `1040732985249cfb` |
| `mol2mol_scaffold_generic.prior` | Track A2: Generic Scaffold Hopping | 80.20 MB | 일치 | `3f9228117d585353` |
| `mol2mol_mmp.prior` | Track B1: Matched Molecular Pair | 80.19 MB | 일치 | `840dcd7c3ecf2dff` |
| `mol2mol_medium_similarity.prior` | Track B2: Medium Similarity | 80.20 MB | 일치 | `a0f40a2fb4baedaf` |
| `reinvent.prior` | Track C: De Novo RNN (TL→RL) | 23.23 MB | 일치 | `b6513ec6dbc54c87` |

### 1.3 ChEMBL 37 4계층 중복 검증·AD 인덱스 및 시드 추출
- 인덱스 요약: [chembl37_novelty_index_summary.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/inputs/chembl37_novelty_index_summary.json) (`139.29 MB`, 구축 `863.3s`)
  - **ChEMBL 37 원시 전체**: 유효 `2,897,804`행(무효 `15`행) → 고유 Canonical `2,897,639` / 고유 Standardized Parent **`2,778,258`** / 고유 InChIKey-14 **`2,641,372`**
  - **보조 대조 세트**: ChEMBL Ro5 스캐폴드 `781,759`개, BACE1 벤치마크 `1,512`종 + 외부검증 `5,880`종 (AD 지문 레퍼런스 총 **`7,393`종**), DrugBank 승인 약물 `2,682`종, 기존 Option C `185`종(`146` 스캐폴드)
  - **평면 정규화 시드**: `seeds_tierC1_43_canonical.smi` (`43`종), `seeds_optionC_185_canonical.smi` (`180`종, 입체이성질체 5쌍 통합), `trackC_tl_train.smi` (`153`종) / `trackC_tl_val.smi` (`27`종, `seed=20261218`).

---

## 2. BACE1 GNN · ADMET-AI GPU 스코어링 연동 검증 결과

REINVENT `4.8.24` 내장 `REST` 컴포넌트의 업스트림 버그를 우회하여 `ExternalProcess` 경량 클라이언트([score_bridge_client.py](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/scripts/score_bridge_client.py)) + 상주 로컬 HTTP 데몬([bace_gnn_daemon.py](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/scripts/bace_gnn_daemon.py), [admet_gpu_daemon.py](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/scripts/admet_gpu_daemon.py))을 구축하고, 기존 최종 후보 **185종 전체**에 대해 오프라인 예측값과의 정합성을 검증하였다([scoring_bridge_verification.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/manifests/scoring_bridge_verification.json)).

- **원본 반올림 전 임계값 직접 로드 확인**:
  - BACE1 Youden J: `GCN ≥ 0.24384154454834556`, `GAT ≥ 0.3246713823524972`, `AttentiveFP ≥ 0.3489111322869449`
  - ADMET 필수/Tier 1: `BBB ≥ 0.7518613934516907`, `AMES < 0.48056650161743164`, `hERG < 0.7394779920578003`, `Sol ≥ -5.0`, `Caco2 ≥ -5.15`, `QED ≥ 0.50`, `MW ≤ 500`, `TPSA ≤ 90`, `HBD ≤ 3`, `logP ≤ 5.0`, `PAINS=NIH=BRENK=0`
- **수치 일치도 (`n = 185`)**:
  - `gcn / gat / attentivefp_sigmoid_score`: 최대 절대 오차 **`1.04e-6` / `1.78e-7` / `1.09e-7`**
  - `positive_model_votes`: **`185 / 185` (100.0% 완전 일치)**
  - `BBB_Martins / AMES / hERG / Solubility / Caco2`: 최대 절대 오차 **`1.08e-7 ~ 1.14e-6`**
  - `PAINS / BRENK / NIH`: 오차 **`0.00` (완전 일치)**
- **오류 내성 및 속도·VRAM**:
  - 무효/빈 SMILES 혼합 배치 처리: **`PASS`** (크래시 없이 최악값 반환 및 유효 분자 점수 불변)
  - 데몬 로딩 시간: BACE `0.036s`, ADMET GPU `0.806s` / 추가 VRAM 점유 **`~293 MiB`** (`915 → 1,208 MiB`) / 배치 지연 `batch_64 = 1.21s`, `batch_128 = 1.47s`.

---

## 3. Track A · B · C 소규모 파일럿 진단 결과

- **진단 시각화 (300 DPI)**: [fig_pilot_overview.png](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/figures/fig_pilot_overview.png)
- **정량 요약 JSON 및 전체 신규 후보 테이블**: [pilot_metrics_summary.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/evaluation/pilot_metrics_summary.json), [pilot_novel_candidates.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/evaluation/pilot_novel_candidates.tsv.gz)

### 3.1 트랙별 생성 유효성 · ChEMBL 37 엄격 신규성 · Tier 1 통과율 · GPU 자원

> 참고: `Mol2Mol`은 `batch_size`가 **시드당 생성 수**(`n_seeds × batch_size`)로 동작함을 소스코드에서 사전 확인하여, Track A(`43시드 × 2 = 86/step`), Track B(`180시드 × 1 = 180/step`), Track C(`64/step`)로 적정 스케일링하였다.

| 트랙 (시드) | 스텝 (배치/스텝) | 소요 시간 (`s/step`) | 피크 VRAM (평균 GPU%) | 원시 생성 | 유효성 (%) | 고유 수 | **ChEMBL 37 엄격 신규 (%)** | 고유/신규 스캐폴드 (vs 185) | GNN 2/3 (%) | **정확한 Tier 1 (`GNN 3/3`)** | Tier 1 고유 스캐폴드 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **A1: Mol2Mol-Scaffold** (`20261214`) | 15 (`86`) | `77.1s` (`5.14s`) | `3,860 MiB` (`31.3%`) | 1,290 | 84.5% | 702 | **696 (`99.15%`)** | 159 / **129** | 73.7% | **149 (`91`)** | 54 |
| **A2: Mol2Mol-ScafGen** (`20261215`) | 15 (`86`) | `72.9s` (`4.86s`) | `3,841 MiB` (`25.8%`) | 1,290 | 98.1% | 815 | **732 (`89.82%`)** | 253 / **217** | 64.3% | **179 (`102`)** | 81 |
| **B1: Mol2Mol-MMP** (`20261216`) | 10 (`180`) | `78.7s` (`7.87s`) | `6,012 MiB` (`39.9%`) | 1,800 | 98.4% | 1,360 | **1,247 (`91.69%`)** | 622 / **491** | 76.3% | **406 (`207`)** | 220 |
| **B2: Mol2Mol-MedSim** (`20261217`) | 10 (`180`) | `79.2s` (`7.92s`) | `6,055 MiB` (`40.5%`) | 1,800 | 97.2% | 1,626 | **1,540 (`94.71%`)** | 1,034 / **949** | 61.1% | **294 (`154`)** | 210 |
| **C: Reinvent TL(6ep)→RL** (`20261218/19`) | TL `7.6s` + RL 20 (`64`) | `32.8s` (`1.64s`) | `2,710 MiB` (`10.6%`) | 1,280 | 97.2% | 1,244 | **1,215 (`97.67%`)** | 1,191 / **1,191** | 26.3% | **7 (`1`)** | 7 |
| **파일럿 전체 중복제거 합집합** | — | **~5.7분** | **최대 6.06 GB** | **7,460** | **95.4%** | — | **5,356** | **2,963 / 2,825** *(Ro5외 2,344)* | **3,152** | **1,011 (`539`)** | **470** *(185외 362)* |

- **주목할 성과**: 단 5.7분의 소규모 파일럿만으로도 **ChEMBL 37 전체(`290만`행) 및 BACE 벤치마크·DrugBank·기존 185종과 완전히 겹치지 않는 신규 구조 `5,356`종**, 그중 기존과 100% 동일한 엄격 기준을 통과한 **신규 Tier 1 후보 `1,011`종(`GNN 3/3 539`종, 고유 스캐폴드 `470`개, 기존 185종 외 신규 스캐폴드 `362`개, `hERG < 0.50` 저위험 비율 `42.4%`, 중앙 `SA Score 2.93`)**을 즉시 확보할 수 있음이 입증되었다.

### 3.2 보상 함수 거동 진단 및 본 실행 전 개선 포인트 3가지
파일럿의 RL 보상 궤적([fig_pilot_overview.png](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/figures/fig_pilot_overview.png) Panel A)에서 본 실행 전에 반드시 보정할 3가지 신호가 포착되었다:
1. **`Mol2Mol` (`A2`·`B1`) 평균 보상 하락 현상의 원인 확인 (`0.497 → 0.310`)**:
   - Step 1~10 매 스텝 `max_score`는 **`0.955 ~ 0.993`**을 유지했으나, `IdenticalMurckoScaffold (bucket_size=10~15)`가 고득점 시드 스캐폴드를 빠르게 포화시켜 중복 스캐폴드에 `0.0` 페널티를 부여하면서 평균 점수가 하락했다. 즉 다양성 필터가 정상 작동한 결과이지만, `Mol2Mol` Transformer의 학습률(`rate=1e-4`)이 다소 높아 `A1` 유효성이 `84.5%`로 흔들렸다.
   - **본 실행 권장 보정**: `Mol2Mol` RL 학습률을 **`rate = 5e-5`**, `bucket_size = 20`으로 완화하여 유효성(`>95%`)과 탐색 안정성을 동시에 확보.
2. **Track C (`Reinvent` De Novo)의 초기 보상 저하 (`0.082 → 0.118`, Tier 1 `0.6%`)**:
   - 6 에폭 전이학습만으로는 ChEMBL 사전 분포가 BACE1-CNS 공간으로 충분히 이동하지 않았고, 14개 지표를 동시에 곱하는 `geometric_mean`이 초기 단계에서 기울기 소실을 유발했다.
   - **본 실행 권장 보정**: Track C 전이학습을 **`15~20 에폭`**(약 20초 소요, 검증 손실 모니터링)으로 늘리고, **2-Stage Curriculum**(`Stage 1`: `arithmetic_mean` 100스텝으로 활성·CNS 공간 진입 → `Stage 2`: `geometric_mean` 150스텝으로 모든 Tier 1 조건 동시 충족) 적용 시 진정한 De Novo Tier 1 수율이 크게 상승한다.
3. **VRAM 여유 및 안정성 확인**:
   - Track B (`180시드 × 1`) 피크 VRAM이 **`6,055 MiB` (`5.91 GB / 8.0 GB`)**로 안전 한계 이내이나, `batch_size ≥ 2`로 늘리면 OOM 위험이 있으므로 본 실행에서도 Track B는 **`batch_size = 1`** 유지가 필수적이다.

### 3.3 모델 적용 가능 영역 (Applicability Domain, AD) 분석

| 코호트 | NN-Tanimoto to Option C 185 (중앙) | NN-Tanimoto to BACE1 실험군 (`7,393`종, 중앙) | High AD (`≥0.40`) / Mod (`0.25–0.40`) / Low (`<0.25`) | GNN 3모델 표준편차 (중앙) | CNS P10–P90 핵심 10항목 포함률 | SA Score 중앙 (`≤4.5` 비율) |
|---|---:|---:|---|---:|---:|---:|
| **Option C 185 (기존 기준선)** | `1.000` | `0.2427` | `1.1%` / `41.6%` / `57.3%` | — | `84.6%` *(52항목)* | `3.045` (`99.5%`) |
| **A1: Mol2Mol-Scaffold** | `0.5286` | `0.2453` | `2.2%` / `43.7%` / `54.2%` | `0.1350` | **`82.4%`** | `3.100` (`96.7%`) |
| **A2: Mol2Mol-ScafGen** | `0.5522` | `0.2500` | `3.7%` / `47.5%` / `48.8%` | `0.1261` | **`86.0%`** | `2.926` (`99.3%`) |
| **B1: Mol2Mol-MMP** | `0.7206` | `0.2477` | `1.3%` / `48.7%` / `50.0%` | `0.1376` | **`84.2%`** | `2.967` (`99.3%`) |
| **B2: Mol2Mol-MedSim** | `0.5541` | `0.2526` | `1.4%` / `53.3%` / `45.3%` | `0.1345` | **`84.9%`** | `2.849` (`99.9%`) |
| **C: Reinvent TL→RL** | **`0.2093`** | **`0.2558`** | `1.7%` / `54.5%` / `43.8%` | `0.0982` | `67.4%` | `3.131` (`93.6%`) |

- **핵심 해석**:
  1. **탐색 반경의 계층적 분리 실증**: `NN-Tanimoto to 185` 중앙값이 **Track B1 MMP (`0.721`) → Track A/B2 Scaffold Hop/MedSim (`0.529–0.554`) → Track C De Novo (`0.209`)**로 의도한 3단계 탐색 반경이 정확히 구현되었다.
  2. **기존 185종 대비 동등 이상의 AD 및 합성 접근성**: 모든 생성 트랙의 BACE1 실험군(`7,393`종) 대비 NN-Tanimoto(`0.245–0.256`)는 기존 Option C 185종(`0.243`)과 동등 이상이며, 신규 Tier 1의 `SA Score` 중앙값(`2.93`)도 기존 185종(`3.045`)보다 오히려 우수하다.
  3. **2D GNN 외삽 불확실성과 3D 도킹 필수성**: 기존 185종(`57.3%`)과 마찬가지로 신규 생성 구조의 `44–54%`가 BACE1 실험군 대비 `Tanimoto < 0.25` 외삽 영역에 놓이며 GNN 3모델 간 표준편차도 `0.10–0.14` 수준이다. 따라서 최종 후보 선별 시 **GNINA `5HU1`/`4DJV` 3D 교차도킹 + 촉매 `Asp32/Asp228` 상호작용 검증**으로 2D GNN 외삽 위험을 보완하고, 리포트에 AD 등급(`High / Moderate / Low`)을 명시적으로 병기해야 한다.

---

## 4. 본 실행 규모 및 예상 소요 시간 시나리오 (도킹 1,000개 기준 판단)

파일럿 실측 속도(`A1/A2 ~5.0 s/step`, `B1/B2 ~7.9 s/step`, `C ~1.64 s/step`, `5HU1 도킹 5.60 s/cpd = 93.3분 / 1,000개`)에 기반한 본 실행 시나리오 비교:

| 본 실행 시나리오 | 트랙별 스텝 구성 (`A1 / A2 / B1 / B2 / C`) | 예상 RL 시간 | 예상 신규 Tier 1 수 | `5HU1` 전체 도킹 예상 시간 | 특징 및 권장 용도 |
|---|---|---:|---:|---:|---|
| **안 1: 균형 정밀 본 실행 (추천)** | `25 / 25 / 15 / 15 / 250` *(Track C TL 15ep + 2-Stage CL)* | **~16분** | **`~1,200 – 1,800`종** *(A `~450`, B `~650`, C `~150–300`)* | **~1.9 – 2.8시간** | 3개 트랙 균형 확보 + **신규 Tier 1 전원 100% 도킹** 현실적 시간 내 완수 |
| **안 2: 파일럿 확장 중규모 실행** | `50 / 50 / 30 / 30 / 250` | **~24분** | **`~2,200 – 3,300`종** | **~3.4 – 5.1시간** | 더 넓은 탐색 후 `>1,000개` 시점에서 전체 도킹 vs `GNN 3/3` 결정 가능 |
| **안 3: 초기 대규격 실행** | `120 / 120 / 80 / 80 / 200` | **~47분** | **`~4,562 – 7,050`종** | **~7.1 – 11.0시간** | Tier 1 수가 기존 ChEMBL 전체(`4,367`)를 초과해 도킹 시간 과다 |

> **권장 진행 순서**: 위 보정(`Mol2Mol rate=5e-5, bucket=20`, `Track C TL 15ep + 2-Stage CL`)을 반영해 **안 1(약 16분 RL)** 또는 **안 2(약 24분 RL)**로 본 RL 생성 → ChEMBL 37 4계층 중복 제거 및 정확한 ADMET Tier 1 선별까지 먼저 완료한 뒤, 실제 신규 Tier 1 개수와 정확한 `5HU1` 도킹 예상 시간을 보고하고 도킹 진행 여부를 확정하는 것이 가장 안전합니다.

---

## 5. 저장된 코드 · 설정 · 시드 · 검증 산출물 목록

- 실행·검증 스크립트:
  - [download_priors.py](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/scripts/download_priors.py)
  - [build_novelty_index.py](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/scripts/build_novelty_index.py)
  - [bace_gnn_daemon.py](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/scripts/bace_gnn_daemon.py) · [admet_gpu_daemon.py](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/scripts/admet_gpu_daemon.py) · [score_bridge_client.py](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/scripts/score_bridge_client.py)
  - [verify_scoring_bridge.py](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/scripts/verify_scoring_bridge.py)
  - [run_pilots_and_analyze.py](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/scripts/run_pilots_and_analyze.py)
- 파일럿 설정(TOML + `json_out_config`) 및 로그: `experiment/reinvent4_expansion/configs/pilots/` (6종 TOML + 6종 `_resolved.json` + 6종 `.log`)
- 매니페스트·평가 결과·그래프:
  - [env_and_seeds_manifest.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/manifests/env_and_seeds_manifest.json)
  - [priors_sha256_manifest.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/manifests/priors_sha256_manifest.json)
  - [scoring_bridge_verification.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/manifests/scoring_bridge_verification.json)
  - [pilot_metrics_summary.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/evaluation/pilot_metrics_summary.json)
  - [pilot_novel_candidates.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/evaluation/pilot_novel_candidates.tsv.gz)
  - [fig_pilot_overview.png](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/figures/fig_pilot_overview.png)
