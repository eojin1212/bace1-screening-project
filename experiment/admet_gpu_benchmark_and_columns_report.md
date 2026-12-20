# ADMET-AI GPU 환경 구축, CPU/GPU 1,024개 벤치마크 및 출력 컬럼 정리

작성일: 2026-12-13

## 1. 별도 GPU 가상환경 구축 (`admet-gpu-env`)

기존 가상환경(`admet-env`, `bace-env`, `.venv`, `reinvent4-env`, Conda 환경)은 변경하지 않고 유지했으며, RTX 4060을 활용할 수 있는 별도 가상환경 `admet-gpu-env`를 생성했다.

- 경로: `C:\Users\DS\deep-learning\admet-gpu-env`
- Python: `3.12.10`
- PyTorch: `2.14.1+cu130` (`torch.cuda.is_available() == True`, `NVIDIA GeForce RTX 4060`, 8 GB VRAM, 드라이버 610.88 / CUDA 13.3 호환)
- 주요 패키지 (`admet-env`와 동일 버전): `admet-ai 2.0.1`, `chemprop 2.3.1`, `rdkit 2026.9.2`, `lightning 2.6.6`, `pandas 3.1.2`, `numpy 2.5.5`, `scipy 1.18.1`, `scikit-learn 1.10.0`

## 2. 1,024개 파일럿 표본 및 CPU vs GPU 예측 결과 비교

- 표본 추출: `experiment/bace_full_predictions.tsv.gz` (2,501,910행) 중 `consensus_2_of_3_active == 1` 및 `benchmark_exact_parent_duplicate == 0` 조건을 만족하는 **419,865개**를 확인하고, 고정 시드(`20261213`)로 1,024개(고유 SMILES 1,024개)를 균일 추출해 `experiment/admet_pilot_1024_input.tsv`에 저장했다.
- 동일 1,024개 화합물에 대해 `admet-env`(CPU)와 `admet-gpu-env`(GPU)로 기본 `ADMETModel` 예측(104개 컬럼 = 기본 52개 + DrugBank 승인약물 백분위 52개)을 수행하고 비교했다.

| 비교 항목 | 결과 |
|---|---|
| 출력 컬럼 수 / 유효 행 수 | 104개(기본 52 + DrugBank 백분위 52) / 1,024행 100% 일치, `NaN` 0건 |
| 기본 52개 컬럼 최대 절대 오차 | `4.00 × 10⁻⁵` (`Clearance_Microsome_AZ`, 평균 오차 `3.09 × 10⁻⁶`) |
| DrugBank 백분위 52개 컬럼 최대 절대 오차 | `0.03515` %p (`AMES_drugbank_approved_percentile`, 2,845개 중 경계 1칸 차이) |
| 전체 104개 컬럼 최저 Pearson r | `0.9999999980` |
| 31개 분류 태스크 0.5 기준 판정 불일치 | **0건 / 31,744건 (100% 일치)** |

CPU와 GPU 결과는 float32 연산 순서에 따른 미세 반올림 차이(`~10⁻⁵` 이하) 외에 실질적으로 완전히 동일하다.

## 3. 소요 시간 비교 및 419,865개 전체 예상 소요 시간

### 3-1. 기본 `ADMETModel` (`cache=False`, `batch_size=64`, `num_workers=0`, DrugBank 백분위 포함)

| 단계 | CPU (`admet-env`) | GPU (`admet-gpu-env`, RTX 4060) | 비고 |
|---|---:|---:|---|
| 모델 로드 (1회성) | 0.127 s | 0.094 s | 전체 실행 시 1회만 소요 |
| SMILES → RDKit Mol | 0.245 s | 0.235 s | CPU |
| RDKit 물성 11종 (`physchem`) | 5.612 s | 5.284 s | 단일 스레드 CPU |
| 10-모델 Chemprop MPNN 추론 | 11.186 s | 9.948 s | Peak VRAM 57.8 MB (10회 중복 피처화 발생) |
| DrugBank 백분위 52종 | 1.579 s | 1.609 s | Python 루프 `percentileofscore` |
| **1,024개 예측 합계** | **18.622 s** (55.0 mol/s) | **17.077 s** (60.0 mol/s) | |
| **419,865개 선형 외삽** | **약 2.12시간 (127분)** | **약 1.95시간 (117분)** | 파일 기록·병합 별도 |

### 3-2. 병목 프로파일링 및 최적화 적용 시 예상 시간

기본 `ADMETModel`은 `MoleculeDataset(cache=False)`로 동작해 10개 앙상블 모델(분류 5 + 회귀 5)이 매번 CPU에서 그래프 피처화를 10회 반복한다. 사전 collate(`batch_size=512`)로 피처화를 1회만 수행하고 직접 10-모델 추론을 비교한 결과는 다음과 같다(기본 GPU 출력 대비 최대 오차 `3.50 × 10⁻⁵`).

| 10-모델 MPNN 추론 방식 (1,024개) | 피처화+Collate | 10-모델 Forward | 합계 | 처리량 |
|---|---:|---:|---:|---:|
| CPU 사전 collate (`bs=512`) | 0.585 s | 2.212 s | 2.796 s | 366.2 mol/s |
| **GPU 사전 collate (`bs=512`, RTX 4060)** | **0.495 s** | **0.307 s** | **0.803 s** | **1,275.7 mol/s** |

- 순수 10-모델 신경망 추론은 RTX 4060 GPU가 CPU 대비 **7.2배** 빠르며, 기본 `ADMETModel` 추론(9.95 s / 11.19 s) 대비 **12.4배~13.9배** 빠르다.
- **419,865개 전체 실행 시나리오별 예상 시간 (선형 외삽, 디스크 I/O·병합 제외)**:
  1. 기본 `ADMETModel` CPU 그대로: **약 2.1시간 (127분)**
  2. 기본 `ADMETModel` GPU 그대로: **약 1.95시간 (117분)**
  3. GPU 사전 collate(`bs=512`) + 단일 스레드 RDKit 물성 + 벡터화 DrugBank 백분위: 1,024개당 약 6.3초 → **약 43분 (0.72시간)**
  4. GPU 사전 collate(`bs=512`) + CPU 멀티프로세싱 RDKit 물성 병렬화 + 벡터화 DrugBank 백분위: CPU 코어 활용 시 **약 12~20분** 수준 기대

## 4. ADMET-AI 출력 컬럼 정리 (총 104개)

ADMET-AI는 아래 **52개 기본 컬럼**(RDKit 물성 11개 + TDC 기반 Chemprop 앙상블 41개)과, 각 항목을 DrugBank 승인약물 2,845개 분포와 비교한 **`{컬럼명}_drugbank_approved_percentile` 52개**(단위: 0~100 백분위수)를 합쳐 총 **104개**를 출력한다. 분류(classification) 모델 출력은 양성 클래스 확률 추정치(0~1)이다.

### 4-1. Physicochemical (물리화학적 특성 · RDKit 계산, 11개)

| 컬럼명 | 의미 | 유형 / 단위 | 유리한 방향 (알츠하이머 CNS BACE1 관점) |
|---|---|---|---|
| `molecular_weight` | 분자량 (MW) | RDKit / Da | 낮음~중간 유리 (CNS 일반 ≤400~450 Da, Lipinski ≤500 Da) |
| `logP` | 지용성 (Crippen cLogP) | RDKit / log-ratio | 적정 범위 유리 (CNS 일반 약 1~4, 너무 낮으면 BBB↓, 너무 높으면 용해도↓·독성↑) |
| `hydrogen_bond_acceptors` | 수소결합 수용체 수 (HBA) | RDKit / 개수 | 낮을수록 BBB 유리 (Lipinski ≤10, CNS 일반 ≤7~8) |
| `hydrogen_bond_donors` | 수소결합 공여체 수 (HBD) | RDKit / 개수 | 낮을수록 BBB 유리 (Lipinski ≤5, CNS 일반 ≤2~3; BACE1 활성부위 특성상 일부 HBD 필요하므로 균형 중요) |
| `Lipinski` | Lipinski 4개 조건 충족 수 | RDKit / 개수 (0~4) | 높을수록 유리 (4 권장, 현재 라이브러리는 ≥3) |
| `QED` | 약물유사성 정량 점수 | RDKit / 무차원 (0~1) | 높을수록 유리 (1에 가까울수록 승인약물 물성과 유사) |
| `stereo_centers` | 입체중심(키랄 중심) 개수 | RDKit / 개수 | 적을수록 합성 난이도·이성질체 개발 부담 감소 |
| `tpsa` | 위상 극성 표면적 (TPSA) | RDKit / Å² | 낮을수록 BBB 투과 유리 (CNS 일반 <90 Å², 이상적 <60~70 Å²) |
| `PAINS_alert` | PAINS 위양성 구조 경고 수 | RDKit / 개수 | **0** (낮을수록 유리; 분석 간섭·비특이적 결합 위험) |
| `BRENK_alert` | Brenk 비약물성/반응성 구조 경고 수 | RDKit / 개수 | **0** (낮을수록 유리; 반응성·독성 우려 작용기) |
| `NIH_alert` | NIH 스크리닝 배제 구조 경고 수 | RDKit / 개수 | **0** (낮을수록 유리; 불안정·간섭 작용기) |

### 4-2. Absorption (흡수, 8개)

| 컬럼명 | 의미 | 유형 / 단위 | 유리한 방향 |
|---|---|---|---|
| `HIA_Hou` | 인체 장관 흡수(Human Intestinal Absorption) | 분류 / 확률 (0~1) | **높을수록 유리** (경구 흡수 가능성↑) |
| `Bioavailability_Ma` | 경구 생체이용률(Oral Bioavailability) | 분류 / 확률 (0~1) | **높을수록 유리** |
| `Solubility_AqSolDB` | 수용해도 (log S) | 회귀 / log(mol/L) | **높을수록(덜 음수일수록) 유리** (예: > -4~-5 이상 선호) |
| `Lipophilicity_AstraZeneca` | 지용성 (실험 logD7.4 기반) | 회귀 / log-ratio | **적정 범위 유리** (일반 1~3.5; CNS 투과와 용해도·대사 안정성 균형) |
| `HydrationFreeEnergy_FreeSolv` | 수화 자유에너지 (ΔG_hyd) | 회귀 / kcal/mol | **적정 범위** (극단적으로 음수면 친수성 과다로 BBB↓, 너무 높으면 난용성↑) |
| `Caco2_Wang` | Caco-2 세포막 투과도 | 회귀 / log(10⁻⁶ cm/s) | **높을수록(덜 음수일수록) 유리** (보통 > -5.15 이상 양호) |
| `PAMPA_NCATS` | 인공막 수동 투과도 (PAMPA) | 분류 / 확률 (0~1) | **높을수록 유리** (중·고 투과성) |
| `Pgp_Broccatelli` | P-당단백질(P-gp) **억제** 확률 | 분류 / 확률 (0~1) | **낮을수록 유리** (약물상호작용 위험↓; *주의: P-gp 기질/배출 여부가 아니라 억제 모델임*) |

### 4-3. Distribution (분포, 3개)

| 컬럼명 | 의미 | 유형 / 단위 | 유리한 방향 |
|---|---|---|---|
| `BBB_Martins` | 혈액-뇌 장벽(BBB) 투과 확률 | 분류 / 확률 (0~1) | **높을수록 유리** (**알츠하이머 CNS BACE1 억제제 핵심 지표**) |
| `PPBR_AZ` | 혈장 단백 결합률 (Plasma Protein Binding Rate) | 회귀 / % (0~100) | **너무 높지 않은 것이 유리** (예: <90~95%; 지나치게 높으면 뇌로 이행할 유리약물 분율↓) |
| `VDss_Lombardo` | 정상상태 분포용적 (VDss) | 회귀 / L/kg | **중간~적정 범위** (CNS 조직 분포 필요; *주의: TDC 테스트 R² = -1.21로 예측 신뢰도가 매우 낮아 하드 컷오프 비권장*) |

### 4-4. Metabolism (대사, 8개)

| 컬럼명 | 의미 | 유형 / 단위 | 유리한 방향 |
|---|---|---|---|
| `CYP1A2_Veith` | CYP1A2 효소 억제 확률 | 분류 / 확률 (0~1) | **낮을수록 유리** (약물-약물 상호작용 DDI 위험↓) |
| `CYP2C19_Veith` | CYP2C19 효소 억제 확률 | 분류 / 확률 (0~1) | **낮을수록 유리** (DDI 위험↓) |
| `CYP2C9_Veith` | CYP2C9 효소 억제 확률 | 분류 / 확률 (0~1) | **낮을수록 유리** (DDI 위험↓) |
| `CYP2D6_Veith` | CYP2D6 효소 억제 확률 | 분류 / 확률 (0~1) | **낮을수록 유리** (DDI 위험↓; CNS 병용약물 대사에 중요) |
| `CYP3A4_Veith` | CYP3A4 효소 억제 확률 | 분류 / 확률 (0~1) | **낮을수록 유리** (DDI 위험↓; 가장 많은 약물 대사 담당) |
| `CYP2C9_Substrate_CarbonMangels` | CYP2C9 기질 여부 확률 | 분류 / 확률 (0~1) | **단일 경로 의존 회피 / 낮음 선호** (대사 청소·유전다형성 변동↓; 보조 참고) |
| `CYP2D6_Substrate_CarbonMangels` | CYP2D6 기질 여부 확률 | 분류 / 확률 (0~1) | **낮음 선호** (CYP2D6 유전적 다형성에 따른 노출 편차↓; 보조 참고) |
| `CYP3A4_Substrate_CarbonMangels` | CYP3A4 기질 여부 확률 | 분류 / 확률 (0~1) | **낮음 선호** (강력 CYP3A4 억제제/유도제 병용 영향↓; 보조 참고) |

### 4-5. Excretion (배설, 3개)

| 컬럼명 | 의미 | 유형 / 단위 | 유리한 방향 |
|---|---|---|---|
| `Half_Life_Obach` | 인체 혈중 반감기 (t₁/₂) | 회귀 / hr | **적정~길수록 유리** (너무 짧으면 투약 빈도↑; *주의: TDC 테스트 R² = -2.39로 예측 신뢰도 매우 낮아 하드 컷오프 비권장*) |
| `Clearance_Hepatocyte_AZ` | 간세포 청소율 (Hepatocyte CL_int) | 회귀 / μL/min/10⁶ cells | **낮을수록 유리** (대사 안정성↑; *TDC R² = 0.264로 참고 지표*) |
| `Clearance_Microsome_AZ` | 간 마이크로솜 청소율 (Microsome CL_int) | 회귀 / μL/min/mg | **낮을수록 유리** (대사 안정성↑; *TDC R² = 0.277로 참고 지표*) |

### 4-6. Toxicity (독성, 19개)

| 컬럼명 | 의미 | 유형 / 단위 | 유리한 방향 |
|---|---|---|---|
| `hERG` | hERG 칼륨채널 차단 확률 (심장 QT 연장/부정맥 위험) | 분류 / 확률 (0~1) | **낮을수록 유리** (핵심 안전성 지표) |
| `ClinTox` | 임상 독성 실패 확률 (임상시험 독성 탈락 vs FDA 승인) | 분류 / 확률 (0~1) | **낮을수록 유리** (핵심 안전성 지표) |
| `AMES` | Ames 돌연변이원성 확률 | 분류 / 확률 (0~1) | **낮을수록 유리** (유전독성 위험↓, 핵심 안전성 지표) |
| `DILI` | 약물 유발 간손상 확률 | 분류 / 확률 (0~1) | **낮을수록 유리** (만성 복용 알츠하이머 약물에서 핵심 안전성 지표) |
| `Carcinogens_Lagunin` | 발암성 확률 (설치류 기준) | 분류 / 확률 (0~1) | **낮을수록 유리** (장기 투여 약물에서 중요) |
| `LD50_Zhu` | 급성 독성 LD50 (랫드) | 회귀 / **log(1/(mol/kg))** | **낮을수록 유리 (주의!)** — 역수 로그(`-log10(mol/kg)`)이므로 **값이 클수록 치사량이 작아 급성 독성이 강함** |
| `Skin_Reaction` | 피부 과민반응 확률 (마우스) | 분류 / 확률 (0~1) | **낮을수록 유리** |
| `NR-AR` | Tox21 안드로겐 수용체(전장) 활성/교란 확률 | 분류 / 확률 (0~1) | **낮을수록 유리** (내분비 교란 위험↓) |
| `NR-AR-LBD` | Tox21 안드로겐 수용체(LBD) 활성 확률 | 분류 / 확률 (0~1) | **낮을수록 유리** |
| `NR-AhR` | Tox21 아릴탄화수소 수용체(AhR) 활성 확률 | 분류 / 확률 (0~1) | **낮을수록 유리** (독성 대사효소 유도·독성 신호↓) |
| `NR-Aromatase` | Tox21 아로마타제 억제/교란 확률 | 분류 / 확률 (0~1) | **낮을수록 유리** |
| `NR-ER` | Tox21 에스트로겐 수용체(전장) 활성 확률 | 분류 / 확률 (0~1) | **낮을수록 유리** |
| `NR-ER-LBD` | Tox21 에스트로겐 수용체(LBD) 활성 확률 | 분류 / 확률 (0~1) | **낮을수록 유리** |
| `NR-PPAR-gamma` | Tox21 PPAR-γ 활성/교란 확률 | 분류 / 확률 (0~1) | **낮을수록 유리** (비표적 대사 교란↓) |
| `SR-ARE` | Tox21 산화스트레스 응답(ARE) 활성 확률 | 분류 / 확률 (0~1) | **낮을수록 유리** (세포 산화스트레스 위험↓) |
| `SR-ATAD5` | Tox21 DNA 손상 응답(ATAD5) 활성 확률 | 분류 / 확률 (0~1) | **낮을수록 유리** (유전독성 스트레스↓) |
| `SR-HSE` | Tox21 열충격 응답(HSE) 활성 확률 | 분류 / 확률 (0~1) | **낮을수록 유리** (단백질 변성/세포스트레스↓) |
| `SR-MMP` | Tox21 미토콘드리아 막전위(MMP) 교란 확률 | 분류 / 확률 (0~1) | **낮을수록 유리** (미토콘드리아 독성↓) |
| `SR-p53` | Tox21 p53 DNA 손상 경로 활성 확률 | 분류 / 확률 (0~1) | **낮을수록 유리** (DNA 손상·세포사멸 독성↓) |

## 5. 산출물

- `experiment/admet_pilot_benchmark.py`: 표본 추출, 단계별 타이밍 측정, CPU/GPU 비교 스크립트
- `experiment/admet_pilot_1024_input.tsv`: 419,865개 중 균일 추출한 1,024개 입력 파일
- `experiment/admet_pilot_1024_cpu.tsv` / `experiment/admet_pilot_1024_gpu.tsv`: 동일 1,024개에 대한 CPU·GPU 예측 결과
- `experiment/admet_pilot_benchmark_summary.json`: 수치 일치도 및 소요 시간 요약 JSON
