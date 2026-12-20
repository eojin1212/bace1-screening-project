# 알츠하이머 BACE1 억제제 발굴 전 과정 최종 연구 감사 보고서 (`final_research_audit.md`)

- **감사 일시**: 2026-12-15 (KST)
- **감사 범위**: ChEMBL 37 원시 데이터(`2,897,819`) → Lipinski 3-of-4(`2,501,910`) → BACE1 3-GNN(`419,865`) → ADMET-AI 104컬럼·외부검증·2-Tier(`21,724` / `4,367`) → 52-항목 분포 분석 → GNINA 5HU1(`4,367`)·4DJV(`306`) → ChEMBL 최종 Option C(`185`) → REINVENT4 화학 공간 확장(`25,795` → `2,758` → `601` → `462`) → **최종 통합 후보 647종(`185 + 462`)**
- **감사 원칙**: **100% 읽기 전용(Read-Only) 포렌식 대조 검증** — 기존 결과 파일 수정 `0`건, 추가 모델 학습·예측·도킹 실행 `0`건. 모든 수치·해시·임계값·중복·통계는 원본 코드 및 원시 TSV/SDF/JSON/PNG 파일에서 직접 재계산하여 대조하였다.

---

## 1. 종합 감사 판정 요약 (Executive Audit Scorecard)

| 감사 영역 | 판정 | 핵심 검증 결과 |
|---|---|---|
| **1. 단계별 후보 수 및 선별 규칙 일치성** | **PASS (100%)** | ChEMBL `4,367` 및 REINVENT4 `2,758` Tier 1 임계값 위반 **0건**, Option C `185`(`43+142`) 및 `462`(`103+359`) 원점수 재계산 **100% ID 일치**, `C1 ∩ C2 = 0` |
| **2. 파일·해시·포즈·시각화 무결성** | **PASS (경미 보완 2건)** | 핵심 원본 8종 및 REINVENT4 사전학습 모델 5종 **SHA-256 100% 일치**; 포즈 SDF(`185×2`, `462×2`)·2D PNG(`647`) 1:1 일치; 출판용 PNG `39`종 결손 `0`건 (단, RDKit 그리드·PIL 합성판 9종은 DPI 메타데이터 미기록) |
| **3. 기존 BACE1 실험 활성 기록 중복** | **HIGH (보고서 필수 명시)** | **REINVENT4 462종은 0건 중복(100% 완전 신규)**. 단, **ChEMBL Option C 185종 중 Tier C1 2종(`CHEMBL3946221` 8.0 nM, `CHEMBL3965121` 176.6–177.0 nM[대표 4번])이 ChEMBL 37 인간 BACE1 실험 IC50 기록 보유** → 647종 중 미실험 신규 후보는 **`645`종(`183+462`)**, `2`종은 후향적 양성 대조군 재발견으로 구분 보고 필수 |
| **4. 모델 적용 가능 영역 (AD)** | **HIGH (해석 주의)** | GNN 학습 도메인(MoleculeNet BACE `1,513`) 기준 `Low AD (<0.25)` 비율이 **ChEMBL 185종 `80.0%`**, **REINVENT4 462종 `84.6%`** (`High AD ≥ 0.40` 각 `0.0%`). ChEMBL 185종 ADMET-AI 회귀 외삽 경고 `36.8%` (DeNovo 462종 스키마에는 해당 컬럼 미포함) |
| **5. 데이터 누출 및 순환성 점검** | **MEDIUM-HIGH** | ① 사전학습 GNN `.pth` 원본 train/val/test 분할 매니페스트 부재; ② `CHEMBL3946221`(1/185)이 GNN 외부 임계값 보정셋에 포함; ③ REINVENT4 RL은 ChEMBL 185 시드 + 동일 2D GNN/ADMET 보상 사용(2D 지표 순환성 존재, 반면 3D GNINA 5HU1/4DJV는 완전 외부 독립 검증) |
| **6. 통계적 한계 (다중검정·군집 비독립)** | **MEDIUM-HIGH** | ① `stage_matched_effect_sizes.tsv` 69개 검정 중 **BH-FDR 적용 시 3건 유의성 상실** (특히 **`Tier C1 Max 2-State CNNaff` $p=0.035 \to q_{\text{within}}=0.659$**); ② 동족 RL 계열 군집 보정(스캐폴드 중앙값 `240 vs 146`) 후 **친화도 우위(`δ=+0.273, p=6.94e-6`)는 강건하게 유지**되나 `QED`($p=0.893$)·`LLE`($p=0.103$)·`hERG`($p=0.247$) 차이는 소멸 |
| **7. 문서·스키마 불일치 및 재현성** | **MEDIUM (수정 권장)** | ① `final_denovo_optionC_report.md` 8행 도킹 시드 오기(`seed=42`, 실제 실행 코드 전체는 `seed=20261213`); ② ChEMBL vs DeNovo `murcko_scaffold` 키랄 태그(`@`) 처리 차이로 단순 문자열 합집합 `322` vs 표준 비이성질체 Murcko `318`(정확값 `318`); ③ `requirements.txt` 락파일 부재 및 TOML 13개·PyMOL 2개 파일에 `C:\Users\DS\deep-learning` 절대경로 하드코딩; ④ RDKit 패치 버전 미세 차이(`2026.09.2` vs `2026.09.3`) |

---

## 2. 전 단계 후보 수 · 정확한 임계값 · 모델 버전 · 계산 조건 대조 검증

### 2.1 실행 환경 · 모델 버전 · Docker 다이제스트

| 구성 요소 | 가상환경 / 컨테이너 | 검증된 버전 및 체크섬 |
|---|---|---|
| **BACE1 3-GNN 추론** | `bace-env` | Python `3.12.10`, PyTorch `2.3.0+cpu`, DGL `2.2.1`, DGL-LifeSci `0.3.2`, RDKit **`2026.09.2`** |
| **BACE1 GNN 체크포인트** | `models/bace/*.pth` | `GCN` (`90ce1148...`, `99,191 B`), `GAT` (`a670ef11...`, `229,355 B`), `AttentiveFP` (`c057244f...`, `74,955 B`) — `epochs=20, seed=2026` (**SHA-256 3/3 일치**) |
| **ADMET-AI GPU / 통계** | `admet-gpu-env` | Python `3.12.10`, PyTorch `2.14.1+cu130` (`CUDA RTX 4060 8GB`), `admet_ai 2.0.1`, `chemprop 2.3.1`, RDKit **`2026.09.2`**, `scipy 1.18.1`, `pandas 3.1.2` |
| **ADMET-AI CPU 대조군** | `admet-env` | Python `3.12.10`, PyTorch `2.15.0+cpu`, `admet_ai 2.0.1`, `chemprop 2.3.1`, RDKit `2026.09.2` |
| **REINVENT4 생성 RL** | `reinvent4-gpu-env` | Python `3.12.10`, PyTorch `2.12.0+cu126` (`CUDA RTX 4060`), `reinvent 4.8.24`, RDKit **`2026.09.3`**, `scipy 1.18.1` |
| **REINVENT4 사전학습 모델** | Zenodo `10.5281/zenodo.15641297` | `reinvent.prior`, `mol2mol_scaffold.prior`, `mol2mol_scaffold_generic.prior`, `mol2mol_mmp.prior`, `mol2mol_medium_similarity.prior` — **5/5 MD5 및 SHA-256 일치** (Track D `libinvent` 제외) |
| **분자 도킹 엔진** | Docker `gnina/gnina:v1.3.3` | Image ID `9da3dc61eef2`, Digest `sha256:9da3dc61eef272cecb60798933a9a977d028c47024845fdf1f05a941ce5e25a2` |

### 2.2 ChEMBL → REINVENT4 전 단계 퍼널 · 선별 기준 · 정확한 반올림 전 임계값 검증

| 단계 | 입력 → 통과 후보 수 | 정확한 선별 기준 및 반올림 전 임계값 (원본 코드 대조) | 데이터 출처 / 계산 조건 (시드) | 재검증 |
|---|---:|---|---|---|
| **0. 원시 라이브러리** | `2,897,819` → 유효 고유 `2,897,639` | 유효 SMILES `2,897,804` (무효 `15`), 이성질체 정규 SMILES 중복 제거 `165` | ChEMBL 37 (`chembl_37_id_smiles.txt`, RDKit `2026.09.2`, 염/토토머 표준화 미적용) | PASS |
| **1. Lipinski 3-of-4** | `2,897,639` → **`2,501,910`** | `MW ≤ 500`, `LogP ≤ 5.0`, `HBD ≤ 5`, `HBA ≤ 10` 중 ≥3개 충족 (4/4 `1,957,436`, 3/4 `544,474`; 고유 환형 스캐폴드 `781,759`) | `chembl_ro5_unique.tsv` (`SHA-256 a9a6e767...` 일치) | PASS |
| **2. BACE1 3-GNN 외부검증·예측** | `2,501,910` → **`419,865`** | ChEMBL BACE1 외부 스캐폴드 보정셋(`n=2,941`, Lockbox `n=2,939`) Youden J 임계값: **GCN `≥ 0.24384154454834556`**, **GAT `≥ 0.3246713823524972`**, **AttentiveFP `≥ 0.3489111322869449`**; 2-of-3 합의(`420,156`) 중 MoleculeNet BACE(`1,513`) parent 중복 `291` 제거 → **`419,865`** (`3/3: 224,762`) | ChEMBL 37 `CHEMBL4822` IC50 (`5,880` 정제, Lockbox ROC-AUC: GCN `0.821`, GAT `0.840`, AttFP `0.823`); CPU 추론 | PASS |
| **3. ADMET-AI 104컬럼 예측** | `419,865` → **`419,865 × 119`** | GPU 사전 collate + RDKit 12워커 + DrugBank 백분위 벡터화; 1,024 파일럿 CPU/GPU 일치 검증 (`max_abs_diff ≤ 3.55e-5`, 분류 0.5 플립 `0`건, `min Pearson r = 0.999999998`) | `admet_ai 2.0.1` (DrugBank 승인 약물 `2,845` 기준), 결측 `0`건 (`SHA-256 553640ad...` 일치) | PASS |
| **4. ADMET 외부검증 및 2-Tier 분리** | `419,865` → 적격 **`21,724`** (`Tier 1 4,367` + `Tier 2 17,357`) | **필수(Mandatory, 21,724)**: `BBB_Martins ≥ 0.7518613934516907` (B3DB `n=5,991`, Lockbox AUC `0.884`), `AMES < 0.48056650161743164` (OECD `n=2,335`, Lockbox AUC `0.917`), `PAINS=0`, `NIH=0`, `Solubility_AqSolDB ≥ -5.0`, `MW ≤ 500`, `TPSA ≤ 90`, `HBD ≤ 3`, `logP ≤ 5.0`.<br>**Tier 1 추가(`4,367`)**: `hERG < 0.7394779920578003` (ChEMBL240 `n=7,989`, Lockbox AUC `0.645`), `BRENK=0`, `QED ≥ 0.5`, `Caco2_Wang ≥ -5.15 log10(cm/s)`.<br>**보조 격하**: `ClinTox`, `HIA_Hou`, `CNS_MPO_5`; **경고 전용**: `DILI` (DILIst `n=739`, Lockbox AUC `0.579`), `Tox21`, 외삽 회귀 4종 | 스캐폴드 분할 시드 `20261213`, TDC 학습셋 parent 중복 제거 후 산출. `Tier 1 ∩ Tier 2 = 0`, `4,367` 전수 임계값 위반 **`0`건** | PASS |
| **5. 52항목 ADMET 분포 분석** | 7개 코호트 비교 (`2,845` ~ `43`) | DrugBank `2,845`, CNS `388`, BACE1 `419,865`, ADMET `21,724`, Tier 1 `4,367`, Final `185`, Core `43`; 52개 엔드포인트 KS·히스토그램·KDE·박스플롯 | Final 185종 중 CNS P10–P90 포함률 중앙값 `84.6%` (`Core 43: 88.4%`), `PAMPA_NCATS` 이봉성 확인 | PASS |
| **6. 도킹 Gate 1~3 검증** | Gate 1(`2`결정)·Gate 2(`6`임상)·Gate 3(`120+120`) | **Gate 1**: 4DJV `0.906 Å` / 5HU1 pucker-corrected `0.308–0.949 Å`; **Gate 2**: 임상 6종(`Verubecestat` 등) 5HU1 6/6 Asp 접촉; **Gate 3**: `5HU1_ASP93m_ASP289H` 선정 (`CNNaffinity` Selection ROC-AUC `0.632`, Lockbox `0.627`, Youden **`7.0073`**); `4DJV_aligned_ASP93H_ASP289m` (`CNNaffinity` Selection `0.598`, Lockbox `0.656`, Youden **`6.7674`**) | PDB `5HU1`(1.50 Å), `4DJV`(1.80 Å); pH 5.0 (Dimorphite-DL), 이성질체 ≤4, 링 퍼커 ≤2, GNINA `rescore`, `exhaustiveness=8`, `num_modes=9`, `seed=20261213`, `workers=6` | PASS |
| **7. ChEMBL Tier 1 5HU1 전체 도킹** | `4,367` → **`4,367`** (`100%`) | `5,502` 이성질체, `9,451` 인스턴스, `85,059` 포즈; `6.821시간` (`2.338 s/inst`, VRAM `1,869 MiB`) | 동결 5HU1 프로토콜 (`seed=20261213`), 실패 `0`, 중복 `0`, `skipped_epimer=77`, `fallback=9` | PASS |
| **8. ChEMBL 4DJV 교차도킹 → Option C** | `306` → **`185`** (`C1 43` + `C2 142`) | 합집합 `306` (`OptB 117` ∪ `Pareto P3 76` ∪ `Rescue 125`); 4DJV `306/306` (`26.3분`); Option C = `OptB(117)` ∪ `P3(76)` ∪ `4DJV 엄격구출(4)` = **`185`** (`C1 43`, `C2 142`, `C1 ∩ C2 = 0`) | 동결 4DJV 프로토콜 (`seed=20261213`), 원점수 재계산 `185/43/142` 100% 일치 | PASS |
| **9. REINVENT4 RL 생성·통합 평가** | `25,795` 신규 → **`2,758`** Tier 1 | Track A1/A2(25스텝, `lr=5e-5`), B1/B2(15스텝, `batch=1`), C(TL 15ep + 2-Stage CL 100+150스텝), 파일럿+본실행 통합 `25,795` 고유 완전신규 → **동일 BACE1+ADMET Tier 1 기준 `2,758`종** (Tier 2 `1,721`) | 시드 `20261214~20261227`; 스코어링 브리지 검증 `185/185` 투표 일치 (`max diff ≤ 1.14e-6`); `2,758` 전수 임계값 위반 **`0`건** | PASS |
| **10. REINVENT4 5HU1·4DJV → Option C** | `2,758` → `601` → **`462`** (`C1 103` + `C2 359`) | 5HU1 `2,758/2,758` (`3,823` 이성질체, `7,103` 인스턴스, `5.114h`) → 4DJV 합집합 `601/601` (`1,613` 인스턴스, `67.85m`, 5HU1 충돌군 47/47 100% 해소) → Option C = `OptB(395)` ∪ `단독 P3(73)` ∪ `4DJV 구출(17)` = **`462`** (`C1 103`, `C2 359`, `C1 ∩ C2 = 0`) | 100% 동일 5HU1/4DJV 프로토콜 (`seed=20261213`), 원점수 재계산 `462/103/359` 100% 일치 | PASS |

---

## 3. 핵심 과학적 감사 결과 (중복 · AD · 데이터 누출 · 과해석 · 통계 한계 · 재현성)

### 3.1 [HIGH] 기존 BACE1 실험 활성 기록 및 상호 중복 감사 (`647`종 전수)

모든 `647`종(`ChEMBL 185 + REINVENT4 462`)과 상위 Tier 1 풀(`4,367`, `2,758`)을 **정규 SMILES, 표준화 Parent SMILES(RDKit Cleanup→FragmentParent→Uncharger), InChIKey-14(입체이성질체 무시 골격 연결성)** 3단계로 대조하였다.

| 대조 기준 데이터셋 | ChEMBL Option C (`n=185`) | REINVENT4 Option C (`n=462`) | ChEMBL Tier 1 (`n=4,367`) | REINVENT4 Tier 1 (`n=2,758`) |
|---|---:|---:|---:|---:|
| **MoleculeNet BACE (`1,513`)** (Can / Par / IK14) | `0 / 0 / 0` | `0 / 0 / 0` | `0 / 0 / 0` | `0 / 0 / 0` |
| **ChEMBL BACE1 정제 외부검증 (`5,880`, IC50 ≤100 / ≥1000 nM)** | **`1` (`CHEMBL3946221`, Tier C1)** | **`0`** | `7` | `0` |
| **ChEMBL BACE1 원시 IC50 전체 (`13,777`건 / `8,937` 고유분자)** | **`2` (`CHEMBL3946221`, `CHEMBL3965121`, 모두 Tier C1)** | **`0`** | `13` | `0` |
| **도킹 Gate 3 대조군 (`240`, Selection+Lockbox)** | `0` | `0` | `0` | `0` |
| **DrugBank 승인 약물 (`2,845`, IK14)** | `0` | `0` | — | — |
| **ChEMBL 37 전체 (`2,897,804`, Can / Par / IK14)** | (ChEMBL 출처) | **`0 / 0 / 0` (100% 신규)** | (ChEMBL 출처) | `0 / 0 / 0` |
| **ChEMBL 185 vs REINVENT4 462 상호 중복 (Can / Par / IK14)** | — | **`0 / 0 / 0` (완전 상호배타)** | — | — |

> **[핵심 감사 발견 — ChEMBL Tier C1 내 기존 BACE1 실험 활성 기록 보유 2종 상세]**:
> 1. **`CHEMBL3946221`** (`Tier_C1_Core / C1_OptionB_DualConfirmed`, `5HU1=7.249`, `4DJV=6.890`, `GNN 3/3`):
>    - ChEMBL 37 인간 BACE1 FRET 어세이(`CHEMBL3887679`, 문헌 `CHEMBL3886403`, 2015)에서 **실측 `IC50 = 8.0 nM` (`pIC50 = 8.10`)의 나노몰라급 기지 BACE1 억제제**(아미노이미다졸리논 스피로 골격)로 확인됨.
>    - 또한 이 화합물은 GNN 외부 임계값 산정 파일(`chembl_bace_external_validation_predictions.tsv`)의 **`threshold_calibration` 분할에 포함**되어 있었음(미세한 간접 임계값 보정 노출 1건).
> 2. **`CHEMBL3965121`** (`Tier_C1_Core / C1_4DJV_OpenFlap_Rescued`, 기존 보고서 **대표 후보 #4**, `5HU1=6.180 [입체충돌]`, **`4DJV=7.267`**):
>    - ChEMBL 37 원시 IC50 기록에서 **2개 독립 어세이(`CHEMBL3887679` `176.6 nM`, `CHEMBL5734173` `177.0 nM`, `pChEMBL = 6.75`)**의 실측 서브마이크로몰라 BACE1 억제제로 확인됨.
>    - `6 < pIC50 < 7` 회색지대여서 GNN 외부검증셋(`5,880`)에 **포함되지 않았으며(누출 0)**, 5HU1 폐쇄형 입체충돌군에서 4DJV 개방형 교차도킹으로 **실제 `177 nM` BACE1 억제제를 맹검(blind) 구출**한 강력한 방법론적 양성 검증 사례임.
> - **보고서 작성 시 필수 조치**: ChEMBL `185`종 전체를 "미실험 신규 후보"로 기술해서는 안 되며, **기지 BACE1 실험 활성 재발견 2종(`CHEMBL3946221` 8.0 nM, `CHEMBL3965121` 177 nM — 후향적 양성 검증 증거)**과 **미실험 신규 후보 `645`종(`ChEMBL 183 + REINVENT4 462`)**을 명확히 구분 표기해야 한다. (참고: REINVENT4 `462`종 중 2종 기지 히트와 동일 화합물은 `0`건이며, 동일 Murcko 스캐폴드 공유는 단 `1`건.)

### 3.2 [HIGH] 모델 적용 가능 영역 (Applicability Domain, AD) 감사

Morgan 지문(radius=2, 2048-bit) 최근접 Tanimoto 유사도로 **ChEMBL 185종과 REINVENT4 462종 모두**의 AD를 동일 기준으로 산출하였다.

| 코호트 | 기준 참조셋 | NN Tanimoto 중앙값 [IQR] | 최대값 | High AD (`≥0.40`) | Mod AD (`0.25–0.40`) | **Low AD (`<0.25`)** |
|---|---|---:|---:|---:|---:|---:|
| **ChEMBL Option C (`185`)** | **MoleculeNet BACE (`1,513`, GNN 학습역)** | `0.2178` [`0.200–0.237`] | `0.3973` | **`0 (0.0%)`** | `37 (20.0%)` | **`148 (80.0%)`** |
| **REINVENT4 Option C (`462`)** | **MoleculeNet BACE (`1,513`, GNN 학습역)** | `0.2159` [`0.200–0.236`] | `0.3506` | **`0 (0.0%)`** | `71 (15.4%)` | **`391 (84.6%)`** |
| **ChEMBL Option C (`185`)** | BACE1 실험 통합 (`1,513 + 5,880`) | `0.2427` [`0.228–0.267`] | `1.0000` | `2 (1.1%)` | `77 (41.6%)` | **`106 (57.3%)`** |
| **REINVENT4 Option C (`462`)** | BACE1 실험 통합 (`1,513 + 5,880`) | `0.2418` [`0.226–0.260`] | `0.5634` | `1 (0.2%)` | `173 (37.4%)` | **`288 (62.3%)`** |
| **ChEMBL Tier C1 (`43`)** | BACE1 실험 통합 (`1,513 + 5,880`) | `0.2404` [`0.231–0.258`] | `1.0000` | `2 (4.7%)` | `14 (32.6%)` | **`27 (62.8%)`** |
| **REINVENT4 Tier C1 (`103`)** | BACE1 실험 통합 (`1,513 + 5,880`) | `0.2410` [`0.219–0.255`] | `0.5634` | `1 (1.0%)` | `35 (34.0%)` | **`67 (65.0%)`** |

- **감사 핵심 통찰**: 흔히 생성 모델(REINVENT4)만 AD 밖으로 벗어났다고 오해할 수 있으나, **실제로는 ChEMBL 가상스크리닝 최종 185종 역시 GNN 학습역(`1,513`) 대비 `80.0%`가 `Low AD (<0.25)`**이며, 두 코호트의 AD 분포는 거의 동일하다(`0.2178` vs `0.2159`). 즉, 2D GNN 단독 외삽 신뢰도는 양쪽 모두 제한적이므로, **2D 모델과 독립적인 3D 구조 기반 GNINA(5HU1+4DJV) 교차 검증 및 촉매 Asp 상호작용 필터가 필수 방어선**으로 기능하였다.
- **ADMET-AI 회귀 외삽 경고 및 스키마 비대칭**: ChEMBL 185종 중 **`36.8%`**(`Tier C1 30.2%`)가 `warning_unreliable_reg_extrapolation=1`을 보유한다. 그러나 REINVENT4 평가 스크립트(`denovo_tier1` → `final_denovo_optionC.tsv`)에는 `warning_unreliable_reg_extrapolation` 및 `Platt 보정 확률(BBB/AMES/hERG_platt_prob)` 컬럼이 생성되지 않아 스키마 비대칭이 존재한다(Tier 1 필터링은 원점수 기준이므로 선정 결과에는 영향 없음).

### 3.3 [MEDIUM-HIGH] 데이터 누출(Data Leakage) 및 순환성(Circularity) 감사

| 단계 / 위험 축 | 위험도 | 실측 진단 및 영향 평가 |
|---|---|---|
| **1. 사전학습 BACE1 GNN 체크포인트 출처** | **MEDIUM-HIGH** | `models/bace/*.pth`의 원본 학습 분할 매니페스트·학습 컷오프 일자가 저장소에 부재(`chembl_bace_external_validation_summary.json` 명시). MoleculeNet BACE(`1,513`) parent 중복은 100% 제거했으나, 사전학습 당시 외부 ChEMBL 데이터 혼입 여부를 코드만으로 100% 증명할 수는 없음. |
| **2. ChEMBL 가상스크리닝 vs 외부검증셋** | **MEDIUM** | Stage 2는 MoleculeNet BACE(`1,513`) 중복만 제거하고 ChEMBL BACE1 외부검증셋(`5,880`)은 스크리닝 풀에 유지함. 결과적으로 `CHEMBL3946221`(1/185)이 GNN Youden 임계값 보정셋과 중복됨. 단, `1/2,941 (0.03%)` 비중이라 임계값 자체에 미치는 영향은 무시 가능하며, 보고서에 명시하면 해소됨. |
| **3. ADMET-AI 외부검증 중복 제거** | **LOW (우수)** | BBB(B3DB), AMES(OECD), hERG(ChEMBL240), DILI(DILIst) 모두 각 TDC 학습셋과 standardized-parent 중복을 100% 제거하고 스캐폴드 분할(`seed=20261213`) 적용. 단, 멀티태스크 Chemprop 구조상 BBB 외부셋 중 `471`종이 *타* TDC 태스크 학습셋에 존재함이 기록되어 있음(간접 표현 공유 가능성). |
| **4. GNINA Gate 3 선정셋 vs Lockbox** | **LOW (우수)** | Selection(`120`)과 Lockbox(`120`) 간 스캐폴드 중복 `0`, Tier 1(`4,367`)과의 중복 `0`, Option C `647`과의 중복 `0`. |
| **5. REINVENT4 RL 시드·보상 순환성** | **HIGH (보고서 필수 구분)** | REINVENT4는 ChEMBL Option C `185`(`C1 43`)를 시드로 사용하고 **동일한 BACE1 3-GNN + ADMET-AI**를 RL 보상으로 최적화했다. 따라서 **2D 지표(`GNN 평균 확률`, `GNN 3/3`, `BBB`, `QED`)의 향상은 In-Loop 최적화 결과**이며 독립 검증으로 과장해서는 안 된다. 반면 **3D GNINA 도킹(`5HU1`·`4DJV` `CNNaffinity`, 촉매 Asp 접촉, 4DJV 충돌 해소)은 RL 루프에 전혀 포함되지 않은 완전 Out-of-Loop 물리·구조 기반 독립 검증**이므로, REINVENT4의 진정한 성능 증거는 3D 도킹 지표에 두어야 한다. |

### 3.4 [MEDIUM-HIGH] 통계적 한계 (다중검정 BH-FDR 및 스캐폴드 군집 비독립성)

1. **다중검정 보정 미적용 (`stage_matched_effect_sizes.tsv`, 총 69개 검정 = 23지표 × 3단계)**:
   - 원시 $p < 0.05$ 유의 항목 `25`개 중 **`22`개는 Benjamini-Hochberg FDR (`q < 0.05`)을 통과** (`Option C Total 2-State Max CNNaff`, `5HU1 CNNaff`, `LE_CNN`, `GNN Mean`, `GNN 3/3`, `5HU1 Any Asp`, `QED`, `hERG < 0.50`, `Defined Stereo` 등).
   - **그러나 아래 3건은 BH-FDR 보정 후 유의성 상실 (`q ≥ 0.05`)**:
     - **`Tier C1 Core — 2-State Max CNNaffinity`**: 원시 $p = 0.0352$ → **단계 내 $q = 0.6588$**, 전체 $q = 0.1013$ (비유의! Tier C1 단독에서의 친화도 우위는 통계적 유의성이 아닌 "소규모 효과 크기 경향(`δ = +0.222`)"으로 보수적 표현 필수)
     - `Option C Total — BBB_Martins`: $p = 0.0264$ → $q_{\text{within}} = 0.0506$, $q_{\text{global}} = 0.0792$
     - `Option C Total — hERG (연속형)`: $p = 0.0368$ → $q_{\text{within}} = 0.0650$, $q_{\text{global}} = 0.1015$
2. **스캐폴드 군집 비독립성 (Pseudoreplication) 민감도 검증**:
   - RL Track B(`MMP/MedChem`)가 동일 스캐폴드 주변 동족 계열을 생성하여 DeNovo `462`종이 `240`개 스캐폴드(평균 `1.93`화합물/스캐폴드, ChEMBL `1.27`)에 집중됨 → Mann-Whitney U의 i.i.d. 가정 부분 위배 가능.
   - **각 Murcko 스캐폴드당 중앙값 1개로 축약하여 재검정한 결과 (`240` DeNovo 스캐폴드 vs `146` ChEMBL 스캐폴드)**:
     - **강건하게 유지되는 핵심 우위**: `2-State Max CNNaffinity` (**$\delta = +0.273, p = 6.94 \times 10^{-6}$**), `5HU1 CNNaffinity` (**$\delta = +0.252, p = 3.24 \times 10^{-5}$**), `4DJV CNNaffinity` ($\delta = +0.137, p = 0.0243$), `GNN Mean` ($\delta = +0.247, p = 4.66 \times 10^{-5}$), `BBB_Martins` ($\delta = +0.133, p = 0.0282$).
     - **군집 보정 시 소멸하는 차이**: `QED` (분자 단위 $p = 0.003$ → **스캐폴드 단위 $\delta = +0.008, p = 0.893$**!), `5HU1 LLE_CNN` ($p = 0.013$ → $p = 0.103$), `hERG` ($p = 0.037$ → $p = 0.247$), `Tier C1 Max 2-State CNNaff` (`63 vs 40` 스캐폴드: $\delta = +0.167, p = 0.156$).
   - **결론**: REINVENT4의 **결합 친화도(`5HU1` 및 `2-State Max CNNaffinity`) 향상은 동족 계열 중복을 제거해도 매우 강건한 진짜 효과**이나, `QED`·`LLE`·`Tier C1` 단독 비교의 통계적 유의성은 과장해서는 안 된다.

### 3.5 과도한 해석 방지 체크리스트 (Over-Interpretation Guardrails)

1. **예측치 ≠ 실험 효능**: GNN sigmoid 점수는 비보정 원시 점수이며, GNINA `CNNaffinity`는 Lockbox ROC-AUC **`0.627` (5HU1) / `0.656` (4DJV)**, Spearman $\rho = 0.228 \sim 0.262$ 수준의 중등도 판별력을 지닌 3D 신경망 대리 지표이다. `CNNaffinity 7.4~8.2`를 실험적 저나노몰라 $K_i$/IC50으로 단정할 수 없으며, 생화학적 BACE1 FRET 효소 어세이 검증이 필수이다.
2. **pH 불일치**: BACE1 촉매 부위는 엔도솜 산성 환경(`pH 4.5–5.0`)으로 리간드를 `pH 5.0` 양성자화하여 도킹했으나, BBB 투과성(`pH 7.4` 혈중)과 hERG 차단(`pH 7.4` 심근세포)은 중성·생리적 pH 의존성이 강하다. 특히 BACE1 억제제 특유의 염기성 아민/아미딘 모티프는 pKa에 따라 BBB 유출(P-gp) 및 hERG 위험을 크게 좌우하므로 실험적 pKa 측정이 필요하다.
3. **강체 수용체 근사**: 5HU1(폐쇄형)과 4DJV(개방형) 2-상태 교차도킹으로 Tyr71 플랩 개폐와 촉매 Asp 양성자화 대안을 반영했으나, 유도 적합(induced-fit), 활성부위 보존 물분자(catalytic water), 용매화 자유에너지(MM-GBSA/FEP) 및 MD 동적 안정성은 미평가 상태이다.
4. **DILI·hERG·키랄성 안전성 한계**: 최종 `647`종 중 `DILI ≥ 0.5` 경고율이 `93.7%`(다만 Lockbox AUC `0.579`로 과다 양성 편향), `hERG ≥ 0.50` 비율이 `61.2%`(`Tier C1 51.4%`), 미지정 입체중심 중 큰 이성질체 점수 편차(`spread ≥ 0.5 pK`) 플래그가 `67`종(`10.4%`, `Tier C1 24`종 `16.4%`)에 달한다.
5. **표적 선택성 미평가**: BACE1과 높은 서열·구조 상동성을 지닌 **BACE2** 및 **Cathepsin D / E**에 대한 교차 도킹(선택성)은 본 연구 범위 밖으로 미수행되었다(임상 BACE1 억제제 탈락의 주요 독성 원인인 탈색소·망막 독성과 직결).

### 3.6 [MEDIUM] 재현성 · 문서·스키마 불일치 감사

| ID | 심각도 | 발견된 구체적 문제 | 근거 파일 / 위치 |
|---|---|---|---|
| **R1** | **HIGH** | ChEMBL Option C `185`종 중 Tier C1 **2종(`CHEMBL3946221` 8.0 nM, `CHEMBL3965121` 177 nM[대표 4번])**이 이미 ChEMBL 37에 인간 BACE1 IC50 실험 기록 보유 | `experiment/final_candidates_optionC/final_candidates_optionC_185.tsv`, `experiment/chembl_bace_ic50_raw.jsonl` |
| **R2** | **MEDIUM-HIGH** | `stage_matched_effect_sizes.tsv`에 다중검정 보정(`q_fdr`) 및 스캐폴드 군집 보정 미포함; `Tier C1 Max 2-State CNNaff`($p=0.035$)가 BH-FDR 후 비유의($q=0.659$) | `experiment/reinvent4_expansion/final_denovo_optionC/stage_matched_effect_sizes.tsv` |
| **R3** | **MEDIUM** | **`final_denovo_optionC_report.md` 8행 도킹 시드 오기**: `seed=42`로 기재되었으나 실제 실행 코드(`run_tier1_docking.py`, `run_4djv_crossdock.py`, `dock_denovo_tier1_5hu1.py`, `dock_denovo_union601_4djv.py`) 및 JSON 로그는 **100% 일관되게 `seed=20261213`** 사용 | `experiment/reinvent4_expansion/final_denovo_optionC/final_denovo_optionC_report.md#L8` |
| **R4** | **MEDIUM** | **`murcko_scaffold` 컬럼의 입체화학(`@`) 처리 불일치**: ChEMBL `185`종 컬럼에는 `@` 포함 스캐폴드 `9`종 존재, REINVENT4 `462`종은 비이성질체(`0`종). 단순 문자열 합집합은 `322`종으로 4종 과대계상되며, 표준 비이성질체 Murcko 통일 시 정확값은 **`318`종 (`146 + 172`)** | `final_candidates_optionC_185.tsv` vs `final_denovo_optionC.tsv` |
| **R5** | **MEDIUM** | **스키마 비대칭**: DeNovo 최종 테이블(`239`열)에 `warning_unreliable_reg_extrapolation` 및 `Platt 보정 확률(3열)` 부재 (ChEMBL `230`열에는 포함) | `build_denovo_final_optionC_package.py` vs `select_tier_candidates.py` |
| **R6** | **MEDIUM** | **환경 락파일 부재**: `bace-env`, `admet-gpu-env`, `reinvent4-gpu-env`용 `requirements.txt` / `environment.yml` 미저장 (`env_lockfiles_found = 0`); RDKit 패치 미세 차이 (`2026.09.2` vs `2026.09.3`) | 작업공간 루트 및 `experiment/` 전체 |
| **R7** | **MEDIUM** | **절대경로 하드코딩**: REINVENT4 설정 `.toml` **13개** 및 PyMOL `.pml` **2개**에 `C:\Users\DS\deep-learning` 로컬 경로 하드코딩 (타 PC/GitHub 복제 시 경로 치환 필요; Python `.py` 스크립트는 `Path(__file__)` 상대경로로 0건 하드코딩 — 우수) | `experiment/reinvent4_expansion/configs/**/*.toml`, `**/inspect_*rep4_in_pymol.pml` |
| **R8** | **LOW** | **출판용 PNG 39종 중 9종 DPI 메타데이터 누락**: Matplotlib 그림 30종은 모두 정확히 `300.0 × 300.0 DPI`이나, RDKit `MolsToGridImage` 8종 및 PIL 세로 합성판(`representative_4_combined_plate.png`, `4706×7882 px`)은 PNG 헤더에 `dpi` 태그가 `null` (고해상도 픽셀 자체는 정상) | `final_candidates_optionC/structures/*.png`, `final_denovo_optionC/structures/*.png`, `representative_4_combined_plate.png` |
| **R9** | **LOW** | **CUDA 비결정성 및 사전학습 GNN 매니페스트 부재**: GPU 병렬 연산(PyTorch/GNINA CUDA) 특성상 부동소수점 반올림 수준(`~1e-6`) 미세 변동 가능; 사전학습 GNN `.pth`의 원 학습 분할 기록 부재 | `models/bace/*.pth`, GPU 추론 파이프라인 전반 |

---

## 4. 최종 후보 647종 통합 요약 (`185` ChEMBL + `462` REINVENT4)

*(읽기 전용 메모리 집계 결과 — 신규 데이터셋 파일 미생성)*

### 4.1 계층 · 스캐폴드 · 미실험/재발견 구분 통합표

| 지표 | ChEMBL Option C (`n=185`) | REINVENT4 Option C (`n=462`) | **최종 통합 (`n=647`)** | **통합 Tier C1 핵심 (`n=146`)** | 통합 Tier C2 확장 (`n=501`) |
|---|---:|---:|---:|---:|---:|
| **총 후보 수** (`C1 ∩ C2 = 0`, `185 ∩ 462 = 0`) | `185` (`43` + `142`) | `462` (`103` + `359`) | **`647`** (`146` + `501`) | **`146`** (`43` + `103`) | **`501`** (`142` + `359`) |
| ├─ 미실험 신규 후보 / 기지 BACE1 재발견 | `183` / `2` (`C1`) | `462` / `0` | **`645` / `2`** | **`144` / `2`** | `501` / `0` |
| ├─ `C1_Flagship_OptionB_AND_Pareto` | 12 | 23 | **35** | 35 | — |
| ├─ `C1_OptionB_DualConfirmed` | 18 | 51 | **69** | 69 | — |
| ├─ `C1_Pareto_DualConfirmed` | 9 | 12 | **21** | 21 | — |
| ├─ `C1_4DJV_OpenFlap_Rescued` | 4 | 17 | **21** | 21 | — |
| └─ `C2_OptionB_ClosedFlap` / `C2_Pareto_ClosedFlap` | 87 / 55 | 321 / 38 | **408 / 93** | — | 408 / 93 |
| **고유 비이성질체 Murcko 스캐폴드 (비율)** | `146` (`0.789`) | `240` (`0.519`) | **`318` (`0.491`)**<br>*(공유 `68`, 신규 `+172`)* | **`86` (`0.589`)**<br>*(공유 `17`, C1신규 `+46`)* | — |
| **2-State Max `CNNaffinity` 중앙값 [IQR]** | `7.172` | `7.419` | **`7.342` [`7.107–7.582`]** | **`7.351` [`7.156–7.650`]** | `7.340` [`7.085–7.567`] |
| **5HU1 / 4DJV `CNNaffinity` 중앙값** | `7.169` / `6.653` | `7.408` / `6.699` | **`7.330` / `6.687`** | **`7.323` / `7.009`** | `7.332` / `6.614` |
| **5HU1 `LLE_CNN` / `LE_CNN` 중앙값** | `4.235` / `0.245` | `4.490` / `0.254` | **`4.446` / `0.251`** | **`4.522` / `0.249`** | `4.418` / `0.252` |
| **BACE1 3-GNN 평균 확률 / 3/3 합의율** | `0.525` / `79.5%` | `0.555` / `93.5%` | **`0.545` / `89.5%`** | **`0.549` / `95.2%`** | `0.544` / `87.8%` |
| **이중 상태 검증 (`Dual Confirmed`)** | `31` (`16.8%`) | `70` (`15.2%`) | **`101` (`15.6%`)** | **`101` (`69.2%`)** | `0` (`0.0%`) |
| **5HU1 / 4DJV 촉매 Asp (`≤ 3.5 Å`) 접촉률** | `81.1%` / `29.7%` | `89.6%` / `31.6%` | **`87.2%` / `31.1%`** | **`78.1%` / `66.4%`** | `89.8%` / `20.8%` |
| **5HU1 / 4DJV 양측 Asp (`Dual Asp`) 접촉률** | `15.1%` / `5.4%` | `16.2%` / `5.0%` | **`15.9%` / `5.1%`** | **`16.4%` / `14.4%`** | `15.8%` / `2.4%` |
| **`BBB_Martins` / `AMES` 중앙값** | `0.866` / `0.191` | `0.873` / `0.173` | **`0.870` / `0.178`** | **`0.863` / `0.181`** | `0.872` / `0.178` |
| **`hERG` 중앙값 / `hERG < 0.50` 저위험 비율** | `0.538` / `47.0%` | `0.571` / `35.5%` | **`0.565` / `38.8%` (`251`)** | **`0.510` / `48.6%` (`71`)** | `0.572` / `35.9%` (`180`) |
| **`QED` / `Ertl SA Score` / `MW` / `TPSA` 중앙값** | `0.703` / `3.045` / `407.8` / `81.5` | `0.728` / `2.978` / `408.4` / `81.2` | **`0.720` / `2.996` / `408.4` / `81.3`** | **`0.727` / `3.135` / `415.0` / `85.0`** | `0.718` / `2.965` / `405.5` / `79.7` |
| **`DILI ≥ 0.5` 경고율** | `94.6%` | `93.3%` | **`93.7%`** | `94.5%` | `93.4%` |
| **확정 입체화학 (`1 iso`) / 키랄 플래그 (`spread ≥ 0.5`)** | `78.9%` / `18` (`9.7%`) | `68.8%` / `49` (`10.6%`) | **`71.7%` / `67` (`10.4%`)** | **`60.3%` / `24` (`16.4%`)** | `75.0%` / `43` (`8.6%`) |

### 4.2 최종 통합 Tier C1 (`146`종) 2-State 최대 친화도 상위 10종 (모두 REINVENT4 신규)

| 순위 | 출처 | 후보 ID | 세부 계층 | Max 2-State `CNNaff` | 5HU1 `CNNaff` | 4DJV `CNNaff` | 5HU1 `LLE` | `hERG` | `BBB` | `SA` |
|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | REINVENT4 | `DENOVO_21556` | `C1_Pareto_DualConfirmed` | `8.238` | `8.238` | `7.322` | `3.991` | `0.737` | `0.901` | `2.753` |
| 2 | REINVENT4 | `DENOVO_09532` | `C1_Pareto_DualConfirmed` | `8.168` | `8.168` | `6.930` | `5.045` | `0.666` | `0.850` | `3.196` |
| 3 | REINVENT4 | `DENOVO_03263` | `C1_Flagship_OptionB_AND_Pareto` | `8.154` | `8.154` | `7.018` | `5.350` | `0.639` | `0.847` | `3.609` |
| 4 | REINVENT4 | `DENOVO_12651` | `C1_Flagship_OptionB_AND_Pareto` | `8.146` | `8.146` | `6.510` | `5.029` | **`0.324`** | `0.780` | `3.467` |
| 5 | REINVENT4 | `DENOVO_11527` | `C1_Flagship_OptionB_AND_Pareto` | `8.144` | `8.144` | `6.329` | `5.367` | `0.715` | `0.886` | `2.871` |
| 6 | REINVENT4 | `DENOVO_13428` | `C1_Flagship_OptionB_AND_Pareto` | `8.069` | `8.069` | `6.384` | `5.266` | **`0.463`** | `0.795` | `3.236` |
| 7 | REINVENT4 | `DENOVO_21467` | `C1_OptionB_DualConfirmed` | `8.025` | `8.025` | `6.889` | `4.462` | `0.633` | `0.946` | `2.910` |
| 8 | REINVENT4 | `DENOVO_03266` | `C1_OptionB_DualConfirmed` | `8.006` | `8.006` | `7.042` | `5.202` | `0.691` | `0.864` | `3.544` |
| 9 | REINVENT4 | `DENOVO_04278` | `C1_Flagship_OptionB_AND_Pareto` | `7.994` | `7.994` | `7.070` | `5.621` | **`0.340`** | `0.822` | `3.310` |
| 10 | REINVENT4 | (ChEMBL 최고 Tier C1 참조: `CHEMBL5925403` `7.937`, `CHEMBL4209360` `7.902`) | — | — | — | — | — | — | — | — |

---

## 5. 최종 보고서용 핵심 수치 · 그림 · 표 · 원본 파일 경로 색인

### 5.1 핵심 출판용 그림 (300 DPI 검증 완료, 총 39종 중 주요 11종)

| 보고서 배치 | 그림 파일 경로 | 해상도 / DPI | 핵심 내용 |
|---|---|---|---|
| **Fig 1 (ADMET 52)** | [fig_S1_core_admet_spotlight.png](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_S1_core_admet_spotlight.png) | `5520×4125` / 300 | 7개 코호트 핵심 ADMET 분포 및 임계값 경계 |
| **Fig 2 (CNS 정렬)** | [fig_S2_filtering_shift_and_cns_alignment.png](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_S2_filtering_shift_and_cns_alignment.png) | `4881×4655` / 300 | 필터링 전후 KS 이동량 및 CNS 승인 약물 정렬도 |
| **Fig 3 (분포 한계)** | [fig_S3_bimodality_valleys_and_outliers.png](file:///C:/Users/DS/deep-learning/experiment/admet_52_distribution_analysis/figures/fig_S3_bimodality_valleys_and_outliers.png) | `4770×2067` / 300 | PAMPA 이봉성 계곡 및 분포 기반 임계값 한계 |
| **Fig 4 (ChEMBL 185)** | [optionC_185_landscape_summary.png](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/visualizations/optionC_185_landscape_summary.png) | `4920×1590` / 300 | ChEMBL Option C `185`(`C1 43` + `C2 142`) 2-상태 지형 |
| **Fig 5 (ChEMBL 대표4)** | [representative_4_combined_plate.png](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/visualizations/representative_4_combined_plate.png) | `4706×7882` / *(DPI 미기록)* | ChEMBL 대표 4종 3D 5HU1/4DJV 결합 *(Rep4 `CHEMBL3965121` 기지 177 nM 명시 필요)* |
| **Fig 6 (RL 학습곡선)** | [fig_P1_rl_learning_curves_and_track_efficiency.png](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/figures/fig_P1_rl_learning_curves_and_track_efficiency.png) | `4560×3180` / 300 | Track A1/A2/B1/B2/C 본 RL 학습 곡선 및 생성 효율 |
| **Fig 7 (화학공간 확장)** | [fig_P2_chemical_space_expansion_pca_and_scaffolds.png](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/figures/fig_P2_chemical_space_expansion_pca_and_scaffolds.png) | `4620×2040` / 300 | Morgan PCA 화학 공간 확장 및 스캐폴드 신규성 |
| **Fig 8 (DeNovo 5HU1)** | [fig_D1_denovo_5hu1_docking_analysis.png](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/figures/fig_D1_denovo_5hu1_docking_analysis.png) | `4620×3180` / 300 | 신규 Tier 1 `2,758` vs ChEMBL `4,367` 5HU1 분포·Joint Pareto |
| **Fig 9 (DeNovo 4DJV)** | [fig_F1_denovo_5hu1_vs_4djv_crossdock_landscape.png](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/visualizations/fig_F1_denovo_5hu1_vs_4djv_crossdock_landscape.png) | `5130×1711` / 300 | 신규 `601` 4DJV 교차도킹·충돌 해소·Option C `462` 지형 |
| **Fig 10 (효과크기·Pareto)** | [fig_F2_stage_matched_comparison_and_effect_sizes.png](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/visualizations/fig_F2_stage_matched_comparison_and_effect_sizes.png) | `4800×3300` / 300 | 동일 단계 비교, Cliff's δ/Cohen's h 포레스트, Joint Pareto 84.5% |
| **Fig 11 (DeNovo 대표4)** | [fig_F3_denovo_top4_representative_binding_plate.png](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/visualizations/fig_F3_denovo_top4_representative_binding_plate.png) | `4950×5160` / 300 | 신규 Tier C1 대표 4종 2D 구조 및 3D 5HU1/4DJV 결합 |
| *(보조 14종)* | `experiment/admet_52_distribution_analysis/figures/fig_{hist_kde,boxplot}_G1..G7_*.png` | 300 DPI | ADMET 기본 52개 전체 분포 (그룹 G1~G7) |

### 5.2 핵심 원본 데이터 테이블 및 매니페스트 경로

- **ChEMBL 전처리·GNN·ADMET**: [chembl_ro5_filter_summary.json](file:///C:/Users/DS/deep-learning/experiment/chembl_ro5_filter_summary.json), [chembl_bace_external_validation_summary.json](file:///C:/Users/DS/deep-learning/experiment/chembl_bace_external_validation_summary.json), [bace_full_prediction_summary.json](file:///C:/Users/DS/deep-learning/experiment/bace_full_prediction_summary.json), [admet_external_validation_summary.json](file:///C:/Users/DS/deep-learning/experiment/admet_external_validation/admet_external_validation_summary.json), [bace_admet_tier_selection_summary.json](file:///C:/Users/DS/deep-learning/experiment/bace_admet_tier_selection_summary.json), [bace_admet_tier1_candidates.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/bace_admet_tier1_candidates.tsv.gz)
- **도킹 검증 및 ChEMBL Option C (`185`)**: [gate1_redocking_summary.json](file:///C:/Users/DS/deep-learning/experiment/docking_prep/gate1_redocking/gate1_redocking_summary.json), [gate2_gate3_validation_summary.json](file:///C:/Users/DS/deep-learning/experiment/docking_prep/gate3_results/gate2_gate3_validation_summary.json), [tier1_5HU1_ASP289H_summary.json](file:///C:/Users/DS/deep-learning/experiment/tier1_docking_5HU1_ASP289H/tier1_5HU1_ASP289H_summary.json), [tier1_4DJV_crossdock_summary.json](file:///C:/Users/DS/deep-learning/experiment/tier1_crossdock_4DJV/tier1_4DJV_crossdock_summary.json), [final_candidates_optionC_185.tsv](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/final_candidates_optionC_185.tsv), [final_tierC1_core_43.tsv](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/final_tierC1_core_43.tsv), [final_candidates_integrity_summary.json](file:///C:/Users/DS/deep-learning/experiment/final_candidates_optionC/final_candidates_integrity_summary.json)
- **REINVENT4 생성·도킹 및 DeNovo Option C (`462`)**: [env_and_seeds_manifest.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/manifests/env_and_seeds_manifest.json), [priors_sha256_manifest.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/manifests/priors_sha256_manifest.json), [scoring_bridge_verification.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/manifests/scoring_bridge_verification.json), [integrated_production_summary.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/evaluation/integrated_production_summary.json), [denovo_5HU1_ASP289H_summary.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/docking_5HU1_ASP289H/denovo_5HU1_ASP289H_summary.json), [denovo_4DJV_union601_summary.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/crossdock_4DJV/denovo_4DJV_union601_summary.json), [final_denovo_optionC.tsv](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/final_denovo_optionC.tsv), [final_denovo_tierC1_core.tsv](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/final_denovo_tierC1_core.tsv), [stage_matched_effect_sizes.tsv](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/stage_matched_effect_sizes.tsv), [final_denovo_optionC_integrity_and_stats.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/final_denovo_optionC_integrity_and_stats.json)

---

## 6. 발견된 문제별 수정 필요 사항 및 권고 조치 (Action Plan)

*(본 감사에서는 기존 파일을 수정하지 않았으며, 추후 GitHub 정리 및 최종 보고서 작성 단계에서 아래 우선순위대로 반영 권고)*

| 우선순위 | 항목 | 구체적 수정 / 반영 방안 | 대상 단계 |
|---|---|---|---|
| **P1 (필수)** | **ChEMBL 185 내 기지 BACE1 실험 활성 2종 명시** | 최종 보고서·표·그림 주석에 `CHEMBL3946221` (`8.0 nM`, GNN 보정셋 포함)과 `CHEMBL3965121` (`177 nM`, 맹검 4DJV 구출, Rep #4)을 "후향적 양성 검증 재발견 2종"으로 명시하고, 미실험 최종 후보를 **`645`종(`183+462`)**으로 정확 구분 | 최종 보고서 |
| **P1 (필수)** | **통계 보정(BH-FDR·스캐폴드 군집) 및 RL 순환성 구분** | 보고서 통계표에 BH-FDR `q`-value 및 스캐폴드 중앙값 민감도 결과 병기; `Tier C1 Max 2-State CNNaff`($q=0.659$) 및 `QED`($p_{\text{scaf}}=0.893$) 과장 해석 금지; 2D(In-Loop) vs 3D(Out-of-Loop) 명확 분리 | 최종 보고서 |
| **P1 (필수)** | **AD 현실·한계 및 과해석 방지 섹션 반영** | ChEMBL `80.0%`·DeNovo `84.6%`의 MoleculeNet 기준 Low AD 비율, Lockbox 도킹 AUC(`0.627`/`0.656`), pH 5.0 vs 7.4, BACE2/CatD 선택성 미평가, DILI/hERG/키랄 플래그를 Limitations 절에 정직하게 명시 | 최종 보고서 |
| **P2 (권장)** | **문서 오기 및 스캐폴드 표기 통일** | `final_denovo_optionC_report.md` 8행 `seed=42` → `seed=20261213` 정정; 최종 647종 통합 스캐폴드는 표준 비이성질체 Murcko 기준 **`318`종(`146 + 172`)**으로 통일 인용 | 최종 보고서 / 문서 정리 |
| **P2 (권장)** | **재현성 패키지 보강 (GitHub 정리 시)** | 3개 가상환경 `pip freeze` 락파일(`requirements_{bace,admet_gpu,reinvent4_gpu}.txt`) 및 Docker digest(`sha256:9da3dc61eef2...`) 저장; `.toml` 13개·`.pml` 2개의 `C:\Users\DS\deep-learning` 절대경로를 상대경로 템플릿화 | GitHub 정리 |
| **P3 (선택)** | **스키마 정렬 및 PNG DPI 메타데이터 보강** | 필요 시 `647`종 통합 배포용 메타 테이블 생성 시 `warning_unreliable_reg_extrapolation`, `Platt 확률`, 통일 비이성질체 `murcko_scaffold` 컬럼 정렬; `representative_4_combined_plate.png` 등 9종 PNG에 `dpi=(300, 300)` 헤더 부여 | GitHub 정리 / 최종 패키징 |
