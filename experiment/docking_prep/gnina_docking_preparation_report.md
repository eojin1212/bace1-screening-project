# Tier 1 후보 4,367개 대상 GNINA 분자 도킹 준비 보고서

작성일: 2026-12-13  
비고: Tier 1 후보 4,367개 전체를 대상으로 임의 축소 없이 준비했으며, 아직 도킹은 실행하지 않았다.

---

## 1. 인간 BACE1 실험 단백질 구조 선정 및 근거

RCSB PDB에서 야생형 인간 BACE1(`Homo sapiens`, UniProt `P56817`, 변이 0건) 공결정 X-ray 구조 5종을 다운로드(`experiment/docking_prep/raw_pdb/`)해 해상도, `R-work`/`R-free`, Chain A 내부 결손 루프, altloc 수, Tyr71 flap 개폐 상태를 직접 점검했다.

| PDB | 해상도 | R-work / R-free | 공결정 리간드 | Chain A 내부 결손 잔기 | Altloc (A) | Flap 거리 (`Tyr132[71] OH–Asp93[32] CG`) | 선정 평가 |
|---|---:|---:|---|---:|---:|---:|---|
| **`5HU1`** | **1.50 Å** | **0.185 / 0.201** | **Verubecestat (`66F`, MK-8931, Ki 2.2 nM)** | 3개 (`Val373–Thr375`, 리간드에서 **18.25–23.32 Å 원거리**) | **1** | **7.53 Å (Closed)** | **주 수용체(Primary) 선정** |
| **`4DJV`** | **1.73 Å** | 0.195 / 0.224 | Biphenyl-iminohydantoin (`0KM`) | **0개 (완전 연속)** | **0** | **10.59 Å (Open, +3.06 Å)** | **보조 수용체(Flap-open 교차 검증) 추천** |
| `4YBI` | 1.84 Å | 0.180 / 0.223 | LY2811376 (`4B2`) | 1개 (`Thr314`) | 7 | 7.63 Å (Closed) | `5HU1` 대비 해상도·altloc 열세 |
| `6EJ2` | 1.46 Å | 0.208 / 0.232 | Atabecestat 계열 (`B7E`) | **32개** (대규모 루프 결손) | 4 | 비표준 번호 (`385..793`) | 내부 결손 과다로 제외 |
| `4B70` | 1.60 Å | 0.245 / 0.281 | Aminoimidazole (`WM9`) | **13개** | 5 | 7.53 Å (Closed) | `R-free` 정밀도 열세로 제외 |

### 주 수용체 `5HU1` (및 보조 `4DJV`) 선택 근거
1. **최고 수준의 결정 품질**: `5HU1`은 해상도 **1.50 Å**, `R-free = 0.201`로 후보 5종 중 가장 정밀하며 야생형(변이 0)이다. Chain A 내부 결손 3잔기(`Val373–Thr375`)는 공결정 리간드에서 18.25–23.32 Å 떨어진 표면 루프로 결합 부위에 영향이 없다.
2. **임상 비펩타이드 소분자 적합성**: 공결정 리간드 **Verubecestat (MK-8931, `66F`; Scott et al., 2016, *J. Med. Chem.* 59:10435–10450)**는 임상 3상까지 진입한 대표적 비펩타이드 소분자 BACE1 억제제(`MW 409.4 Da`, `TPSA 85.4 Å²`)로, 본 과제 Tier 1 후보 4,367개의 중앙 물성(`MW 398.5 Da`, `TPSA 75.6 Å²`)과 크기·약물성이 잘 일치한다.
3. **Flap 유연성 보완 (`4DJV`)**: BACE1은 `Tyr71` flap이 리간드 부피에 따라 개폐되므로, closed-flap `5HU1`(7.53 Å)을 주 수용체로 쓰되, 동일 잔기 번호 체계·결정 좌표계이면서 내부 결손이 0개인 open-flap `4DJV`(10.59 Å)를 상위 후보 교차 검증(또는 ensemble docking) 수용체로 활용하면 Tyr71 충돌에 따른 위음성을 보완할 수 있다.

---

## 2. 결합 부위(Binding Site) 정의 (`5HU1` Chain A 실측)

- **잔기 번호 체계 주의**: `5HU1`과 `4DJV`는 전구체 UniProt `P56817` 번호를 사용하므로 **`PDB 번호 − 61 = 성숙(mature) BACE1 번호`**에 해당한다(`ASP93 = Asp32`, `ASP289 = Asp228`, `TYR132 = Tyr71`).
- **핵심 결합 잔기 (`66F` 기준 4.5 Å 이내 실측)**:
  - **촉매 다이애드 (Catalytic dyad)**: `ASP93 (Asp32)` (`OD2` 2.65 Å, `OD1` 2.91 Å), `ASP289 (Asp228)` (`OD2` 2.84 Å, `OD1` 2.97 Å) — 억제제 염기성 작용기와 직접 수소결합·염다리 형성(촉매 물분자 치환).
  - **Flap 게이트키퍼**: `TYR132 (Tyr71)` (3.25 Å), `GLN134 (Gln73)` (3.24 Å).
  - **S1/S3 소수성 포켓 및 10s 루프**: `LEU91 (Leu30)`, `PHE169 (Phe108)`, `ILE171 (Ile110)`, `TRP176 (Trp115)`, `ILE179 (Ile118)`, `LYS70–GLY74 (Lys9–Gly13)` (`SER71` 2.85 Å).
  - **S2'/백본 수소결합 축**: `GLY95 (Gly34)`, `SER96 (Ser35)`, `SER290 (Ser229)`, `GLY291 (Gly230)` (3.06 Å), `THR292–THR293 (Thr231–Thr232)`, `ALA396 (Ala335)`.
- **도킹 탐색 박스**:
  - `5HU1` Chain A `66F` 중심 `[24.89, 10.42, 21.86]`, 리간드 외접 크기 `[11.13, 4.37, 6.46] Å`.
  - GNINA `--autobox_ligand 5HU1_66F.sdf --autobox_add 4` 적용 시 `19.1 × 12.4 × 14.5 Å`, `--autobox_add 6` 적용 시 `23.1 × 16.4 × 18.5 Å` → redocking 검증에서 `add 4` vs `add 6`을 비교해 확정한다.

---

## 3. 양성 대조군 및 활성·비활성 대조 세트

1. **동종(Cognate) Redocking 대조군**: `5HU1` 공결정 **Verubecestat (`66F`)** (및 보조 `4DJV` 공결정 `0KM`) — 결정 좌표 편향을 없애기 위해 SMILES에서 새로 3D 생성한 구조로 도킹.
2. **임상 소분자 교차 도킹(Cross-docking) 양성 대조군 (6종)**:
   - **Verubecestat (MK-8931)** (Phase 3, Ki 2.2 nM), **Lanabecestat (AZD3293)** (Phase 3, Ki 0.4 nM), **Atabecestat (JNJ-54861911)** (Phase 2/3), **Elenbecestat (E2609)** (Phase 3), **Umibecestat (CNP520)** (Phase 2/3), **LY2811376** (Phase 1, `4YBI`).
3. **활성 vs 비활성 변별(Enrichment) 검증 대조군**:
   - 기존 확보한 `experiment/chembl_bace_external_validation.tsv` (5,880개)에서 물성(MW/logP/TPSA)을 유사하게 맞춘 **활성(`pIC50 ≥ 7`) 30~50개 + 비활성(`pIC50 ≤ 6`) 30~50개** 표본을 구성해, GNINA `CNNscore`, `CNNaffinity`, `CNN_VS`(`CNNscore × CNNaffinity`), `minimizedAffinity(Vina)` 중 실제 BACE1 활성 변별력이 가장 우수한 점수를 검증한다.

---

## 4. 단백질 및 리간드 전처리 방법

### 4-1. 단백질 전처리 (`5HU1` Chain A, 및 보조 `4DJV` Chain A)
1. **구조 정제**: Chain A만 추출, altloc은 최상위 점유율(`A`)만 보존, 공결정 리간드(`66F`) 별도 SDF로 분리, 비촉매 물분자·이온·결정화 첨가물 제거(Verubecestat 결합 시 촉매 물분자가 치환되므로 dry receptor를 기본으로 하고, 필요 시 flap 보존 물분자 영향은 redocking에서 확인).
2. **촉매 다이애드 양성자화 (핵심 단계)**:
   - BACE1은 산성 엔도좀(**pH 4.5–5.5**)에서 작동하므로 결합 상태에서 `Asp32`/`Asp228`(`ASP93`/`ASP289`)의 **단일 양성자화(monoprotonated: 1개 중성 ASH + 1개 음이온 ASP⁻)**가 필수적이다.
   - `OpenBabel` / `PROPKA`로 pH 5.0 기준 수소 첨가 후, **주 상태(`ASP93` 양성자화 + `ASP289` 탈양성자화)**와 **역 호변상태(`ASP93⁻` + `ASP289` 양성자화)** 및 **이중 탈양성자화(`ASP93⁻/ASP289⁻`)** 3가지 상태를 redocking 검증에서 직접 비교해 RMSD·수소결합 재현이 최적인 수용체를 확정한다.
   - GNINA v1.3.3은 명시적 수소가 포함된 `.pdb` / `.pdbqt`를 직접 입력받는다.

### 4-2. 리간드 전처리 (Tier 1 전체 4,367개 — 임의 축소 없음)
Tier 1 4,367개 입력 리간드를 사전 프로파일링한 결과:
- **중원자 수**: 중앙값 **28개** (IQR 26–30, 최대 37)
- **회전 가능 결합 수**: 중앙값 **4개** (IQR 3–5, p95 7, 최대 11) → 탐색 공간 양호
- **입력 형식전하 ≠ 0**: **0건** (모두 중성 canonical SMILES)
- **미지정 입체중심 보유 화합물**: **907개 (20.8%)** (1개 721건, 2개 158건, ≥3개 28건; 나머지 3,460개 = 79.2%는 완전 지정)

전처리 절차:
1. **이온화/양성자화 (pH 5.0–5.5 / 7.4 점검)**: BACE1 활성부위(pH 4.5–5.5)에서 아미딘·아미노티아진·아민 등 염기성 warhead가 양성자화(+1)되어 `Asp32/Asp228`과 염다리를 형성하므로, 컨테이너 내 `obabel -p 5.0` (및 pH 7.4 비교)으로 생리·엔도좀 이온화 상태를 부여한다(양성 대조군 redocking으로 pH 5.0 vs 7.4 확인).
2. **입체화학 처리 (임의 탈락 없음)**:
   - 지정된 입체중심(3,460개)은 원 키랄성을 100% 유지한다.
   - 미지정 입체중심 907개는 거울상이성질체 편향을 방지하기 위해 **최대 4개 입체이성질체 열거**(1개 미지정→2종, 2개→4종, ≥3개→최대 4종 대표) 후 도킹하여 `chembl_id`당 최고 점수를 집계한다(총 리간드 인스턴스 약 5,600개; 단일 대표 3D 대비 소요 시간 약 +28% 증가 수준).
3. **3D 좌표 생성 및 최소화**: RDKit **ETKDGv3** (고정 seed, 실패 시 `useRandomCoords=True` 폴백) → **MMFF94s** 에너지 최소화(미지원 원자종 UFF 폴백) → 결합·키랄성 무결성 검증 → 다중 분자 **SDF** 출력.

---

## 5. GNINA 설치·GPU 실행 가능 여부 및 예상 계산 시간

### 5-1. 실행 환경 확인 결과 (즉시 GPU 실행 가능)
- **Docker Desktop (`v29.7.2`, WSL2 백엔드) + `nvidia-container-runtime`** 정상 가동 중, C 드라이브 여유 공간 **150+ GB**.
- 최신 공식 이미지 **`gnina/gnina:v1.3.3`** (PyTorch 백엔드, CUDA 12.6, 2026-06-30 빌드, 23.6 GB)이 **이미 로컬에 설치되어 있음**.
- `docker run --rm --gpus all gnina/gnina:v1.3.3` 직접 실행 검증 완료:
  - GPU: **`NVIDIA GeForce RTX 4060, 8188 MiB, 610.88`** 정상 인식
  - GNINA: **`gnina v1.3.3 master:6fe1ce2`** 정상 동작
  - 컨테이너 내 `/usr/local/bin/obabel` 및 `/usr/bin/python3` 포함

### 5-2. 예상 계산 시간 (Tier 1 4,367개 전체; 입체이성질체 열거 시 ~5,600 인스턴스)
GNINA v1.3.3 (PyTorch 백엔드, `--exhaustiveness 8`, `--num_modes 9`, `--cnn_scoring rescore` 기본값) + RTX 4060 + 20코어 CPU 기준:

| 실행 모드 | 예상 리간드당 시간 | 4,367개 (단일 3D) | ~5,600 인스턴스 (미지정 입체 열거) | 비고 |
|---|---:|---:|---:|---|
| **`default` CNN 앙상블 (단일 프로세스)** | ~1.5 – 4.0초 | 약 1.8 – 4.9시간 | 약 2.3 – 6.2시간 | 최고 정확도 기준 |
| **`default` CNN 앙상블 (GPU 병렬 2–4 워커)** | 실효 ~0.8 – 2.0초 | **약 1.0 – 2.4시간** | **약 1.2 – 3.1시간** | 8 GB VRAM + 20코어 활용 최적화 |
| **`--cnn fast` (지식증류 고속 모델)** | ~0.5 – 1.5초 | 약 0.6 – 1.8시간 | 약 0.8 – 2.3시간 | 정확도·속도 비교 후 선택 가능 |

- 정확한 소요 시간과 최적 병렬 워커 수(VRAM 점유)는 전체 실행 전 **redocking + 60~100개 대조군 파일럿**에서 실측해 확정한다.
- 전체 실행은 기존 스크립트들과 동일하게 **100–200개 단위 재개 가능 shard + `manifest.json` SHA-256 검증** 구조로 설계해 중단 시 즉시 재개 가능하도록 한다.

---

## 6. Redocking 및 사전 검증 계획 (전체 4,367개 실행 전 필수 게이트)

1. **Gate 1 — 동종 Redocking (`5HU1` `66F` & `4DJV` `0KM`)**:
   - SMILES에서 새로 생성한 3D 리간드를 도킹해 촉매 다이애드 양성자화 3종(`ASP93H/ASP289⁻` vs `ASP93⁻/ASP289H` vs `ASP93⁻/ASP289⁻`), 박스 버퍼(`--autobox_add 4` vs `6`), CNN 모델(`default` vs `fast`)을 비교.
   - **통과 기준**: Top-1(또는 Top-3) 대칭 보정 중원자 **RMSD ≤ 2.0 Å** (목표 ≤ 1.5 Å) 및 `ASP93`/`ASP289` 핵심 수소결합 재현.
2. **Gate 2 — 임상 BACE1 억제제 6종 Cross-docking**:
   - Verubecestat, Lanabecestat, Atabecestat, Elenbecestat, Umibecestat, LY2811376을 도킹해 양성 대조군의 `CNNscore`, `CNNaffinity`, `CNN_VS`, `minimizedAffinity` 기준 분포 확보.
3. **Gate 3 — ChEMBL 활성/비활성 변별 검증 및 RTX 4060 처리량 실측**:
   - `chembl_bace_external_validation.tsv`에서 물성 매칭된 활성(`pIC50 ≥ 7`) 30~50개 + 비활성(`pIC50 ≤ 6`) 30~50개 도킹으로 BACE1 활성 변별 ROC-AUC·상위 농축도(EF)를 평가하고, `CNN_VS` vs `CNNaffinity` vs `Vina` 중 최적 순위 지표를 확정하며, 4,367개 전체 소요 시간을 실측 산정.

---

## 7. 준비된 파일
- `experiment/docking_prep/raw_pdb/{5HU1,6EJ2,4B70,4DJV,4YBI}.pdb`: 품질·결손·flap 비교를 위해 다운로드한 인간 BACE1 결정 구조 원본
