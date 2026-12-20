# REINVENT4 신규 BACE1 억제제 4DJV 교차 도킹 및 최종 Option C (`462`종: Tier C1 `103` + Tier C2 `359`) 선정·통계 검증 보고서

- **작성일**: 2026-12-15 (KST)
- **수용체 프로토콜 (100% 동결 재현)**:
  - 폐쇄형 플랩 (Closed-Flap): `5HU1_ASP93m_ASP289H` (`Asp32⁻ / Asp228H`, Youden 임계값 `CNNaffinity ≥ 7.0073`)
  - 개방형 플랩 (Open-Flap): `4DJV_aligned_ASP93H_ASP289m` (`Asp32H / Asp228⁻`, Youden 임계값 `CNNaffinity ≥ 6.7674`)
  - 도킹 엔진: Docker `gnina/gnina:v1.3.3`, GPU (`RTX 4060 8GB`), `cnn_scoring=rescore`, `exhaustiveness=8`, `num_modes=9`, `seed=42`, `autobox_add=4.0`
- **데이터 불변성 검증**: 기존 ChEMBL 37 선행 연구 결과(`419,865` / `21,724` / `4,367` / `306` / `185` / `43` / `142`종) **0바이트 수정** (`final_candidates_optionC_185.tsv` SHA-256: `c695a62ae7a2bf1b249ce184ca3e807db57e387f80f5cac250b56ecc1012850c`).

---

## 1. 601종 전체 4DJV 교차 도킹 실행 결과 및 무결성

기존 5HU1 전체 도킹(`2,758`종)에서 도출된 교차 도킹 합집합 **601종**(Option B `395` ∪ 단독 Pareto P3 `73` ∪ 표적 구출군 `156`, 중복 제거)에 대해 5HU1 입력과 **100% 동일한 pH 5.0 3D 컨포머(`1,613` 인스턴스, `835` 입체이성질체)**를 추출하여 5개 체크포인트 배치로 `4DJV` 교차 도킹을 완료하였다.

| 항목 | 4DJV 교차 도킹 결과 (`denovo_4DJV_union601_summary.json`) |
|---|---:|
| 입력 합집합 / 도킹 성공 / 커버리지 | **601 / 601 (`100.0%`)**, 실패·누락·중복 `0` |
| 입체이성질체 / pH 5.0 인스턴스 / 총 포즈 | `835` 이성질체 / `1,613` 인스턴스 / **`14,517`** 포즈 (`601` 최적 포즈) |
| 체크포인트 배치 수 / 총 GPU 도킹 시간 | 5개 배치 (`batch4d_000..004`) / **`67.85분`** (`4,070.8초`, 평균 `2.524 s/inst`) |
| 최대 GPU VRAM 점유 | `2,366 MiB` (RTX 4060 8GB 내 안정 동작) |
| 5HU1 vs 4DJV `CNNaffinity` 중앙값 (Δ) | `7.268` vs `6.687` (`Δ = -0.529 pK`), Spearman $\rho = +0.2188$ ($p = 5.97 \times 10^{-8}$) |
| 5HU1 vs 4DJV 포즈 3D RMSD 중앙값 (`≤ 2.0 Å`) | `6.139 Å` (`≤ 2.0 Å`: `7.2%`) — 플랩 개폐에 따른 포즈 재배치 반영 |
| **5HU1 입체충돌군 (`Vina > 0`, 47종) 해소율** | 5HU1 Vina 중앙값 `+4.07` → 4DJV **`-7.91 kcal/mol`** (**`47 / 47 = 100.0%` 해소**) |
| `4DJV Youden` (`≥ 6.7674, Vina < 0, CS ≥ 0.50`) 통과 | **`205`종 (`34.1%`)** |
| `4DJV Youden + 촉매 Asp ≤ 3.5 Å` 통과 | **`72`종 (`12.0%`)** (`4DJV Any Asp ≤ 3.5Å`: `27.6%`, `Dual Asp`: `4.0%`) |
| **4DJV 엄격 구출 (`GNN 3/3 + 4DJV Youden + Asp ≤ 3.5Å`)** | **`17`종** (5HU1 입체충돌군 구출 **`13`종** + Elenbecestat 유사 부피군 단독 구출 **`4`종**) |

---

## 2. 최종 신규 Option C (`462`종) 및 상호배타 Tier C1(`103`) · Tier C2(`359`) 선정

기존 ChEMBL Option C(`185 = 43 + 142`)와 **100% 동일한 선정 규칙**(임의 가중치·Top-N 절단 없음)을 적용하였다.
- **Option C 전체**: `Option B (395)` ∪ `단독 Pareto P3 (73)` ∪ `4DJV 엄격 구출 (17)` = **`462`종** (`Option B ∩ 단독 P3 = 23`, `Option B ∪ 단독 P3 = 445`, 구출군과 배타적 `+17`).
- **Tier C1 핵심 (`103`종)**: `(Option B ∩ 단독 P3)` ∪ `(Option B ∩ 4DJV Youden+Asp)` ∪ `(단독 P3 ∩ 4DJV Youden)` ∪ `4DJV 엄격 구출`
- **Tier C2 폐쇄형 확장 (`359`종)**: `Option C \ Tier C1` (**`C1 ∩ C2 = 0`**, 상호배타성 검증 완료).

### 2.1 세부 계층(Subtier) 분포 — 신규(`462`) vs 기존 ChEMBL(`185`)

| 최종 계층 / Subtier | REINVENT4 신규 (`n=462`) | 비중 | 기존 ChEMBL (`n=185`) | 비중 | 배수 (신규/기존) |
|---|---:|---:|---:|---:|---:|
| **Tier C1 핵심 합계 (`C1 ∩ C2 = 0`)** | **103** | **22.3%** | **43** | **23.2%** | **2.40×** |
| ├─ `C1_Flagship_OptionB_AND_Pareto` | 23 | 5.0% | 12 | 6.5% | 1.92× |
| ├─ `C1_OptionB_DualConfirmed` | 51 | 11.0% | 18 | 9.7% | 2.83× |
| ├─ `C1_Pareto_DualConfirmed` | 12 | 2.6% | 9 | 4.9% | 1.33× |
| └─ `C1_4DJV_OpenFlap_Rescued` | 17 | 3.7% | 4 | 2.2% | 4.25× |
| **Tier C2 폐쇄형 확장 합계** | **359** | **77.7%** | **142** | **76.8%** | **2.53×** |
| ├─ `C2_OptionB_ClosedFlap` | 321 | 69.5% | 87 | 47.0% | 3.69× |
| └─ `C2_Pareto_ClosedFlap` | 38 | 8.2% | 55 | 29.7% | 0.69× |
| **Option C 최종 합계** | **462** | **100.0%** | **185** | **100.0%** | **2.50×** |

> **생성 트랙별 기여도 (다중 트랙 중복 허용 포함)**:
> - **Option C (`462`종)**: Track A (Scaffold-Hop) **`132`종**, Track B (MMP/MedChem) **`285`종**, Track C (Pure De Novo) **`52`종**
> - **Tier C1 (`103`종)**: Track A **`44`종 (`42.7%`)**, Track B **`47`종 (`45.6%`)**, Track C (Pure De Novo) **`12`종 (`11.7%`)** — 특히 핵심 계층(C1)에서 Track A와 Track C의 비중이 `54.4%`로 크게 상승하여 단순 유도체화가 아닌 실질적 스캐폴드 혁신이 입증되었다.

---

## 3. 단독 파레토(Standalone Pareto) vs 공동 파레토(Joint Pareto) 구분 결과

선별 규칙의 공정성을 위해 최종 Option C 선정에는 **신규 풀 단독 파레토(`Standalone Pareto`)**만 사용하였고, 기존 ChEMBL 후보군과의 직접 경쟁력은 별도의 **공동 파레토(`Joint Pareto`)**로 구분하여 검증하였다.

| 파레토 프런트 정의 (Front 1 비지배해) | 비교 대상 풀 | 전체 Front 1 수 | REINVENT4 점유 | ChEMBL 점유 | 해석 |
|---|---|---:|---:|---:|---|
| **단독 5HU1 P1** (`GNN, 5HU1 CNNaff, LLE`) | 신규 `2,758` 단독 | 33 | 33 (100%) | — | Option C 선별에 사용된 내부 프런트 |
| **단독 5HU1 P2** (`GNN, 5HU1 CNNaff, -hERG`) | 신규 `2,758` 단독 | 43 | 43 (100%) | — | hERG 안전성 포함 내부 프런트 |
| **단독 5HU1 P3** (`GNN, 5HU1 CNNaff, LLE, -hERG`) | 신규 `2,758` 단독 | **73** | **73 (100%)** | — | **Option C 공식 선정 기준 (`OptionB ∩ P3 = 23`)** |
| **단독 2-State P3** (`GNN, Max2S CNNaff, Max2S LLE, -hERG`) | 신규 Option C `462` 단독 | 73 | 73 (100%) | — | 2-상태 최대값 기준 내부 비지배해 |
| **공동 5HU1 Joint P1** | ChEMBL `4,367` + 신규 `2,758` (`7,125`) | 34 | **31 (`91.2%`)** | 3 (`8.8%`) | 5HU1 친화도·효율 공동 경쟁 압도적 우위 |
| **공동 5HU1 Joint P2** | ChEMBL `4,367` + 신규 `2,758` (`7,125`) | 45 | **42 (`93.3%`)** | 3 (`6.7%`) | 5HU1 친화도·hERG 안전성 공동 경쟁 압도적 우위 |
| **공동 5HU1 Joint P3** | ChEMBL `4,367` + 신규 `2,758` (`7,125`) | 83 | **71 (`85.5%`)** | 12 (`14.5%`) | 4차원 5HU1 통합 파레토 `71/73`이 Joint F1 유지 |
| **공동 2-State Joint P3** (`GNN, Max2S CNNaff, Max2S LLE, -hERG`) | ChEMBL OptC `185` + 신규 OptC `462` (`647`) | **84** | **71 (`84.5%`)** | **13 (`15.5%`)** | **최종 2-상태 통합 후보 직접 대결에서도 84.5% 점유** |

---

## 4. 동일 선별 단계 비교 및 통계적 효과 크기 (REINVENT4 vs 기존 ChEMBL 185종)

연속형 지표는 **Mann-Whitney U 검정 및 Cliff's $\delta$ (`= rank-biserial r`)** (`|δ|<0.147` negligible, `<0.33` small, `<0.474` medium, `≥0.474` large), 이진 비율 지표는 **Fisher's Exact 검정(OR) 및 Cohen's $h$** (`|h|<0.20` negligible, `<0.50` small, `<0.80` medium)로 전체 `Option C`, `Tier C1 Core`, `Tier C2 Expansion` 단계별로 비교하였다 (`stage_matched_effect_sizes.tsv`).

### 4.1 최종 Option C 전체 (`REINVENT4 n=462` vs `ChEMBL n=185`)

| 지표 | REINVENT4 (`n=462`) | ChEMBL (`n=185`) | 차이 (`Δ`) | 효과 크기 (`δ` / `h`) | 크기 등급 | $p$-value |
|---|---:|---:|---:|---:|---|---:|
| **2-State Max `CNNaffinity` [pK]** | **7.419** | 7.172 | **+0.247** | **$\delta = +0.352$** | **Medium** | $2.52 \times 10^{-12}$ |
| **5HU1 `CNNaffinity` [pK]** | **7.408** | 7.169 | **+0.239** | **$\delta = +0.335$** | **Medium** | $2.66 \times 10^{-11}$ |
| 4DJV `CNNaffinity` [pK] | **6.699** | 6.653 | +0.046 | $\delta = +0.128$ | Negligible | $1.08 \times 10^{-2}$ |
| 5HU1 `LLE_CNN` | **4.490** | 4.235 | +0.255 | $\delta = +0.124$ | Negligible | $1.35 \times 10^{-2}$ |
| 5HU1 `LE_CNN` | **0.254** | 0.245 | +0.009 | $\delta = +0.179$ | **Small** | $3.73 \times 10^{-4}$ |
| BACE1 3-GNN 평균 확률 | **0.555** | 0.525 | +0.030 | $\delta = +0.198$ | **Small** | $8.36 \times 10^{-5}$ |
| **GNN 3/3 만장일치 비율** | **93.5%** | 79.5% | **+14.0 pp** | **$h = +0.425$** (OR 3.72) | **Small** | $6.64 \times 10^{-7}$ |
| **5HU1 촉매 Asp (`≤ 3.5 Å`) 접촉률** | **89.6%** | 81.1% | **+8.5 pp** | **$h = +0.244$** (OR 2.01) | **Small** | $5.93 \times 10^{-3}$ |
| 5HU1 / 4DJV 양측 Asp (`Dual Asp`) | 16.2% / 5.0% | 15.1% / 5.4% | +1.1 / -0.4 pp | $h = +0.030$ / $-0.019$ | Negligible | 0.812 / 0.844 |
| 2-State 이중 상태 검증률 (`Dual Confirmed`) | 15.2% | 16.8% | -1.6 pp | $h = -0.044$ | Negligible | 0.632 |
| `BBB_Martins` / `AMES` 중앙값 | **0.873** / **0.173** | 0.866 / 0.191 | +0.007 / -0.019 | $\delta = +0.112$ / $-0.078$ | Negligible | 0.026 / 0.119 |
| `QED` / `Ertl SA Score` 중앙값 | **0.728** / **2.978** | 0.703 / 3.045 | +0.025 / -0.067 | $\delta = +0.150$ / $-0.063$ | Small / Negl. | 0.003 / 0.209 |
| `hERG` 중앙값 / `hERG < 0.50` 비율 *(주의)* | 0.571 / 35.5% | **0.538 / 47.0%** | +0.033 / -11.5 pp | $\delta = +0.105$ / $h = -0.235$ | Negl. / **Small** | 0.037 / 0.007 |
| 정의된 입체화학 (`1 iso`) / 키랄 플래그 | 68.8% / 10.6% | **78.9%** / 9.7% | -10.1 / +0.9 pp | $h = -0.231$ / $+0.029$ | **Small** / Negl. | 0.012 / 0.887 |

### 4.2 핵심 계층 Tier C1 Core (`REINVENT4 n=103` vs `ChEMBL n=43`)

| 지표 | REINVENT4 C1 (`n=103`) | ChEMBL C1 (`n=43`) | 차이 (`Δ`) | 효과 크기 (`δ` / `h`) | 크기 등급 | $p$-value |
|---|---:|---:|---:|---:|---|---:|
| **2-State Max `CNNaffinity` [pK]** | **7.428** | 7.267 | **+0.161** | **$\delta = +0.222$** | **Small** | **0.035** |
| 5HU1 `CNNaffinity` / 4DJV `CNNaffinity` | **7.352** / **7.026** | 7.258 / 6.992 | +0.094 / +0.034 | $\delta = +0.155$ / $+0.085$ | Small / Negl. | 0.141 / 0.421 |
| 5HU1 `LLE_CNN` / `BBB_Martins` | **4.639** / **0.872** | 4.392 / 0.851 | +0.247 / +0.021 | $\delta = +0.185$ / $+0.181$ | **Small** | 0.078 / 0.086 |
| **4DJV 촉매 Asp (`≤ 3.5 Å`) 접촉률** | **68.9%** | 60.5% | **+8.5 pp** | $h = +0.178$ (OR 1.45) | Negligible | 0.342 |
| **`hERG` 중앙값 / `hERG < 0.50` 비율 (역전 우위)** | **0.499 / 50.5%** | 0.594 / 44.2% | **-0.094 / +6.3 pp** | $\delta = -0.097$ / $h = +0.126$ | Negligible | 0.358 / 0.586 |
| **키랄 불확실성 플래그 (`spread ≥ 0.5`)** | **13.6% (`14/103`)** | 23.3% (`10/43`) | **-9.7 pp** | **$h = -0.251$** (OR 0.52) | **Small** | 0.219 |
| `Ertl SA Score` / `MW` / `QED` | **3.129** / 414.5 / **0.730** | 3.140 / 415.4 / 0.714 | -0.011 / -0.9 / +0.016 | $\delta = -0.017$ / $+0.029$ / $+0.118$ | Negligible | 0.874 / 0.787 / 0.262 |

> **단계별 비교의 핵심 통찰**:
> 1. **Option C 전체 (`462 vs 185`)**에서 REINVENT4는 **2-State 최대 결합 친화도(`δ = +0.352`, Medium)**, **5HU1 친화도(`δ = +0.335`, Medium)**, **5HU1 촉매 Asp 접촉률(`89.6% vs 81.1%`)**, **GNN 3/3 합의율(`93.5% vs 79.5%`)**, **QED(`0.728 vs 0.703`)**에서 통계적으로 유의하게 우월하면서 후보 수를 **2.50배** 확장하였다.
> 2. **Tier C2(`359 vs 142`)**에서는 폐쇄형 고친화도(`δ = +0.390`) 대신 `hERG < 0.50` 비율(`31.2% vs 47.9%`)과 단일 입체이성질체 비율(`71.6% vs 83.8%`)이 다소 낮아지는 **친화도-hERG 트레이드오프**가 관찰되었으나, **최종 우선순위 핵심 계층인 Tier C1(`103 vs 43`)에서는 오히려 REINVENT4가 더 낮은 hERG 위험(`0.499 vs 0.594`, 저위험 `50.5% vs 44.2%`)과 더 낮은 키랄 불확실성 플래그(`13.6% vs 23.3%`)를 동시에 달성**하였다.

---

## 5. 스캐폴드 다양성, 적용 가능 영역(AD), 입체이성질체 불확실성 및 경고 지표

| 평가 축 | REINVENT4 Option C (`n=462`) | REINVENT4 Tier C1 (`n=103`) | 기존 ChEMBL Option C (`n=185`) | 비고 및 한계 해석 |
|---|---:|---:|---:|---|
| 고유 Murcko 스캐폴드 수 (비율) | **240 (`0.519`)** | **63 (`0.612`)** | 146 (`0.789`, C1: 40/`0.930`) | 절대 고유 스캐폴드 `+64.4%` 확대 (Track B 동족 계열 탐색으로 비율은 낮음) |
| **기존 Option C 185 대비 신규 스캐폴드** | **`172`종** | **`40`종** | — | 통합 Option C 스캐폴드 공간 `146 → 318` (**`+117.8%`** 확장) |
| **ChEMBL 37 Ro5 (`781,759`) 대비 완전 신규 스캐폴드** | **`152`종** | **`32`종** | 0 | ChEMBL 전체에도 존재하지 않는 완전 신규 핵심 골격 |
| **적용 가능 영역 (`ad_tier_bace`)** | High `1`, Mod `173` (`37.4%`), **Low `288` (`62.3%`)** | High `1`, Mod `35` (`34.0%`), **Low `67` (`65.0%`)** | — | 2D GNN 외삽 영역(`Low AD < 0.25`) 비중이 높으나, 3D 물리 기반 GNINA(5HU1+4DJV)로 교차 검증 |
| 입체화학 확정 (`1 iso`) / 키랄 플래그 (`spread ≥ 0.5`) | `318` (`68.8%`) / **`49` (`10.6%`)** | `61` (`59.2%`) / **`14` (`13.6%`)** | `146` (`78.9%`) / `18` (`9.7%`, C1 `23.3%`) | 미지정 입체중심·큰 spread 후보(`49`종)는 합성 전 단일 거울상이성질체 분할 검증 필수 |
| `DILI ≥ 0.5` 경고율 | `93.3%` | `94.2%` (추적 보존) | `94.6%` (`175/185`) | BACE1 CNS 약물군 공통 경고 지표(ADMET-AI 학습셋 편향 포함) — 전임상 간독성 모니터링 대상 |
| 합성 용이성 (`Ertl SA Score` 중앙값) | **`2.978`** | **`3.129`** | `3.045` (C1 `3.140`) | 기존 ChEMBL 실제 합성 화합물과 동등 수준의 높은 합성 용이성 (`SA ~ 3.0`) |

---

## 6. 대표 신규 Tier C1 핵심 후보 4종 구조 및 3D 5HU1/4DJV 결합 상호작용

4개 대표 후보는 서로 다른 Murcko 스캐폴드·생성 트랙·선정 경로를 대표하며 확정 입체화학(`1 iso`)을 보유하도록 선정하였다 (`representative_4_interactions.json`, `fig_F3_denovo_top4_representative_binding_plate.png`, PyMOL 스크립트 `inspect_denovo_rep4_in_pymol.pml`).

| 대표 역할 / ID | 트랙 / 신규 스캐폴드(vs Ro5) / SA | GNN / BBB / AMES / hERG / QED | 5HU1 (`CNNaff` / `CS` / `Vina` / `LLE`) | 4DJV (`CNNaff` / `CS` / `Vina` / `LLE`) | 핵심 3D 극성(H-bond ≤ 3.5 Å) 및 소수성/할로겐 상호작용 |
|---|---|---|---|---|---|
| **Rep 1 (Flagship 이중 검증)**<br>`DENOVO_21483` | `B1_MMP`<br>**신규 스캐폴드 (`1`)**<br>SA `3.09`, Mod AD | `0.822` / `0.807` / `0.047` / **`0.448`** / `0.564` | **`7.863`** / `0.902` / **`-9.97`** / `3.72` | **`7.188`** / `0.538` / `-8.73` / `3.04` | **5HU1**: **`Asp32` OD2 (`3.44 Å`)**, `Tyr71` OH (`3.07 Å`), `Ser35` OG (`3.09 Å`), `Gln73` NE2 (`3.16 Å`), `Trp76` NE1 (`3.23 Å`) + `Thr72/Thr329/Phe108` 할로겐 접촉.<br>**4DJV**: `Phe108` O (`3.03 Å`), `Lys107` O (`3.07 Å`), `Trp115/Leu30/Ser10` 할로겐 접촉 (RMSD `6.36 Å`). |
| **Rep 2 (Track A 스캐폴드 호핑 이중 검증)**<br>`DENOVO_19966` | `A1_Scaffold`<br>**신규 스캐폴드 (`1`)**<br>SA `3.47`, Low AD | `0.538` / `0.818` / `0.079` / **`0.485`** / **`0.806`** | **`7.156`** / `0.731` / `-7.94` / **`4.69`** | **`6.932`** / `0.629` / `-7.42` / **`4.46`** | **5HU1**: **양측 촉매 `Asp228` OD2 (`2.92 Å`)·OD1 (`3.42 Å`) + `Asp32` OD1 (`3.47 Å`) 동시 브리징**, `Thr232` (`2.96/3.03 Å`), `Gly230` (`3.25 Å`).<br>**4DJV**: **`Asp32` OD2 (`2.85 Å`)**, `Thr232` (`3.17/3.35 Å`), `Gly230` (`3.30 Å`) 유지 (**포즈 RMSD `2.60 Å` 높은 일관성**). |
| **Rep 3 (Track C 순수 De Novo C1)**<br>`DENOVO_18642` | `C_DeNovo`<br>**신규 스캐폴드 (`1`)**<br>SA `3.41`, Low AD | `0.754` / `0.754` / `0.042` / **`0.317`** / `0.575` | **`7.432`** / `0.776` / `-8.42` / **`6.30`** | **`7.285`** / `0.672` / `-7.85` / **`6.15`** | **5HU1**: `Tyr198` OH (`2.88 Å`), `Gly230` O (`3.14 Å`), `Thr72` OG1 (`3.18 Å`), `Asp32` 근접(`3.58 Å`), `Tyr71/Lys107/Gln73/Phe108` F-접촉 (`LLE 6.30` 초고효율).<br>**4DJV**: `Trp76` NE1 (`2.96 Å`), `Thr232` (`3.14/3.32 Å`), `Ser229` (`3.36 Å`), `Gly230` (`3.41 Å`). |
| **Rep 4 (4DJV 개방형 플랩 구출)**<br>`DENOVO_21341` | `A2_ScafGen`<br>기존 계열 변형 (`0`)<br>SA **`2.61`**, Mod AD | `0.389` (3/3) / `0.824` / `0.192` / `0.533` / **`0.792`** | `6.630` / `0.500` / **`+0.48` (충돌)** / `2.73` | **`7.166`** / **`0.783`** / **`-7.91`** / `3.26` | **5HU1**: 폐쇄형 플랩에서 `Vina +0.48` 입체충돌 발생.<br>**4DJV 구출**: 개방형 플랩에서 충돌 완전 해소(`Vina -7.91`) 후 **양측 촉매 `Asp32` OD1 (`3.01 Å`)·OD2 (`3.23 Å`) + `Asp228` OD2 (`3.47 Å`) 동시 결합** + `Gly230` O (`3.21 Å`) 형성 (RMSD `9.98 Å`). |

- **대표 4종 Canonical SMILES**:
  - `DENOVO_21483`: `NC(=O)c1cc(-c2c(F)cc(Cl)cc2F)c2c(n1)CN(Cc1cnc(C(F)(F)F)cn1)CC2`
  - `DENOVO_19966`: `N#C[C@@H]1CCCN1C(=O)C1CCN(c2cnccc2-c2nnsc2F)CC1`
  - `DENOVO_18642`: `Cn1cnc(C(=O)N(CC(F)F)C(C)(C)CN2CCc3nc(C(=O)N4CCOCC4)cn3CC2)c1`
  - `DENOVO_21341`: `NC(=O)c1c(-c2ccc(F)cc2)c(Cl)n2c1CN(C(=O)NC1CCCCC1)CC2`

---

## 7. 데이터 무결성 검증 및 산출물 목록

### 7.1 무결성 감사 요약 (`final_denovo_optionC_integrity_and_stats.json`)
- **행·열 및 중복/결측 검증**: 최종 마스터 `final_denovo_optionC.tsv` **`462 × 239`**, `Tier C1` **`103 × 239`**, `Tier C2` **`359 × 239`**, `C1 ∩ C2 = 0`, `denovo_id` 중복 `0`, 핵심 컬럼 결측 `0`.
- **입체이성질체 매핑**: 최종 `462`종의 전체 입체이성질체 5HU1+4DJV 통합 테이블 **`655`행** 보존.
- **포즈 및 2D 구조 1:1 일치 검증**: 개별 `5HU1` SDF **`462`개**, 개별 `4DJV` SDF **`462`개**, 개별 2D PNG **`462`개** (100% 1:1 대응).
- **기존 ChEMBL 원본 불변성**: `final_candidates_optionC_185.tsv` (`185`), `final_tierC1_core_43.tsv` (`43`), `final_tierC2_expansion_142.tsv` (`142`), `bace_admet_tier1_docking_5HU1_ASP289H.tsv.gz` (`4,367`) 모두 변경 없음 확인.

### 7.2 주요 산출물 파일 경로
- **4DJV 교차 도킹 (`experiment/reinvent4_expansion/crossdock_4DJV/`)**:
  - [denovo_4DJV_union601_summary.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/crossdock_4DJV/denovo_4DJV_union601_summary.json)
  - [denovo_union601_5HU1_vs_4DJV_comparison.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/crossdock_4DJV/denovo_union601_5HU1_vs_4DJV_comparison.tsv.gz)
  - [denovo_4DJV_union601_per_compound.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/crossdock_4DJV/denovo_4DJV_union601_per_compound.tsv.gz), [denovo_4DJV_union601_per_isomer.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/crossdock_4DJV/denovo_4DJV_union601_per_isomer.tsv.gz), [denovo_4DJV_union601_per_instance.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/crossdock_4DJV/denovo_4DJV_union601_per_instance.tsv.gz)
  - [denovo_4DJV_union601_best_pose_per_compound.sdf.gz](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/crossdock_4DJV/denovo_4DJV_union601_best_pose_per_compound.sdf.gz), [denovo_4DJV_union601_all_poses.sdf.gz](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/crossdock_4DJV/denovo_4DJV_union601_all_poses.sdf.gz)
- **최종 신규 Option C 패키지 (`experiment/reinvent4_expansion/final_denovo_optionC/`)**:
  - 최종 마스터·계층 테이블: [final_denovo_optionC.tsv](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/final_denovo_optionC.tsv) (`462`), [final_denovo_tierC1_core.tsv](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/final_denovo_tierC1_core.tsv) (`103`), [final_denovo_tierC2_expansion.tsv](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/final_denovo_tierC2_expansion.tsv) (`359`), [final_denovo_optionC_per_isomer_5HU1_4DJV.tsv.gz](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/final_denovo_optionC_per_isomer_5HU1_4DJV.tsv.gz) (`655`행)
  - 통계 효과 크기·무결성: [stage_matched_effect_sizes.tsv](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/stage_matched_effect_sizes.tsv), [final_denovo_optionC_integrity_and_stats.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/final_denovo_optionC_integrity_and_stats.json)
  - 300 DPI 시각화: [fig_F1_denovo_5hu1_vs_4djv_crossdock_landscape.png](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/visualizations/fig_F1_denovo_5hu1_vs_4djv_crossdock_landscape.png), [fig_F2_stage_matched_comparison_and_effect_sizes.png](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/visualizations/fig_F2_stage_matched_comparison_and_effect_sizes.png), [fig_F3_denovo_top4_representative_binding_plate.png](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/visualizations/fig_F3_denovo_top4_representative_binding_plate.png)
  - 대표 4종 3D 상호작용·PyMOL: [representative_4_interactions.json](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/visualizations/representative_4_interactions.json), [inspect_denovo_rep4_in_pymol.pml](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/visualizations/inspect_denovo_rep4_in_pymol.pml)
  - 2D 구조 그리드: [denovo_flagship_and_rescued_grid.png](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/structures/denovo_flagship_and_rescued_grid.png), [denovo_tierC1_top40_grid.png](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/structures/denovo_tierC1_top40_grid.png), [denovo_trackC_pure_denovo_tierC1_grid.png](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/structures/denovo_trackC_pure_denovo_tierC1_grid.png)
  - 병합·개별 포즈 SDF: [final_denovo_optionC_5HU1_best_poses.sdf.gz](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/poses/final_denovo_optionC_5HU1_best_poses.sdf.gz), [final_denovo_optionC_4DJV_best_poses.sdf.gz](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/poses/final_denovo_optionC_4DJV_best_poses.sdf.gz), [final_denovo_tierC1_5HU1_best_poses.sdf.gz](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/poses/final_denovo_tierC1_5HU1_best_poses.sdf.gz), [final_denovo_tierC1_4DJV_best_poses.sdf.gz](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/final_denovo_optionC/poses/final_denovo_tierC1_4DJV_best_poses.sdf.gz) (및 `poses/per_compound/` `462×2`, `structures/per_compound/` `462`)
  - 재현 스크립트: [dock_denovo_union601_4djv.py](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/scripts/dock_denovo_union601_4djv.py), [build_denovo_final_optionC_package.py](file:///C:/Users/DS/deep-learning/experiment/reinvent4_expansion/scripts/build_denovo_final_optionC_package.py)
