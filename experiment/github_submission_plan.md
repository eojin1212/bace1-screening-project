# 교수님 제출용 GitHub 저장소 구성 계획서 (`github_submission_plan.md`)

- **작성일**: 2026-12-15 (KST)
- **목적**: 알츠하이머 BACE1 억제제 발굴(ChEMBL 37 가상스크리닝 + ADMET-AI + GNINA 2-상태 도킹 + REINVENT4 화학 공간 확장 + 최종 감사 보완) 연구 전체를 **교수님 제출 규격에 100% 부합하고 타 컴퓨터에서도 재현 가능한 GitHub 저장소**로 구성하기 위한 실행 전 설계 계획서.
- **안전 원칙**: 본 계획 수립 단계에서는 기존 연구 파일 수정·삭제, 실제 GitHub 업로드, Skill 제작 및 Solar Pro 4 보고서 작성을 수행하지 않음.

---

## 0. 교수님 제공 예제 ZIP 실측 조사 결과

로컬 `C:\Users\DS\Downloads\`에서 교수님 제공 공식 제출 예제 ZIP **2종**을 직접 확인하여 실제 내부 구조와 지침을 대조하였다.

### 0.1 `W13_학생실습_보고서예시포함 (2).zip` (`1.19 MB`, 2026-12-14 다운로드 — 본 과목 Virtual Screening 제출 표준)
- **실제 폴더·파일 구조**:
  - `opencode.json`: `{"$schema":"https://opencode.ai/config.json","skills":{"paths":["./skill"]}}` *(※ 현재 작업공간 루트의 `opencode.json`은 배열형 `"skills": [...]`이므로 제출 시 교수님 공식 스키마 `{"paths": [...]}`로 정합성 확인 필요)*
  - `requirements.txt`: 최소 실행 의존성 고정 (`rdkit`, `numpy`, `scikit-learn` 등)
  - `experiment/`: 실측 결과 파일 (`counts.csv`, `audit.csv`, `solubility.csv`, `structures.png`, `check.html`, `model.html`)
  - `skill/screening-report/SKILL.md` + 자동 탐색 미러링 **`.opencode/skills/screening-report/SKILL.md`**, **`.agents/skills/screening-report/SKILL.md`**
  - `report/`: **`final.docx`**, **`final.pdf`**
- **`SKILL.md` 핵심 제출 요구사항**:
  1. 저장소 루트 기준으로 `experiment/` 실측 파일을 직접 읽고 수치·단계를 재현·검증하며, 파일 누락/불일치 시 보고서를 생성하지 않고 파일명을 반환한다.
  2. 질병·타겟 출처, 모델명·버전·입력·출력·단위·판정 기준, 실제 예측 결과 파일 존재를 확인한다.
  3. 그림·표마다 **원본 상대경로와 ID**를 밝히며, 예측을 실험 증명으로 과장하지 않고 실패를 임의로 덮지 않는다.
  4. 최종 보고서 작성 모델은 **Solar Pro 4**이며, `report/`에 **최대 20쪽 이하의 DOCX 또는 PDF**를 저장하고 파일·쪽수·핵심 수치를 재검증한다.

### 0.2 `ai_synthesis_final_project_example.zip` (`0.91 MB`, 2026-11-23 — 기말 프로젝트 모범 형식 예시)
- **실제 폴더·파일 구조**:
  - `README.md`: 저장소 구성, 재현 방법, 후처리 스크립트 실행 절차 안내
  - `skill/<name>/SKILL.md` + **`skill/<name>/scripts/`**: `collect_results.py`(요약/표 집계), `make_figures.py`(시각화), **`check_numbers.py`(보고서 수치 ↔ 원본 결과 자동 대조 검증)**, **`md_to_docx.py`(Markdown → DOCX 변환)**
  - `report/`: `report.md`, `report.docx`, `report.pdf`, `figures/`
- **핵심 채점 원칙**: *"교수는 제출된 `skill`로 보고서를 재현해 본다. 보고서 글이 어색하면 보고서를 직접 고치지 않고 `skill`의 프롬프트와 규칙을 고쳐 새 세션에서 재생성한다."*

---

## 1. 제출용 GitHub 저장소 목표 구조 (최종 감사 보완 자료 최우선 참조 설계)

기존 작업공간(`C:\Users\DS\deep-learning`, 총 **`~23.6 GB`**)을 그대로 Git 초기화하지 않고, **제출용 클린 스테이징 디렉터리(또는 엄격한 `.gitignore` 기반 신규 Git 저장소)**로 구성한다.

```text
bace1-inhibitor-discovery/                      # [예상 Git 총 용량: ~145–155 MB, 파일 ~390개, 최대 단일 파일 ~14 MB]
├── README.md                                   # 프로젝트 개요, 핵심 결과, 재현/보고서 생성 1-클릭 안내, 라이선스·출처표
├── LICENSE                                     # 코드 MIT 라이선스 + 데이터/모델 제3자 라이선스 고지(THIRD_PARTY_LICENSES.md)
├── .gitignore                                  # 가상환경, 대용량(>50MB), 배치/체크포인트, 인증정보 완전 차단
├── opencode.json                               # 교수님 표준 스키마: {"skills":{"paths":["./skill"]}}
├── requirements.txt                            # 보고서 재현·검증용 경량 핵심 의존성 (rdkit, pandas, numpy, scipy, matplotlib, pillow, python-docx)
│
├── experiment/                                 # [핵심 실측 연구 산출물: ~134 MB]
│   ├── REPORT_DATA_INDEX.json                  # ★ 신규 색인: 보고서/Skill이 최우선으로 읽을 단일 진실원천(SSOT) 경로 매핑
│   ├── final_research_audit.md                 # 전 과정 포렌식 감사 보고서
│   ├── final_research_audit_resolution.md      # 감사 보완 및 재검증 보고서
│   ├── final_audit_remediation/                # ★ [최우선 참조 SSOT — 10.10 MB, 45파일]
│   │   ├── changelog_manifest.json             # 원본 15종 SHA-256 불변성 증명 및 R1~R9 보완 이력
│   │   ├── docs/errata_and_scientific_addendum.md  # 공식 정오표(seed=20261213, 기지 2종, 스캐폴드 318종) & 한계 가드레일
│   │   ├── tables/
│   │   │   ├── final_unified_647_candidates_audited.tsv(.gz)   # 647종 스키마 통일 마스터 (AD/Platt/외삽/기지2종/비이성질체 스캐폴드)
│   │   │   ├── final_unified_tierC1_146_audited.tsv(.gz)       # 통합 Tier C1 핵심 146종
│   │   │   ├── final_unified_tierC2_501_audited.tsv(.gz)       # 통합 Tier C2 확장 501종
│   │   │   ├── final_untested_645_candidates_audited.tsv(.gz)  # 미실험 신규 후보 645종
│   │   │   ├── known_bace1_experimental_rediscoveries_2.tsv    # 후향적 양성 검증 재발견 2종 (8.0 nM / 177 nM)
│   │   │   └── final_denovo_462_schema_harmonized.tsv.gz       # DeNovo 462종 스키마 정렬본
│   │   ├── statistics/
│   │   │   ├── stage_matched_effect_sizes_fdr_corrected.tsv    # 69개 검정 BH-FDR + RL In-Loop/Out-of-Loop 태깅
│   │   │   ├── scaffold_cluster_adjusted_sensitivity.tsv       # 스캐폴드 군집 보정(median/max) 66개 검정
│   │   │   └── untested_only_sensitivity_check.tsv             # 기지 2종 제외 민감도 검정
│   │   ├── reproducibility/
│   │   │   ├── requirements_{bace,admet_gpu,reinvent4_gpu}_env.txt # 3개 가상환경 pip freeze 락파일
│   │   │   ├── docker_and_environment_manifest.json            # Docker digest, GPU, RDKit 패치노트, 전 시드 레지스트리
│   │   │   ├── resolve_portable_configs.py                     # OS/경로 독립 TOML 로컬 생성기
│   │   │   └── portable_configs/{pilots,production,pymol}/     # 하드코딩 경로 0건 이식성 템플릿 15종
│   │   ├── visualizations_300dpi/                              # DPI 미기록 9종 픽셀 동일 300 DPI 메타데이터 보강본
│   │   └── scripts/apply_audit_remediations.py                 # 보완 재현 스크립트
│   │
│   ├── [ChEMBL 가상스크리닝·ADMET·도킹 원본 근거 (미수정 보존)]
│   │   ├── *.py / *.json / *.md                # 전 단계 스크립트·요약 JSON·단계별 보고서 (33.03 MB: Tier1/2 TSV 포함)
│   │   ├── admet_external_validation/          # 외부검증 스크립트·요약 JSON·정제 테이블 (raw/ 95MB 제외 → 2.85 MB)
│   │   ├── admet_52_distribution_analysis/     # 52개 항목 7코호트 통계 + 300 DPI 그림 17종 (13.78 MB)
│   │   ├── docking_prep/                       # 전처리 수용체 PDB(5HU1/4DJV), Gate 1~3 보고서·JSON·스크립트 (대용량 중간 SDF 제외 → 11.73 MB)
│   │   ├── tier1_docking_5HU1_ASP289H/         # 4,367종 5HU1 결과표·요약·최적 포즈 (batches/·all_poses 제외 → ~5.5 MB)
│   │   ├── tier1_crossdock_4DJV/               # 306종 4DJV 교차도킹 비교표·요약·최적 포즈 (batches/·all_poses 제외 → ~1.9 MB)
│   │   ├── final_candidates_optionC/           # ChEMBL Option C 185종 마스터·병합 포즈 SDF·300 DPI 그림 + 대표 4종 개별 SDF (~14.6 MB)
│   │   └── reinvent4_expansion/                # REINVENT4 스크립트·매니페스트·그림·Tier1·5HU1/4DJV 요약·DeNovo Option C 462종 병합 포즈 + 대표 4종 개별 SDF (~40.0 MB; priors/runs/batches/novelty_index 제외)
│
├── models/bace/                                # [4.30 MB] 사전학습 3-GNN 체크포인트(.pth 3종) + MoleculeNet BACE CSV (SHA-256 검증)
│
├── skill/                                      # ★ [추후 제작 예정 — 보고서 생성 및 수치 감사 Skill]
│   └── bace1-screening-report/
│       ├── SKILL.md                            # Solar Pro 4용 보고서 생성 지침 (final_audit_remediation 최우선 참조 규칙 포함)
│       └── scripts/
│           ├── collect_audit_summary.py        # experiment/final_audit_remediation/ → 보고서용 정형 요약·표 검증
│           ├── check_numbers.py                # 보고서 내 모든 수치가 실측 JSON/TSV에 존재하는지 자동 감사
│           └── md_to_docx.py                   # report/final.md → report/final.docx (≤20쪽 포맷, 표·300 DPI 그림 삽입)
├── .opencode/skills/bace1-screening-report/SKILL.md   # OpenCode 자동 탐색용 미러 (교수님 W13 예제 준수)
├── .agents/skills/bace1-screening-report/SKILL.md     # Agent 표준 탐색용 미러 (교수님 W13 예제 준수)
│
└── report/                                     # ★ [추후 Solar Pro 4로 생성 예정 — ~5–15 MB]
    ├── final.md                                # Solar Pro 4 생성 보고서 원문 (근거 기반 평서문)
    ├── final.docx                              # 최종 제출 DOCX (최대 20쪽 이하 검증)
    ├── final.pdf                               # 최종 제출 PDF (최대 20쪽 이하 검증)
    └── figures/                                # 보고서에 삽입된 핵심 300 DPI 그림 사본(상대경로 + 원본 출처 명기)
```

---

## 2. 7대 필수 조사 항목별 상세 정리

### 항목 1. 보고서 생성 및 재현에 **반드시 필요한 파일** (Minimum Viable Reporting Set, **`~34 MB`**)
교수님이 다른 컴퓨터에서 저장소를 클론한 직후 **`skill`과 Solar Pro 4로 최종 보고서를 100% 동일하게 재생성·검증**하는 데 필수적인 핵심 파일군:
1. **최종 감사 보완 패키지(SSOT)**: `experiment/final_audit_remediation/` 전체 (`10.10 MB`, 45파일) — 통일 647종/146종/501종/645종/기지2종 테이블, BH-FDR·스캐폴드 보정 통계, 정오표·해석 부록, 300 DPI 보강 그리드 9종, 락파일 3종, 이식성 템플릿 15종.
2. **전 단계 퍼널·임계값 검증 JSON (10종, `<0.5 MB`)**: `chembl_ro5_filter_summary.json`, `chembl_bace_external_validation_summary.json`, `bace_full_prediction_summary.json`, `admet_pilot_benchmark_summary.json`, `admet_optimization_validation.json`, `admet_external_validation_summary.json`, `bace_admet_tier_selection_summary.json`, `gate1_redocking_summary.json`(+followup), `gate2_gate3_validation_summary.json`, `tier1_5HU1_ASP289H_summary.json`, `tier1_4DJV_crossdock_summary.json`, `final_candidates_integrity_summary.json`, `integrated_production_summary.json`, `denovo_5HU1_ASP289H_summary.json`, `denovo_4DJV_union601_summary.json`, `final_denovo_optionC_integrity_and_stats.json`, `admet_52_analysis_summary.json`.
3. **핵심 300 DPI 출판 그림 (`~23 MB`)**: ADMET 52 (`fig_S1~S3` + `G1~G7`), ChEMBL 185 (`optionC_185_landscape_summary.png`, `rep1~4`, 보강 `representative_4_combined_plate.png`), REINVENT4 (`fig_P1~P3`, `fig_D1`, `fig_F1~F3`, 보강 2D 그리드 3종).
4. **Skill 및 설정**: `opencode.json`, `requirements.txt`, `skill/bace1-screening-report/{SKILL.md,scripts/*}` (+ `.opencode/skills/`, `.agents/skills/` 미러).

### 항목 2. 제출할 계산 코드 · 데이터 · 통계 · 시각화 자료 및 예상 용량

| 분류 | 포함 경로 / 주요 내용 | 파일 수 | 예상 용량 | 비고 |
|---|---|---:|---:|---|
| **A. 최종 감사 보완 (SSOT)** | `experiment/final_audit_remediation/` (통합 647표, FDR·군집통계, 정오표, 락파일, 이식성 TOML/PML, 300 DPI 보강 9종) | 45 | **10.10 MB** | **보고서 최우선 참조** |
| **B. 전 단계 계산 코드** | `experiment/*.py`, `admet_52_distribution_analysis/*.py`, `admet_external_validation/*.py`, `docking_prep/*.py`, `tier1_*/*.py`, `final_candidates_optionC/*.py`, `reinvent4_expansion/scripts/*.py` | ~32 | **0.85 MB** | 100% 상대경로(`Path(__file__)`) 검증 완료 |
| **C. 원본 마스터 데이터·통계·요약** | ChEMBL Tier 1/2 (`12.7 MB`), 외부검증 정제 (`5.3 MB`), ChEMBL Option C 185 & 병합 포즈 (`14.6 MB`), Tier1 5HU1/4DJV 요약·최적포즈 (`7.4 MB`), REINVENT4 Tier 1·5HU1/4DJV·Option C 462 & 병합 포즈 (`34.5 MB`), 단계별 JSON/MD (`~15 MB`) | ~195 | **~90.0 MB** | `per_compound` 1,941개 대신 **병합 SDF + 대표 8종 개별 SDF(16개, 0.05 MB)** 포함으로 647종 전체 포즈 100% 보존 + PyMOL 즉시 실행 |
| **D. 수용체·Gate 1~3 및 사전학습 GNN** | `docking_prep/` 수용체 PDB·Gate 1~3 보고서/JSON (`11.73 MB`), `models/bace/` GNN `.pth` 3종 + `moleculenet_bace.csv` (`4.30 MB`) | 90 | **16.03 MB** | 대용량 Gate 3 중간 SDF(`68 MB`)는 재생성 스크립트로 대체 |
| **E. 300 DPI 시각화 자료** | `admet_52_distribution_analysis/figures/` (`13.78 MB`), `final_candidates_optionC/visualizations/` (C에 포함), `reinvent4_expansion/figures/` (`5.57 MB`), `final_denovo_optionC/visualizations/` (C에 포함) | 39 | **~19.35 MB** | 39종 전수 검증 완료 (`0`바이트 없음) |
| **F. Skill · 보고서 (추후 생성)** | `skill/`, `.opencode/skills/`, `.agents/skills/`, `report/{final.md,final.docx,final.pdf,figures/}`, `README.md`, `opencode.json`, `requirements.txt` | ~20 | **~10–15 MB** | Solar Pro 4 보고서 ≤20쪽 |
| **Git 저장소 예상 합계** | **단일 파일 최대 ~14 MB (GitHub 50 MB 경고선 미만, LFS 불필요)** | **~390** | **~145–155 MB** | 일반 `git clone` 5~10초 완료 |

> **선택 옵션 (압축 중복 제거 시 더 경량화 가능)**: `final_denovo_optionC/*.tsv`·`*.sdf` 비압축 중복분(`~9.5 MB`) 및 `bace_admet_tier2_candidates.tsv.gz`(`10.14 MB`)·`chembl_rdkit_pilot.tsv`(`6.85 MB`)를 제외하면 Git 저장소를 **`~115 MB`**까지 추가 경량화할 수 있음. (기본 권장안은 분석 편의성과 완전성을 위해 **~145–155 MB**.)

### 항목 3. 대용량 파일의 크기와 GitHub 관리 방안

GitHub 제한 정책: 단일 파일 **50 MB 경고 / 100 MB 푸시 강제 차단**, 무료 Git LFS 월 1 GB 대역폭 제한(교수님/채점자가 클론할 때 LFS 할당량 초과로 깨지는 위험이 크므로 **Git LFS 미사용 권장**). 대신 **공식 원천 다운로드 스크립트 + GitHub Releases 자산(`v1.0-large-artifacts`, 자산당 최대 2 GB 무료)**의 2-트랙 전략을 사용한다.

| 대용량 파일 / 폴더 | 실측 크기 | 분류 | GitHub 관리 및 재현 방안 |
|---|---:|---|---|
| `experiment/chembl_ro5_unique.tsv` | **435.02 MB** | `>100 MB` 차단 | **Git 제외** → `chembl_rdkit_filter.py`로 ChEMBL 37에서 재현 또는 **GitHub Release 자산** 첨부 (`SHA-256 a9a6e767...`) |
| `experiment/bace_admet_full_predictions.tsv.gz` | **222.24 MB** | `>100 MB` 차단 | **Git 제외** → **GitHub Release 자산** 첨부 (`SHA-256 553640ad...`) |
| `experiment/bace_full_predictions.tsv.gz` | **202.82 MB** | `>100 MB` 차단 | **Git 제외** → **GitHub Release 자산** 첨부 |
| `experiment/reinvent4_expansion/inputs/chembl37_novelty_index.pkl.gz` | **139.29 MB** | `>100 MB` 차단 | **Git 제외** → `build_novelty_index.py` 재구축(약 2분) 또는 **GitHub Release 자산** |
| `experiment/reinvent4_expansion/priors/*.prior` (5종) | **344.00 MB** (각 23~80 MB) | `>50 MB` 경고 | **Git 제외** → 공식 Zenodo `10.5281/zenodo.15641297`에서 `download_priors.py`로 자동 다운로드 + `priors_sha256_manifest.json` MD5/SHA-256 검증 |
| `chembl_37_id_smiles/` + `.zip` | **264.52 MB** | 외부 원시 DB | **Git 제외** → EBI ChEMBL 37 공식 FTP 다운로드 안내 |
| `experiment/chembl_ro5_scaffold_counts.tsv` | **43.73 MB** | 중대형 파생 | **Git 제외** → `chembl_ro5_filter_summary.json`에 통계 보존, 필요 시 Release 첨부 |
| `tier1_5HU1_ASP289H_all_poses.sdf.gz` (`35.52 MB`) & `denovo_5HU1_ASP289H_all_poses.sdf.gz` (`27.14 MB`) | **62.66 MB** | 전체 9-모드 포즈 | **Git 제외** (최적 포즈 `best_pose_per_compound.sdf.gz`는 Git 포함) → 필요 시 **GitHub Release 자산** |
| `experiment/admet_external_validation/raw/` (`95.0 MB`) & `chembl_bace_ic50_raw.jsonl` (`28.22 MB`) | **123.2 MB** | 외부 원시 캐시 | **Git 제외** → 공식 원천(ChEMBL API, B3DB, OECD, DILIst) 다운로드 스크립트·SHA-256 보존 |
| `experiment/reinvent4_expansion/evaluation/denovo_integrated_all_novel.tsv.gz` | **19.55 MB** | 25,795종 전체 | 선택 포함 가능(19.55 MB) 또는 Release 분리(Tier 1 `2,758`종 및 요약 JSON은 Git 필수 포함) |

### 항목 4. 제외할 가상환경 · 캐시 · 중간 파일 · 인증정보 (`.gitignore` 및 미포함 목록)

총 **`~23.45 GB`**를 제출 저장소에서 완전 제외한다:

| 제외 범주 | 제외 대상 경로 | 실측 크기 | 제외 사유 |
|---|---|---:|---|
| **1. Python 가상환경 (6종)** | `.venv/`, `bace-env/`, `admet-env/`, `admet-gpu-env/`, `reinvent4-env/`, `reinvent4-gpu-env/` | **15,281.6 MB** (`15.28 GB`) | OS 종속 바이너리; `requirements_*_env.txt` 락파일 3종으로 대체 |
| **2. 타 과제·타 프로젝트·서드파티 소스** | `Img2Mol/` (`3,632 MB`), `reinvent4-source/` (`981 MB`), `gajae-code/` (`452 MB`), `REINVENT4/` (`31 MB`), `dgl-lifesci/` (`3.8 MB`), `ChemBERTa_CCO_*.xlsx` (`0.11 MB`) | **5,099.9 MB** (`5.10 GB`) | 본 BACE1 기말과제 제출 범위 외 타 실습·외부 소스 클론 |
| **3. 인증정보·로컬 설정 스크립트 (보안 필수)** | **`gjc-aimy.py`**, **`gjc-aimy.cmd`**, **`_inspect_aimy_config.py`**, **`_register_aimy.py`**, `.env`, `*.key`, `*secret*` | `<0.01 MB` | **`api_key`, `token`, `secret`, `password` 키워드 검출** — 유출 방지를 위해 절대 커밋 금지 (참고: `experiment/` 내부 리터럴 시크릿 검출 **`0`건** 검증 완료) |
| **4. 중간 배치 샤드·RL 체크포인트·로그** | `bace_full_prediction_batches/` (`506.5 MB`), `admet_full_prediction_batches/` (`701.2 MB`), `tier1_docking_5HU1_ASP289H/batches/` (`~280 MB`), `tier1_crossdock_4DJV/batches/` (`~20 MB`), `reinvent4_expansion/docking_5HU1_ASP289H/batches/` (`~215 MB`), `reinvent4_expansion/crossdock_4DJV/batches/` (`~55 MB`), `reinvent4_expansion/runs/` (`955.0 MB` — `*.chkpt` & TensorBoard `events.out.tfevents.*`), `docking_prep/` 중간 SDF (`68 MB`), `**/__pycache__/`, `*.pyc`, `tmp_*` | **~2,800 MB** (`2.80 GB`) | 이미 최종 마스터 TSV/SDF 및 요약 JSON으로 무결성 병합 완료된 중간 체크포인트·캐시 |
| **5. 중복 개별 썸네일·포즈 사본** | `final_candidates_optionC/{poses,structures}/per_compound/` (`555`파일), `final_denovo_optionC/{poses,structures}/per_compound/` (`1,386`파일) | **~13.6 MB** (`1,941`파일) | 병합 SDF(`647`종 전수) + 대표 8종 개별 SDF(`16`파일) + 2D 구조 그리드 PNG로 100% 대체하여 Git 트리 과밀 방지 |
| **6. 하드코딩 원본 TOML/PML** | `reinvent4_expansion/configs/` (로컬 경로 포함 `*.toml`/`*_resolved.json`/`*.log`, `2.62 MB`) | **2.62 MB** | `final_audit_remediation/reproducibility/portable_configs/`의 **하드코딩 0건 이식성 템플릿 15종**으로 대체 |

### 항목 5. 데이터 및 모델의 출처와 재배포 라이선스 검토 (`THIRD_PARTY_LICENSES.md` 반영)

| 자산 (데이터 / 모델 / 소프트웨어) | 출처 (DOI / URL) | 라이선스 | GitHub 재배포 정책 |
|---|---|---|---|
| **ChEMBL 37 (화합물·BACE1/hERG IC50)** | EMBL-EBI (`CHEMBL4822`, `CHEMBL240`, release 37) | **CC BY-SA 3.0** | 원시 DB 미포함; 파생 후보 ID/SMILES/통계 재배포 시 ChEMBL 37 출처 및 CC BY-SA 3.0 고지 |
| **MoleculeNet BACE (`1,513`)** | Wu et al., *Chem. Sci.* 2018 (Subramanian et al., 2016) | **MIT / 공개 학술** | `models/bace/moleculenet_bace.csv` (`3.90 MB`) 출처 명시 후 포함 가능 |
| **DGL-LifeSci BACE1 GNN (`GCN/GAT/AttFP`)** | `awslabs/dgl-lifesci` + 수업 제공 체크포인트 (`models/bace/*.pth`) | **Apache-2.0** (라이브러리) | `0.40 MB` 포함 가능; 원본 학습 분할 미상 한계 명시 |
| **ADMET-AI (`2.0.1`) & Chemprop (`2.3.1`)** | Swanson et al., *Bioinformatics* 2024 (`swansonk14/admet_ai`) | **MIT License** | 패키지 설치 재현 (`requirements_admet_gpu_env.txt`) |
| **DrugBank Approved (`2,845`)** *(주의)* | DrugBank (ADMET-AI 내장 참조셋) | **CC BY-NC 4.0 (비상업 학술 전용)** | **원시 `drugbank_approved.csv` 절대 재배포 금지** — 본 저장소에는 집계 통계·분포 그림만 포함 (`admet_52_distribution_analysis/` 원시 CSV 0건 확인 완료) |
| **외부 ADMET 검증셋 4종** | **B3DB** (Meng et al., 2021, **CC BY 4.0**), **FDA DILIst** (Thakkar et al., 2020, **미국 정부 Public Domain**), **OECD QSAR Toolbox Ames** (Lui et al., 2023, 공개 학술), **ChEMBL240 hERG** (**CC BY-SA 3.0**) | CC BY 4.0 / PD / CC BY-SA 3.0 | 원시 `raw/`(`95 MB`)는 미포함하고 출처·SHA-256·정제 요약 JSON만 포함 |
| **PDB 수용체 (`5HU1`, `4DJV`)** | RCSB PDB (`5HU1` 1.50 Å, `4DJV` 1.80 Å) | **CC0 1.0 Public Domain** | 전처리 수용체 PDB(`docking_prep/receptors/`) 자유 재배포 가능 |
| **GNINA (`v1.3.3`)** | McNutt et al., *J. Cheminform.* 2021 (`gnina/gnina:v1.3.3`) | **Apache-2.0 / GPLv2** | Docker digest (`sha256:9da3dc61eef2...`) 참조로 실행 재현 |
| **REINVENT4 (`4.8.24`) & Zenodo Priors** | Loeffler et al., *J. Cheminform.* 2024; Zenodo `10.5281/zenodo.15641297` | **Apache-2.0** (코드) / **CC BY 4.0** (Zenodo 모델) | 대용량(`344 MB`)이므로 Git 미포함, `download_priors.py`로 공식 Zenodo에서 직접 내려받기 |

### 항목 6. 최종 감사 보완 자료(`final_audit_remediation/`) 최우선 참조 구조

기존 원본 파일(`185`, `462` 원본 보고서 등)은 감사 추적성을 위해 변경 없이 보존하되, **보고서 생성 Skill과 Solar Pro 4가 절대 혼동하지 않도록 단일 진실원천(Single Source of Truth, SSOT) 우선순위 계층**을 강제한다:

1. **1순위 (최우선 SSOT)**: `experiment/REPORT_DATA_INDEX.json`(구축 예정) → `experiment/final_audit_remediation/`
   - 최종 후보 수치·표: `tables/final_unified_647_candidates_audited.tsv` (`645` 미실험 + `2` 기지 재발견, 비이성질체 스캐폴드 `318`종, 통일 AD·Platt·외삽 경고)
   - 통계 검정·효과 크기: `statistics/stage_matched_effect_sizes_fdr_corrected.tsv` (BH-FDR + RL 축 분리) & `scaffold_cluster_adjusted_sensitivity.tsv`
   - 공식 정오표·한계 문구: `docs/errata_and_scientific_addendum.md` (`seed=20261213`, 기지 2종, AD·도킹 한계)
   - 300 DPI 보강 그리드 9종: `visualizations_300dpi/*.png`
   - 재현 설정·락파일: `reproducibility/{requirements_*_env.txt, docker_and_environment_manifest.json, portable_configs/}`
2. **2순위 (단계별 원시 근거 — 1순위와 충돌 시 1순위 우선)**:
   - ChEMBL 퍼널·외부검증·52항목 분포·Gate 1~3·5HU1/4DJV 요약 JSON 및 300 DPI 그림 30종.
   - `skill/bace1-screening-report/SKILL.md` 및 `check_numbers.py`에 **"원본 `final_denovo_optionC_report.md`의 `seed=42` 오기 및 구 스캐폴드 합집합 `322`, 미보정 Tier C1 유의성 표현을 금지하고 반드시 `final_audit_remediation/` 값을 사용한다"**는 하드 가드레일을 내장한다.

### 항목 7. 다른 컴퓨터에서의 보고서 재현 및 전체 파이프라인 실행 방법

#### 트랙 A — 보고서 즉시 재현 및 수치 감사 (교수님 채점·평가용, **GPU 불필요, 3분 이내**)
```bash
# 1. 저장소 클론 (LFS 불필요, ~150 MB)
git clone <REPO_URL> bace1-inhibitor-discovery
cd bace1-inhibitor-discovery

# 2. 경량 보고서/검증 환경 구성
python -m venv .venv
# Windows: .venv\Scripts\activate   |   Linux/macOS: source .venv/bin/activate
pip install -r requirements.txt

# 3. 실측 데이터 무결성 및 SSOT 요약 검증 (원본 15종 SHA-256 + 647종 카운트 확인)
python skill/bace1-screening-report/scripts/collect_audit_summary.py

# 4. OpenCode + Solar Pro 4로 skill/bace1-screening-report/SKILL.md 기반 보고서 생성
#    -> report/final.md, report/final.docx, report/final.pdf (≤20쪽)

# 5. 보고서 내 모든 수치 ↔ experiment/ 실측 파일 자동 교차 감사
python skill/bace1-screening-report/scripts/check_numbers.py --report report/final.md
```

#### 트랙 B — 전체 계산 파이프라인 재실행 (연구 재현용, **CUDA GPU + Docker 필요**)
1. **3개 가상환경 복원**: `experiment/final_audit_remediation/reproducibility/requirements_{bace,admet_gpu,reinvent4_gpu}_env.txt`로 독립 환경 구축.
2. **이식성 설정 로컬화 (1명령)**:
   ```bash
   python experiment/final_audit_remediation/reproducibility/resolve_portable_configs.py
   ```
3. **외부 대용량 자산 내려받기 및 해시 검증**:
   - REINVENT4 공식 사전학습 모델 5종: `python experiment/reinvent4_expansion/scripts/download_priors.py` (Zenodo `10.5281/zenodo.15641297` 자동 MD5/SHA-256 검증)
   - GNINA 도킹 컨테이너: `docker pull gnina/gnina@sha256:9da3dc61eef272cecb60798933a9a977d028c47024845fdf1f05a941ce5e25a2`
   - ChEMBL 37 전수 재실행 생략 시 GitHub Release `v1.0-large-artifacts`에서 대용량 4종 내려받기 후 `changelog_manifest.json` 해시 대조.
4. **대표 8종 3D 결합 구조 PyMOL 검증**: 저장소 루트에서 `pymol experiment/final_audit_remediation/reproducibility/portable_configs/pymol/inspect_{chembl,denovo}_rep4_in_pymol_portable.pml` 실행.

---

## 3. 실행 전 의사결정 확인 사항 (승인 후 진행)

1. **저장소 용량 옵션**: 기본 권장안(**`~145–155 MB`**, Tier 2 및 모든 단계 요약 포함, LFS 미사용) vs 초경량안(**`~115 MB`**, 비압축 `.tsv`/`.sdf` 중복 및 Tier 2 `10.14 MB` 제외).
2. **Skill 이름 및 탐색 경로**: 교수님 W13 표준(`opencode.json`의 `{"skills":{"paths":["./skill"]}}` + `skill/<name>/SKILL.md` 및 `.opencode/skills/`, `.agents/skills/` 미러링) 적용.
3. **대용량 4종(`>100 MB`) 보관**: GitHub Release `v1.0-large-artifacts` 자산 첨부 여부(또는 외부 재현 스크립트+SHA-256만 제공).
4. **작업 방식**: 기존 `C:\Users\DS\deep-learning` 원본은 그대로 유지하고, 별도 제출용 클린 폴더(예: `C:\Users\DS\bace1-github-submission` 또는 별도 스테이징 폴더)를 구성해 복사·검증 후 업로드할지 여부.
