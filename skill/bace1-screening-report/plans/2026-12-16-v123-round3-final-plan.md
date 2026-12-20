---
# BACE1 억제제 발굴 기말 보고서 `v1.2.3` Round 3 Word 메모 17건 및 선제 감사 31개 교정 계획
---

작성일: 2026-12-16T16:20:00Z  
근거 SSOT: `report/logs/_verified_evidence_pack.json` (status=PASS, errors=[]),  
`skill/bace1-screening-report/SKILL.md` (v1.2.3),  
`skill/bace1-screening-report/feedback/comments_v3.json` (n_comments=17),  
`references/beginner_friendly_writing_guide.md` (v1.2.3),  
`references/data_contract_and_ssot.md`.

읽기 완료:
1. `report/logs/_verified_evidence_pack.json` — 전체 수치·환경·난이도·종자 지도·과학적 한계·금지 가드레일 교차 확인 완료.
2. `skill/bace1-screening-report/feedback/comments_v3.md` + `.json` — Word 메모 17건 전부 읽음.
3. `report/final.md` 현재 초안 — 1~8장 + 표 1~8 구조·배치·본문 그림 8종 전체 읽음.

이번 갱신 목표: 기존 **목차·핵심 결과·그림 8종·표 8종·전체 레이아웃·절 구성·캡션 배치**를 그대로 유지하고, 아래 31개 세부 교정만 정확히 반영한다.  
전략: 부분 `edit` 반복 금지, `report/` 루트 임시 파일 금지, `experiment/·skill/·report/versions/` 수정 금지. `report/final.md` 전체를 한 번의 `write`로 갱신한다.

---
## 1. Comment #0 선제 감사 (문서 전체 문체·메타 문구·내부 키·임계값 가독성)

- 본문·표 7에서 AI 작성 지침성 표현 전량 제거:  
  `"혼동하지 않도록 주의한다"`, `"구분해 서술해야 한다"`, `"기술해야 한다"`, `"표현을 구분해야 하며"`, `"혼동해서는 안 된다"`, `"부르지 않도록 주의한다"`, `"단정하지 않는다"`, `"단정 금지"`, `"혼동 금지"`, `"과신 금지"`, `"우선 검증 금지"`, `"사례만 기술"`,  
  내부 키 `SSOT`, `_verified_evidence_pack.json`, `stage1_lipinski_ro5`, `ro5_pass_unique_3of4`, `stage2_bace1_3gnn.device=cpu` → 본문·표 7에서 모두 제거하고 과학 내용은 객관적 학술 문장으로 재서술.

- 표 3 본문 설명문 및 4.2절에서 "~하지 않도록 주의한다/혼동하지 않도록"류 표현을 객관적으로 바꾸는 대신, 과학적 사실(AMES·hERG의 Calibration 목표 민감도≥0.85와 Lockbox 실측 민감도 구분, hERG Lockbox 82.2% 등)은 그대로 유지한다.

- 임계값 소수점 4자리 통일:  
  GCN 0.2438, GAT 0.3247, AttentiveFP 0.3489,  
  BBB ≥ 0.7519, AMES < 0.4806 (Safety, Youden 0.6109) → 본문·표 2·표 3에서 소수점 4자리로 표기하고 실제 계산엔 반올림 전 전체 정밀도 사용 명시.  
  hERG < 0.7395 (Safety, Youden 0.8782), DILI Youden 0.0595는 참고값.  
  표 3 열 제목: `"참고 Youden J"` → `"Youden J 최대화 임계값"`.
- 반올림 전 원값은 표 8 하단 부록 주석(표 아래 `원 계산용 정밀 임계값` 표)으로 보존.

- 큰 정수 천 단위 쉼표 통일: 2,897,819 등 / 1,957,436 / 544,474 / 395,729 / 1,513 / 7,393 등.

- 용어 통일: 1.2절 `"수소 결합 acceptor"` → `"수소 결합 수용체"`, 8.1절 `"Admet-AI"` → `"ADMET-AI"`, 4.5절 `"이봉성"`·`"이분성"` → `"두 개의 봉우리가 나타나는 분포"`.

- 1.3절·8.5절 결론: Part 1·Part 2가 독립 진행되었다는 표현 제거 → ChEMBL Option C 185종 → REINVENT4로 신규 화학 공간 확장 → 통합 647종 흐름으로 서술.

---
## 2. Comment #1 ~ #16 항목별 17건 반영 (세부 정리)

- #1 부제목 `(v2)` 삭제 → `**기말 프로젝트 최종 보고서**`.

- #2/#3 요약: `"주요 병인 인자 중 하나인 β-세크레타아제 1(BACE1)"` → `"Aβ 생성에 관여하는 주요 효소인 β-세크레타아제 1(BACE1)"`.

- #4 1.2절: `"분자 크기(TPSA, 분자량)"` → `"분자량 및 위상학적 극성 표면적(TPSA)"`.

- #5 1.3절·8.5절 결론: Part 1·Part 2 독립 진행 표현 제거 → Part 1 선별 결과(ChEMBL Option C 185종)를 출발 시드로 Part 2(REINVENT4)에서 신규 화학 공간을 확장한 뒤 두 후보군을 통합한 흐름으로 서술.

- #6 3.2절: `"이 과적합 없이 일반화되는지를 확인"` → `"외부 데이터에서의 일반화 성능을 평가"`.

- #7 표 3 열 제목: `"참고 Youden J"` → `"Youden J 최대화 임계값"`.
  (hERG 추가 확인) 4.2절·표 3에서  
  AMES(`< 0.4806`)와 hERG(`< 0.7395`)의 Sens≥0.85는 Calibration 세트에서 설정한 목표 민감도이며,  
  hERG의 실제 외부 Lockbox 민감도는 82.2%(0.8215, 특이도 32.4%, Calibration 실측 85.0%),  
  AMES의 Lockbox 민감도는 86.5%임을 명확히 구분.

- #8 4.5절: 평균 KS 거리(BACE1 풀 0.3964 → ADMET 21724 0.3000 → Tier1 4367 0.3030 → 최종 185 0.2988 → 핵심 43 0.3429)가 단계마다 단조 감소하지 않았으므로 모든 단계와 항목에서 일관된 개선이 나타난 것은 아니라고 설명.  
  `"이봉성"`·`"이분성"` 대신 `"두 개의 봉우리가 나타나는 분포"`로 표현하되 실제로 서로 다른 두 집단이 존재한다고 단정하지 않음.

- #9 5.4절·표 4의 306종: 5HU1 ∩ 4DJV 교집합이 아니라 5HU1 도킹(4,367종) 후 4DJV 교차도킹 대상으로 선정된 합집합(Option B 117 ∪ Pareto P3 76 ∪ 표적 구출군 125, 중복 제거)으로 수정.

- #10 5.4절·8.2절·표 7: `"실험 pKi/pIC50의 근사치"` → `"결합 친화도에 대한 계산적 예측 지표"`로 통일.

- #11/#13 6.2·6.4절: Joint Pareto P3 84.5%는  
  ChEMBL Option C 185종(28.6%) + REINVENT4 Option C 462종(71.4%)을 합친 통합 647종에서  
  4개 목적함수(GNN 평균 예측 점수, 2-State Max CNNaffinity, 2-State Max LLE, -hERG)로 산출한  
  공동 1차 프론트 84종 중 REINVENT4 71종(71/84=84.5%), ChEMBL 13종(13/84=15.5%)임을 명시하고,  
  표본 크기 차이와 In-Loop 2D 지표 포함 영향을 고려해 이 비율만으로 공동 Pareto 방식이 더 안정적이거나 유리하다고 단정하지 말 것.

- #12 6.3절: `"GNN 평균 확률"` → `"GNN 평균 예측 점수"`로 수정,  
  실제 RL 보상 함수 포함 15개 항목(외부 8: BACE1_Mean_Sigmoid, BACE1_Vote_Frac, BBB_Martins, AMES, hERG, Solubility_AqSolDB, Caco2_Wang, PAINS·BRENK·NIH 경고 부재 + 내장 7: MW, TPSA, SlogP, HBD, QED, SAScore, Reactive_SMARTS)과  
  생성 후 별도 평가 항목(5종 DB 신규성, 경성 Tier 1 필터, 보상 미포함 ADMET 경고[DILI·회귀 외삽], Tanimoto AD, 스캐폴드 다양성, Out-of-Loop 3D GNINA 도킹)을 구분.

- #14 8.1절: ADMET-AI 회귀 외삽 경고(ChEMBL 68/185 36.8%, REINVENT4 108/462 23.4%, 통합 176/647 27.2%)는 원본 5개 ADMET 회귀 예측 열(PPBR_AZ, VDss_Lombardo, Half_Life_Obach, Clearance_Hepatocyte_AZ, Clearance_Microsome_AZ; 결측 0건)에 동일한 물리적 범위 이탈 기준을 적용해 산출된 실측값임을 명시.

- #15 8.3절·표 7: DILI의 낮은 판별력(Lockbox ROC-AUC 0.579, 0.5 기준 민감도 55.4%·특이도 55.0%)과 본 후보군의 높은 경고율(DILI ≥ 0.5: 통합 93.7%, Tier C1 94.5%)을 구분해 설명.

- #16 8.3·8.4·8.6절·표 7의 `"거울상이성질체 분할"`·`"키랄 분할"` → `"입체이성질체의 구조 확인 및 개별 평가"`로 통일.

---
## 3. 추가 보강 (Week 3 본문 보완)

- 1.1절: `"주요 병인 인자"` 대신 Aβ 생성 관여 주요 효소라는 표현을 요약에 반영하고, 본문 1.1절에서도 Aβ 축적이 주요 병리 중 하나이며 타우·신경염증·시냅스 소실 등이 병존하는 다인성 질환이라는 서술을 유지하되 '주요 병인 인자'라는 표현은 피한다.

- 1.3절 파이프라인 흐름 문단(그림 1 바로 아래): 기존 "Part 1과 Part 2가 독립적으로 진행된 뒤"에서 "Part 1(ChEMBL 37 기존 화합물군)에서 선별된 Option C 185종을 출발 시드로 Part 2(REINVENT4)에서 신규 화학 공간을 확장한 뒤, 두 후보군을 통합한다"로 변경.

- 8.5절 결론 첫 문단: "Part 1과 Part 2를 독립적인 다단계 필터로 운영한 뒤" → "Part 1(ChEMBL Option C 185종)을 출발 시드로 Part 2(REINVENT4)에서 신규 화학 공간을 확장한 뒤 두 후보군을 통합한 흐름"으로 수정.

- 표 7에서 금지/기술/주의 문구 제거 후 객관적 후속 조치로 재서술:
  - "High AD 우선 검증 금지" → 표현 유지하되 금지형이 아니라 "High AD(≥0.40)는 0%이므로 High AD 우선 검증은 근거가 없으며"로 객관적 서술.
  - "과신 금지" 제거 → "경고율·판별력 수치를 과신하지 않는다" 대신 실제 해석 문장으로 대체.
  - "사례만 기술" 제거 → 핵심 결론은 통계적 증거(효과크기·q값)와 함께 서술.
  - "단정 금지/혼동 금지/우선 검증 금지/과신 금지" 등 모든 표현 제거.

- 표 8 하단에 "실제 계산에 사용한 반올림 전 원값(정밀 임계값)" 표를 추가하고, 본문·표 2·표 3에서는 소수점 4자리 표기만 사용한다. 원값은 아래 주석 표와 동일하게 보존.

---
## 4. 표 8 하단 부록에 추가할 "실제 계산용 반올림 전 원값" (Word 메모 #0 반영)

원 계산용 정밀 임계값 (본문·표 2·표 3에는 소수점 4자리로 표기, 아래 값은 실제 코드에 입력한 값):

| 항목 | 용도 | 원값 (반올림 전) |
|---|---|---|
| GCN Youden 임계값 | 표 2·BACE1 2-of-3 합의 | 0.24384154454834556 |
| GAT Youden 임계값 | 표 2·BACE1 2-of-3 합의 | 0.3246713823524972 |
| AttentiveFP Youden 임계값 | 표 2·BACE1 2-of-3 합의 | 0.3489111322869449 |
| BBB_Martins Youden J 임계값 | Mandatory 적용 | 0.7518613934516907 |
| AMES Safety Youden J(참고) | 참고용, 실제 선별 아님 | 0.6109269261360168 |
| AMES Safety 임계값(실제 적용) | Mandatory 적용 | 0.48056650161743164 |
| hERG Youden J(참고) | 참고용, 실제 선별 아님 | 0.8782287836074829 |
| hERG Safety 임계값(실제 적용) | Tier 1 적용 | 0.7394779920578003 |
| DILI Youden J(참고) | 경고 전용, 선별 미사용 | 0.05947868898510933 |
| 5HU1 Youden pK(참고) | Gate 3 selection/lockbox | 7.0073 (원문 보고값) |
| 4DJV Youden pK(참고) | Gate 3 selection/lockbox | 6.7674 (원문 보고값) |

참고: 위 원값은 `report/logs/_verified_evidence_pack.json`의 `stage2_bace1_3gnn.per_model.*.youden_threshold_exact` 및 `stage3_admet_extval_and_2tier.external_validation_vs_applied_cutoffs.*.ref_*_threshold`에 보존되어 있으며, 본문·표 2·표 3에는 소수점 4자리로만 표기한다.

---
## 5. (Week 3 추가) 표 2·표 3 읽기 쉬움 + 실제 계산 원값 보존 문구

- 표 2: "반올림 전 Youden 임계값" 열은 소수점 4자리로 표기하되, 실제 계산에 사용한 전체 정밀도 값은 부록(표 8 하단)의 원값 표를 참조한다고 75~76행 및 표 아래에 명시.
- 표 3: "Youden J 최대화 임계값" 열은 소수점 4자리로 표기, 실제 선별에 사용한 값(BBB≥0.7519, AMES<0.4806, hERG<0.7395)은 Safety-focused 선택이며 Youden(0.6109/0.8782)은 참고값임을 명확히 구분. 표 아래에 원값 표 참조 주석 추가.

---
## 6. 실행 계획 (Week 3 최종)

1. `report/final.md`를 아래 수정 사항이 모두 반영된 단일 버전으로 한 번 `write`한다.
2. 저장 후 `python skill/bace1-screening-report/scripts/md_to_docx.py report/final.md report/final.docx --pdf report/final.pdf` 실행.
3. `python skill/bace1-screening-report/scripts/validate_report.py --md report/final.md --docx report/final.docx --pdf report/final.pdf --json-out report/logs/validate_v5_v123.json` 실행, 종료 코드 0(PASS) 확인.
4. 검증 오류 잔류 시 1회만 `write` 또는 소수 `edit`로 교정 후 재검증, 불필요한 반복 수정 금지.

---
※ 이 교정 계획은 기존 보고서 목차·그림 8종·표 8종·디자인을 최대한 유지하면서 Round 3 Word 메모 17건과 선제 감사 31개 세부 수정사항을 빠짐없이 반영한 최종 보고서로 갱신하기 위한 계획 문서이다. `report/final.md`는 아래 수정 사항을 반영한 최종본으로 한 번 갱신한다.
