# Skill 변경 이력 (`bace1-screening-report`)

보고서 본문을 직접 수정하지 않고 Word 메모(Comment) 피드백을 Skill 지침에 반영한 버전 이력을 관리한다.

## v1.4.0 (2026-12-19) — 승인된 사전 구현·구성 요소 검증

- 사용자 승인 범위: R88+M8 및 Word/감사 근거 기반 Skill·별도 그림/표·렌더러/검증기/독립 감사. Solar·본문직접수정·최종보고서재생성·신규실험·유료API·삭제·업로드는 금지한다. 기존96행·피드백트래커·연구/보고서/그림은 보존한다.
- 별도 경로 `report/preimplementation/v140/`: 300DPI 그림1~8, 원행기반 표2~6(누락3/6복원), 동일8종의 표7A/B/C, 원정밀도팩트시트·셀계약·원수용체거리·구성요소렌더링시험. 그림7/8은 실제수용체Cα를배경으로각1쪽을사용하며 원SDF자세와분자/입체표기는유지한다. 로컬RDKit2022.09.5 사용범위를기록하고연구환경복원으로표현하지않는다.
- 새도구: `report_support.py`, `build_support_tables.py`, `prepare_structure_assets.py`, `verify_figure_contract.py`, `scripts/test_report_v140.py`, `scripts/verify_preimplementation_integrity.py`. 기존생성기·팩트시트·렌더러·검증기·독립감사·미러동기화를정비했다. 미러동기화의삭제후재복사방식을누적복사/차이검사로바꾸어기존파일을삭제하지않는다.
- Gate0~10·20쪽/11pt·과학가드레일·기존형식검사를유지하고 숫자인용의논문ID/제목/첫등장/양방향감사, 표2~6/7전셀·분할/수용체/단위대조, 독립PDF실셀·실행로그/모델/정상종료검사를추가했다. 승인v9기준본열람은허용하며다른버전대체·검사우회를계속확인한다.
- 초기회귀시험에서arXiv접두어·p/q경계반올림·표6C2내부라벨오류·PDF줄바꿈/셀경계문제를찾아수정했다. 기대값은원정밀도·실제C2분류501종·원수용체N/O–Asp정의에따른다. 구성요소시험은보고서PASS가아니다.
- 최종CLI연결점검에서전체원자료의큰메타데이터정수와작은p/q의표시자릿수를함께대조할때Decimal기본정밀도28이넘치는예외를발견했다. 값/임계값은그대로두고표시변환의로컬정밀도만충분히확보했으며 큰정수회귀및실제MD/DOCX/PDF CLI검사를추가했다. 첫동결기록은보존하고추가동결은전이해시체인으로기록한다.
- 독립감사의자식Python호출에도`-B`를전달하도록보완했다. 최종무결성검사가기존build_rep8_table캐시1개의변경을감지해외부원본사본으로복원했고,새로생긴report_support캐시는시험산출물폴더로이관해바이트를보존한다. 원3캐시의최종원해시일치와별도생성캐시를구분한다.
- 전체624파일해시스냅샷과기존지원도구백업은 외부 `C:/Users/DS/AppData/Local/Temp/opencode/bace1-preimplementation-20261219/`에보존했다. `script_hash_transition.json`의전후해시와승인근거·테스트기록을확인한후정상동결절차로매니페스트를갱신한다. 상세변경목록/무결성/실제시험결과는새인수인계문서와파생JSON을따른다.

## v1.3.2 (2026-12-18) — OpenCode 인계 정비·공통 작성 규칙·후속 검증 보류

### 최종 누적 (2026-12-19) — v9 8장·전장 피드백 통합 완료

- **v1.3.2 유지**, 8.1~8.4절·전장통합을기존R4-24에이어 **R4-25~R4-38**로누적했다. 총R88+M8의96개행을관리하며기존R74개/M8개를유지했다. M1·M5·M7검토확정과M6통합계획상태를갱신했고 **실제본문/그림/구현반영은승인대기**다.
- **새원본대조/과학정정**: AD적용코드/원CSV는1513개입력,1512는별도표준화고유모체다. 로컬RDKit2022.09.5의읽기전용대조에서647종저장4자리점수모두일치했다(연구환경복원/전체재현보장과구별). Low AD는낮은참조유사성·학습셋동일시금지. 복수입체열거183/C1 58과큰점수차경고67/C1 24를구분해과거정의오류를정정했다. ρ는낮은양의상관, 회귀경고는예측값이며인지악화특정원인귀속/PAMPA의BBB입증과장을제한했다.
- **서지·재현성**: 21DOI+2arXiv서지식별·관련성대조,4DJV/Cumming제목오류정정·DOI유지·5HU1 Scott연결확인. 전체저자/상세메타데이터를 `references/bibliography_provenance_v132.json`에보존했다. AMES4파일→본연구2335종·CNS5항목코드와원논문범위를구별하고전문/보충자료미확인을명시했다. 루트환경파일이없는점을찾아전체상대경로를지침에반영했다. 실제최종모델/설정은후속실행기록으로확정한다.
- **전장통합**: `plans/2026-12-19-integrated-revision-implementation-plan.md`에R/M·Word26메모·연구/보고서독립감사연결, 충돌우선순위·미확인범위·그림1~8/표1~7·숫자인용/반올림·렌더러/검증기/독립감사순서를통합했다. 권장15~18쪽·본문11pt·전체20쪽상한·대표그림각1쪽·문헌1~1.5쪽을정리했다. 과거오류/AI지침을본문에노출하지않고자동원셀검증을보존한다.
- **이력/무결성확인기준**: 확장스냅샷 `C:\Users\DS\AppData\Local\Temp\opencode\bace1-ch8-final-integration-baseline-extended-20261219.json`의기존615파일·보존대상588개해시를기준으로문서12개×3경로미러·고정스크립트5개/미러·원트래커·기존행보존을확인한다. 신규3종은8장근거/통합계획/서지provenance이며그3경로사본외임의파일을만들지않는다. 보고서·그림·연구자료·구현변경, Solar·보고서생성·신규실험·유료API·삭제·GitHub업로드는없다.
- **기존 캐시 보존**: 정식Skill 경로에만 존재하는 `scripts/__pycache__/`의3개 파일은 작업 전 스냅샷에도 있는 기존 상태다. 삭제·재생성·미러 복사 없이 원해시를 보존한다. 3경로 미러 비교는 배포용 문서·스크립트 전체를 대상으로 하며, 기존 캐시의 경로별 비대칭은 무결성 결과에 별도로 기록한다.

### 추가 누적 (2026-12-19) — v9 그림5·6 및7장 사용자 검토 완료

- **v1.3.2 유지**, 그림5·6 및7.1~7.3절·표7·그림7·8을 **R4-13~R4-24**, 체크리스트 H절과 `references/figures5_8_ch7_review_v132.md`에 연결했다. 기존 R1~R4-12·M 기록을 유지하고 M2·M3·M4의7장 해당 상태만 검토 확정/본문 반영 대기로 갱신했다. **8장은 미검토·이번 범위 제외**다.
- **원본 대조**: 후보647=645미확인+기존활성2·C1 146/C2 501, 골격146→318(+172,117.8%) 및 C1 비교 기준 차이를 확인했다. 그림6의분자q23/골격q11·C1 p/q·효과 방향과 기존 통계 정정을 연결했다. 3946221 외부보정 포함·3965121 외부분할 제외를예측원행에대조하고 민감도14행의n·δ·p·BH7 대응을 확인했다.
- **대표8종**: ChEMBL은고정목록/역할, REINVENT4는조건풀·골격/입체선호·정렬규칙을대조했다. 4209360은4DJV 단일접촉, 18642는대표8종중최고LLE이나양쪽Asp미접촉, 3965121은5HU1 Asp근접과양의Vina가공존한다. 현재그림의모든중원자·5HU1 Asp공용거리계산오류를찾고 원SDF16자세의수용체별N/O거리가TSV와대응함을확인했다. 원분자/자세는보존했다.
- **지침·후속 구현**: 표6복원·표7핵심/예측지표 분할구성, 그림7·8 각각한페이지확대·실제결합부위·범례/거리정비를기록했다. 과거7열상한과최신요청의관계를명확히하고 자동생성·ground-truth·셀검증정비는보류했다. 숫자인용·반올림·11pt/20쪽·자연스러운한국어·원자료보존을유지한다.
- **무결성 확인 기준**: 작업전스냅샷 `C:\Users\DS\AppData\Local\Temp\opencode\bace1-fig5-8-ch7-baseline-20261219.json`의기존612개파일·보존대상594개해시를기준으로확인한다. 변경문서7개의3경로미러·고정스크립트5개해시/미러·기존R기록/미변경M상태·피드백트래커를대조한다. 보고서·그림·연구자료·구현변경, 삭제·Solar·신규실험·유료호출·업로드는없으며 지침반영과최종보고서PASS는구별한다.

### 추가 누적 (2026-12-19) — v9 6장·표5 사용자 및 ChatGPT 공동 검토

- **v1.3.2 유지**, 6.1~6.5절·표5 검토를 **R4-01~R4-12**와 `references/reinvent4_ch6_review_v132.md`·누적 체크리스트 G절에 연결. 기존 R1~R3·M의58개기록행 및 피드백트래커 보존, 현재 다음 검토는7.1절.
- **생성 설계 정정**: A/B/C는본연구전략. 실제입력은 A43/B180/C 전이학습153·검증27·초기RL43개메모리로, 모든트랙185종직접투입/모든시드20261213통일을정정. 파일럿/본실행 실제시드는원매니페스트 보존. 보상15개·동일기준재선별·별도계산평가 및 Joint Pareto의혼합성격 구분.
- **후보집합·분석 대조**: B395/P3 73중복23→445+보완156(47+112−3)=601, 최종445+엄격보완17=462(C1 103/C2 359). 주트랙정렬기준132/278/52와소속132/285/52(A/B공유7) 확인. 최종두상태Joint Pareto 실제LLE·첫전선84=71+13·군내15.4/7.0% 대조.
- **통계 정정**: 전체69 BH q는두상태최대1.73647e−10/5HU1 4.59025e−10, AnyAsp q23=0.0194764. 과거범위오표기·Bonferroni p/BH q 혼동 및hERG 골격p0.247/분자q0.065 혼합 정정(골격q11=0.387623). 저장p에대한69/23/11 BH 대응과감사마스터의주요10개골격중앙값 비교 확인. 전체CNNaff와C1 결과·QED/LLE분자유의/골격미확인·hERG방향을정밀화, 유의성미확인을효과소멸로풀이하지 않음.
- **공통·보류 작업**: 자연스러운첫풀이/숫자인용/원정밀도보존·반복최소화 및20쪽·11pt·가독성 원칙 연결. 후속 표5/소표·그림5~6·검증기 동기화는 보류목록7절에 누적. 이번에는 지침·근거 문서만 정비하고 보고서·그림·연구자료·구현·시드·통계파일은보존, Solar/신규실험/유료호출/파일삭제/업로드 없음.
- **무결성 확인 범위**: 변경 문서7개의 정식·`.opencode/skills/`·`.agents/skills/` 3경로 바이트 일치, 보고서·그림·원통계·연구 코드·트래커 등 보존 대상240개 파일 해시, 고정 스크립트5개의 기존 해시/미러 및 기존609개 파일의 존재를 확인한다. 문서 반영 완료와 보고서/전체 검증 PASS를 구분한다.

### 추가 누적 (2026-12-19) — v9 5장 사용자·ChatGPT 공동 검토 완료

- **v1.3.2 유지**, 페이지 대신 5.1~5.4절·표 4·그림 4 내용 기준 관리. 사용자 ID **R3-01~R3-12**를 누적 체크리스트 F절과 `references/docking_ch5_review_v132.md`에 일대일 반영. 기존 R1·R2·M 행과 피드백 이력 보존, 현재 다음 검토는6.1절.
- **모델·설계 근거**: GNN/도킹 역할, GNINA의 실제 CNN 재평가·Selection 비교·병렬 자원 실측, 플랩·양성자화·두 구조 접근의 범위 기록. 실제 GNINA6.138시간과 준비 포함 배치6.821시간 구별.
- **과학적 보정**: Gate 1 0.308 Å는 Asp93 양성자화 fresh 다중 고리 입력, 최종 Asp289 양성자화의0.949 Å는 결정 고리 통제 입력으로 구분. 4DJV 반대 양성자화 대비 최적성의 전체 Selection 비교 근거는 미확인. 구조와 양성자화를 동시에 바꾼 비교의 인과 한계 유지. Elenbecestat의 폐쇄형 Vina도 음수이므로 양의 Vina 충돌군과 혼동하지 않음.
- **원본 집합 대조**: Option B117/P3 76 중복12→181, 보완125(93+33−1) 추가→306; 엄격 보완4 추가로 최종185. 패키징 코드의 C1 12+18+9+4=43/C2 87+55=142 및 상호배타 확인. C1 중8종은4DJV 통과 기준 미충족으로 모두 두 상태 확인군이라는 과장 차단. CHEMBL3965121의 최고 CNNaffinity 자세 Vina+4.638→−9.781 및 점수6.1798→7.2670 대조.
- **표·그림·문체**: Gate 검증과 후보 선별 분리, 필요 시 Gate 2 비교표 구성·번호/검증기 영향은 후속 확인. 그림4 왼쪽306/오른쪽185·범례121+142+39+4·전원5HU1 LLE·hERG 경고98/185(53.0%)와 원임계값 구분. 숫자 인용·공통 반올림·원값 보존, 용어·AI 지침성 문장 순화, 판독 가능한 확대 지침 연결.
- **작업 범위**: 문서 정비·읽기 전용 원본 대조와 변경 문서3경로 미러 확인만 수행. 보고서·그림·연구 데이터·검증/연구 코드 변경, 파일 삭제, Solar·신규 실험·유료 API·업로드 없음. 후속 구현 항목은 기존 보류 기록6절에 누적.

### 추가 누적 — v9 6~8페이지 사용자·ChatGPT 공동 검토 완료

- **버전 v1.3.2 유지**, 검토 범위 3.3절 후반~4.5절, 다음 검토 5.1절. 누적 체크리스트 E절 R2-01~R2-12 및 `references/admet_pages6_8_review_v132.md` 신설. 기존 R1·M 항목과 교차 연결하고 M4의 표 3 복원·M8(QED/용해도)을 검토 확정/본문 반영 대기로 갱신. 다른 기존 수정 항목·피드백 이력 보존.
- **반복·문체**: sigmoid 미보정 점수·CPU 환경 첫 설명 한 번 원칙, AI 지침성 문장 순화, 숫자 인용·지표별 표시 정밀도 및 원정밀도 보존을 연결.
- **모델·선별**: ADMET-AI/Chemprop D-MPNN 관계·선정 이유, BBB_Martins 학습 과제/B3DB 외부 검증 구분, 2-Tier 이유·공통 5개 조건군/9개 조건·추가 4조건, ClinTox/HIA/CNS MPO_5의 지표별 보조 전환 이유를 최종 코드·JSON에 대조.
- **정밀도 오류 추가 정정**: hERG Lockbox 원민감도 `0.8214676889375685`의 백분율 1자리는 **82.1%**(기존 82.2%는 이중 반올림). 원임계값 `0.7394779920578003`의 3자리 표시는 **0.739**(현재 그림 0.740 정정 예정). 연구 원자료·실제 임계값은 보존하며 후속 검증 기대값 정비에 기록.
- **분포·그림**: KS 첫 풀이·비단조 추이·33/19 분포 유사성 증가/미증가 표현, PAMPA 의미·예측 점수 두 봉우리와 집단 존재 증거의 구별, 그림 2 여섯 지표의 실제 단계별 중앙값·선별 관계, 그림 2·3의 가독성·반올림·중복 캡션 정리 지침 누적.
- **잔여 위험**: hERG Tier 1 실제 기준과 0.50 경고선 구분. 감사 마스터 재집계 hERG 396/647·75/146, DILI 606/647·138/146 확인. 예측 경고 비율과 실제 독성률을 구분하고 hERG/BRENK·QED·Caco-2의 역할·DILI의 낮은 판별력과 후속 실험 필요성을 명확화.
- **대조 범위·구현 보류**: 기존 소스·외부 검증 정밀 JSON·52항목 TSV·감사 마스터를 읽기 전용 대조. 보고서·그림·실험 데이터·스크립트 변경, Solar·재생성·유료 호출·업로드 없음. 전체 피드백 완료 후 표시/검증기 정비 기록에 이번 발견을 추가.

### 기존 v1.3.2 정비 이력

- **렌더러 정상 사본 복구**: 두 미러의 바이트 동일성 및 기존 고정 SHA-256(`75998a45…e21bd0`) 일치 확인 후 정식 `scripts/md_to_docx.py`를 복구. 복구 전 1,480바이트 파일은 `scripts/backups/2026-12-18-renderer-recovery/`에 바이트 보존 백업(`42428959…09b6a9`). 원인·주체 미확인, 추정하지 않음. 고정 스크립트 매니페스트 변경 없음.
- **버전 추적 정리**: 실제 v1.3.1에 뒤처진 `feedback_tracker.json`의 v1.2.4 메타데이터를 이번 지침 버전 v1.3.2와 일치시킴. 기존 피드백 `rounds`·해결 이력과 R1-01~R1-26·M1~M6 행은 보존.
- **전체 공통 규칙 신설**: `references/report_wide_writing_rules.md`에 최초 등장 순서 숫자 인용, 요약·인접 본문·표의 반복 인용 최소화, 필요한 근거 유지, 방법·CPU/GPU·점수 해석 주의사항 반복 정리, 과학적 정확성·자연스러운 문체·가독성 우선 및 11pt·공식 20쪽·그림 가독성 유지 명시. 기존 형식 지침·입문 지침·SKILL에서 우선 참조하도록 연결.
- **표시 정밀도**: ROC-AUC·MCC·Youden J·모델 예측 점수·효과크기 3자리, 민감도·특이도·정확도·비율 백분율 1자리, 도킹 점수·LLE·logP·QED·원자 간 거리 2자리, MW·TPSA 1자리, p/q 유효숫자 2~3자리(해석상 필요한 정밀도 보존). 계산 임계값·원본 정밀도·선정 결과는 유지.
- **문헌 계수 정정**: 기존 목록은 18항목·개별 논문 23편(11·12·15·17·18번에 각 2편). 문헌·DOI/arXiv 정보는 보존하고 후속 숫자 인용에서는 논문별 1개 번호로 분리 예정. 기존 문헌 항목 자체는 변경하지 않음.
- **수정 목록 추가**: M7(`CHEMBL3946221` 외부 보정셋 1/2,941 포함, 두 화합물 모두 제외라는 v9 8.1절 오류), M8(그림 2의 QED를 용해도로 잘못 설명)을 등록. 본문 반영 대기 상태 유지.
- **구현 보류 기록**: `plans/2026-12-18-opencode-maintenance-and-deferred-validation.md`에 숫자 인용·반올림 표시·자동 표 7·독립 감사의 일괄 정비 및 검증 기능 보존 조건 기록. 이번에는 검증 프로그램 변경·보고서 재생성·실험·Solar 실행 없음.

## v1.3.0 (2026-12-17)
- **사용자 PDF 피드백(`final(2).pdf`, 34건) + 독립 과학 감사 기반 전면 보고서 구조·시각화·검증기 업그레이드 (기존 `experiment/` 데이터·그림 불변)**:
  - **보고서 전용 고가독성 300 DPI 한국어 그림 생성기 신설 (`scripts/generate_report_figures.py`)**: GPU 없이 원본 `experiment/` 데이터만 읽어 `report/figures/fig_01`~`fig_08` 8종 자동 생성. ① 그림 1 직관 한국어화, ② 그림 2 핵심 6지표(BBB·AMES·Caco-2·QED + 잔여 위험 hERG·DILI) 대형 분포도, ③ 그림 3 비단조 평균 KS + CNS 근접 상위 8개 vs 이탈 상위 8개 균형 비교(52행 난독 히트맵 대체), ④ 그림 4 ChEMBL 185 2-상태 지형·LLE-hERG, ⑤ 그림 5 Morgan PCA + 비이성질체 스캐폴드 다양성 확장(`146 → 318종`, 기존 캡션-그림 불일치 해소), ⑥ 그림 6 단계 비교 + 분자/스캐폴드 군집 보정 효과크기 포레스트(보상 포함 2D vs 미포함 3D 분리), ⑦ 그림 7·8 ChEMBL 4종·REINVENT4 4종 대형 2D 구조 + 3D Asp93/Asp289 결합 자세(깨알 메타 텍스트를 신규 표 7로 분리).
  - **독립 감사에서 적발된 과학적 오류 7종 원천 차단 (`SKILL.md`, `scripts/validate_report.py`)**: ① BBB 외부 검증셋 `B3DB(Meng et al., 2021)` vs 학습셋 `Martins` 혼동 차단, ② REINVENT4 정수 시드(`20261214~20261227`) 날짜 오서술 차단, ③ DeNovo `601종` 교차도킹 대상 인과 오류 차단, ④ Tier C1 분자 `δ=+0.222` vs 스캐폴드 중앙값 `δ=+0.167` 라벨 오류 차단, ⑤ 회귀 외삽 경고 `"실측값"` 오표현 차단, ⑥ 3D 도킹 `"완전히 독립적인 검증"` 과장 차단, ⑦ ADMET 개선/비개선(`33` vs `19`개) 균형 서술 의무화.
  - **학부생 가독성·서사 구조·참고문헌·레이아웃 정비**: 2~6장 `연구 목적 → 모델 선정 이유 → 적용 방법 → 주요 결과 → 결과의 의미` 흐름 표준화, 첫 등장 용어 풀이, 불필요 영어(`Mandatory`)·어색한 표현(`기지`, `(소수점 4자리)`)·반복 문단·구 표 7/표 8 제거(세부 환경·정밀 임계값은 재현성 매니페스트로 이관), DOI 검증 학술 참고문헌 18편(`references/academic_references_verified.md`, 알츠하이머병·BACE1 임상 실패 문헌 포함) 추가, `scripts/md_to_docx.py` 모든 제목 `keep_with_next`/`keep_together` 및 `widow_control` 강화(고아 제목·불필요 공백 방지, 권장 `15~18쪽` / 최대 `20쪽`).

## v1.2.5 (2026-12-16)
- **Solar Pro 4 Reasoning 비교 테스트(`OFF` · `high` · `max`) 결과 반영 및 `reasoning_effort: "max"` 기본 설정 채택**:
  - **프로젝트 `opencode.json` 및 `SKILL.md` (`0절`) 업데이트**: `upstage/solar-pro4`의 기본 설정을 `reasoningEffort: "max"`(`variants` 6단계 `none`~`max` 명시), Context `524,288` tokens (512K), 최대 출력 `131,072` tokens (128K), `temperature` 미지정(Upstage 서버 기본값), OpenCode `v2.0.11+`·`@ai-sdk/openai-compatible`·`strip-upstage-store` 플러그인·GPU-free 실행 사양으로 명문화. 차선 실용 하한 `#high` 및 `OFF`/`none` 비권장 정책 병기.
  - **과잉 직역(금지 표현·내부 변수명 역인용) 차단 규칙 신설 (`SKILL.md` 3절 9호, `scripts/validate_report.py` `Gate7_Hygiene`)**: `max` 모드 테스트(Task A)에서 확인된 "노출 금지 사항 준수 확인" 절 생성 및 금지 문구·내부 변수명(`warning_unreliable_reg_extrapolation`, `verified_canonical_counts`, `experimental_bace1_leakage_note`, `superseded_errata_guardrails`, `C1_OptionB_DualConfirmed`, `C1_4DJV_OpenFlap_Rescued`) 역인용을 준수 확인·부정 설명 목적이라도 원천 금지 및 자동 차단.
  - **비교 테스트 재현 아카이브 및 한계·정오표 기록**: `references/reasoning_benchmark_v125.md` 신설 및 `report/logs/reasoning_benchmark_v125/`에 입력·설정·원본 출력 6건·DB 검증 로그·읽기 전용 재평가 스크립트(`evaluate_benchmark_readonly.py`)·재평가 결과 보존. 단일 실행(`n=1`)·짧은 컨텍스트(`14K~28K`) 한계 및 `E-Bench-hERG`(테스트 프롬프트의 보조 `sens_ge_0.90` `0.657369` [90%→86.6%] vs 실제 Tier 1 선별 `safety_focused` `0.739478` [85%→82.2%]) 구분을 명확히 문서화.

## v1.2.4 (2026-12-16)
- **`v5_v123_draft` 전수 감사 기반 검증기 정규식 버그 2건 수정 + 잔여 지침 문구·중복 숫자 차단 + 20쪽 수렴 규칙 + 3연속 edit 오류 중단 가드레일 강화**:
  - `scripts/validate_report.py` **버그 1 수정**: `INT_RE`·`DECIMAL_RE`·`ID_TOKEN_RE`·`collect_source_numbers`의 `\w` 경계가 한글(`행`, `종`)에 매칭되어 `2,897,819행`을 `2,897`로, `544,474종`을 `544`로 부분 절단하던 버그를 ASCII 경계(`(?<![A-Za-z0-9_.-])(?<!\d,)...(?![A-Za-z0-9_.]|,\d)`)로 완전 수정(정상·오류 21개 회귀 테스트 `21/21 PASS`).
  - `scripts/validate_report.py` **버그 2 수정**: `has_unnegated_claim()` 헬퍼를 도입하여 `PAMPA_NCATS` 이중 분포 및 알츠하이머 다인성 서술에서 과학적으로 올바른 부정문(`"...존재한다고 단정하지는 않는다"`)은 통과시키고 긍정 단정 과장(`"...실제로 존재한다"`)만 정확히 차단하도록 수정.
  - `scripts/validate_report.py` & `SKILL.md` & `references/beginner_friendly_writing_guide.md`: 잔여 작성 지침성 문구(`부르지 않도록 주의`, `혼동하지 않도록 서술`, `분명히 기술한다`, `정도로만 기술한다`, `명확히 서술한다`, `확정할 수 없다고 서술`, `사례만 기재`, `경우로 기술`, `기술하는 것은 사실이 아니다`, `정확한 표현은`, `322종을 사용하지 않는다`), 내부 키(`input_rows=`, `valid_smiles=`, `invalid_smiles=`, `_verified_evidence_pack`), 중복 괄호 표기(`2,897,819행(2897819행)`), 용어 오기(`두 약물의 Safety-focused` → `두 독성 항목(AMES·hERG)의 Safety-focused`, `AMES Safety Youden J` → `AMES Youden J`) 차단 추가.
  - **20쪽 수렴 지침 및 그림 최대 높이·간격 미세 조정**: 표 8 하단의 반올림 전 9개 정밀 임계값은 별도 11행 표 대신 **누락 없는 간결한 각주**로 정리하고 `4.2절`·`6.4절`의 반복 설명을 압축하도록 명시; `scripts/md_to_docx.py`의 그림 최대 높이 상한(`가로형 11.6→9.5 cm`, `정사각 13.0→11.5 cm`, `세로형 18.4→16.0 cm`), 여백(`1.65/1.25 cm`), 줄간격(`1.05`) 및 표 글꼴(`8.2 pt`)을 조정해 본문 `11.0 pt`·300 DPI 비율·그림 내부 글씨 가독성을 유지하면서 정확히 `20쪽 이하`에 수렴.
  - **실행 가드레일 강화**: 다음 Solar Pro 4 실행 래퍼(`run_solar_pro4_v124.py`)의 동일 `edit`·도구 연속 오류 중단 한도를 **`4회 → 3회`**(`MAX_CONSECUTIVE_ERR = 3`, 누적 `edit` 오류 상한 `8회`)로 강화하고 `SKILL.md`에 반영.

## v1.2.3 (2026-12-16)
- **Word 메모 피드백 Round 3 (`reviewed_v3.docx`, Comments `#0`~`#16`, 17건) 및 전체 선제 감사 반영 (기존 8장 목차·그림 8종·표 8종·디자인·11pt·≤20쪽 유지)**:
  - **Comment #0 (작성 지침성 메타 문구 전면 제거 + 임계값 소수점 4~6자리 가독화)**: 보고서 본문·표 7에 남아 있던 AI 작성 지침성 표현(`"혼동하지 않도록 주의"`, `"구분해 서술해야 한다"`, `"기술해야 한다"`, `"단정 금지"`, `"혼동 금지"`, `"과신 금지"`, 내부 `SSOT`·`_verified_evidence_pack.json` 키 노출 등)을 객관적 학술 문장으로 전환하도록 지침·`Gate7_Hygiene` 보강; 본문·표 2·표 3의 임계값은 소수점 4~6자리로 표시하고 반올림 전 전체 자릿수는 부록(표 8 하단 주석) 및 Skill에 보존.
  - **Comment #1 (부제목 `(v2)` 삭제)**, **#2·#3 (요약 BACE1 표현 → `"Aβ 생성에 관여하는 주요 효소인 β-세크레타아제 1(BACE1)"`)**, **#4 (1.2절 → `"분자량 및 위상학적 극성 표면적(TPSA)"`)**, **#6 (3.2절 → `"외부 데이터에서의 일반화 성능을 평가"`)**, **#7 (표 3 열 제목 → `"Youden J 최대화 임계값"`)**.
  - **Comment #5 (1.3절·8.5절 Part 1/Part 2 연계 흐름 정정)**: Part 2(REINVENT4)는 Part 1(ChEMBL Option C 185종)을 출발 시드로 활용해 신규 화학 공간을 확장한 뒤 두 후보군을 통합한 구조이므로 `"독립적으로 진행"` 표현 전면 제거.
  - **Comment #8 (4.5절 KS 거리 비단조성 + 자연스러운 분포 표현)**: 평균 KS 거리(`0.3964 → 0.3000 → 0.3030 → 0.2988 → 0.3429`)가 모든 단계·항목에서 일관되게 감소한 것은 아님을 객관 서술하고, `"이봉성"`·`"이분성"`을 `"두 개의 봉우리로 나뉘는 분포(이중 분포)"`로 순화.
  - **Comment #9 (5.4절·표 4 `306종` 교집합 오기 정정)**: 원본 `tier1_4DJV_crossdock_summary.json` 대조로 `306종`이 `5HU1 ∩ 4DJV` 교집합이 아니라 **`5HU1` 도킹 후 `4DJV` 교차도킹 대상으로 선정된 합집합(`Option B 117 ∪ Pareto P3 76 ∪ 표적 구출군 125`, 중복 제거)**임을 반영.
  - **Comment #10 (5.4·8.2·표 7 CNNaffinity 표현 통일)**: `"실험 pKi/pIC50의 근사치"` → **`"결합 친화도에 대한 계산적 예측 지표"`**.
  - **Comment #11·#13 (6.2·6.4절 `Joint Pareto P3 84.5%` 분자/분모/비교 집단 명시 및 과장 해석 제거)**: 원본 `build_denovo_final_optionC_package.py` 및 `final_denovo_optionC_integrity_and_stats.json` 대조로 통합 647종(`REINVENT4 462` vs `ChEMBL 185`) 공동 1차 프론트 `84`종 중 REINVENT4 `71`종(`71/84 = 84.5%`, ChEMBL `13/84 = 15.5%`)임을 명시하고, 표본 크기 차이와 In-Loop 2D 지표 포함으로 인해 공동 Pareto 우월성 단정 금지.
  - **Comment #12 (6.3절 GNN 평균 예측 점수 + RL 보상 15개 항목 vs 생성 후 별도 평가 구분)**: 원본 `prod_track*.toml`·`score_bridge_client.py` 대조로 `"GNN 평균 확률"` → `"GNN 평균 예측 점수"` 정정 및 RL 보상 포함 15개 항목(외부 8 + 내장 7)과 생성 후 별도 평가 항목 구분 명시.
  - **Comment #14 (8.1절 회귀 외삽 경고 `23.4% / 27.2%` 원본 검증 완료)**: `final_denovo_optionC.tsv`에 파생 경고 열은 없었으나 기반 5개 ADMET 회귀 열(`PPBR_AZ`, `VDss_Lombardo`, `Half_Life_Obach`, `Clearance_Hepatocyte_AZ`, `Clearance_Microsome_AZ`)이 462종 전체에 결측 `0`건으로 존재하며 `apply_audit_remediations.py`가 ChEMBL 185종과 동일 기준으로 `108/462(23.4%)`·통합 `176/647(27.2%)`을 결측 오처리 없이 산출했음을 팩트시트와 8.1절 지침에 반영.
  - **Comment #15 (8.3절·표 7 DILI 낮은 판별력 vs 높은 경고율 구분)**: 외부 Lockbox 낮은 판별력(`ROC-AUC 0.579`, `0.5` 기준 민감도 `55.4%`·특이도 `55.0%`)과 후보군 높은 경고율(`93.7%/94.5%`)을 분리 서술.
  - **Comment #16 (8.3·8.4·8.6·표 7 입체이성질체 표현 통일)**: `"거울상이성질체 분할"`·`"키랄 분할"` → **`"입체이성질체의 구조 확인 및 개별 평가"`**.
  - **선제 감사 보완**: `"수소 결합 acceptor"` → `"수소 결합 수용체"`, `"Admet-AI"` → `"ADMET-AI"`, 일반 큰 정수 천 단위 쉼표 통일; `validate_report.py`에 `Gate7_Hygiene`·`Gate8_ScientificAccuracy` 자동 차단 규칙 전면 확장.

## v1.2.2 (2026-12-15)
- **`v3_final` 최종 미세 마감 4건 반영 (나머지 본문·수치·그림·표 불변)**:
  - **작성 지침성 메타 문구 본문 노출 차단(`1.1절`, `3.1절`, `4.5절`)**: `SKILL.md` 및 `scripts/validate_report.py`(`Gate7_Hygiene`)에 작성 지침성 문구(`"지나치게 전문적이거나 과장된 표현은 피하고, 대학생이 이해하고 설명할 수 있는 수준으로 서술한다"`, `"보고서 전체에서 이 표현을 일관되게 사용한다"`, `"방향이 반대로 서술되지 않도록 주의한다"`) 본문 삽입 금지 및 자동 차단 추가.
  - **`6.3절` `"미실험 풀"` 표현 정정**: `SKILL.md` 및 `scripts/validate_report.py`(`Gate8_ScientificAccuracy`)의 금지 패턴을 `미실험 (후보|풀|645|183|144|462)`로 확장하여 6.3절 민감도 분석까지 `"조사한 데이터베이스 범위에서 BACE1 실험 활성 기록이 확인되지 않은 후보"`로 100% 일관화.

## v1.2.1 (2026-12-15)
- **Word 메모 피드백 Round 2 (`reviewed_v2.docx`, Comments `#0`~`#7`) 외과적 반영 (기존 `v1.2.0` 8장 목차·그림 8종·표 8종·디자인 유지)**:
  - **Comment #0 (1.1절 질병 선정 동기 + 알츠하이머 다인성 주의)**: 2학기 약리학 수업(알츠하이머병·아밀로이드-β 축적 학습) 및 주변 알츠하이머병 지인 경험을 대학생 수준으로 자연스럽게 서두에 추가하고, 알츠하이머병 발병 원인을 Aβ 축적 단일 원인으로 단정하지 않고 다인성 질환(타우·신경염증·시냅스 소실 등 포함)으로 서술하도록 `SKILL.md`·`beginner_friendly_writing_guide.md`·`validate_report.py` 보강.
  - **Comment #1 (2.2절 canonical SMILES 중복 제거 범위)**: 염 제거 미수행 원칙과 일치시켜 `"여러 염 형태"` 중복 제거 표현 금지 및 RDKit canonical isomeric SMILES 문자열 동일 중복(`165`건) 범위만 서술하도록 명시.
  - **Comment #2 (2.3절 Ro5 제외 조건)**: 4개 중 `3개 이상 충족`(`2,501,910`종) 선별 기준에 맞춰 제외된 `395,729`종은 `"1회 이상 위반"`이 아니라 **`"2개 이상 위반(0/4: 5,774 + 1/4: 88,188 + 2/4: 301,767)"`**으로 정확히 정정.
  - **Comment #3 (3.1절 및 보고서 전체 GNN sigmoid 출력값 표현)**: `bace_full_prediction_summary.json` `notes[0]`에 근거해 `"실제 활성 확률"`/`"활성일 확률"` 표현을 전면 금지하고 **`"확률 보정이 확인되지 않은 모델 예측 점수(sigmoid 예측 점수)"`**로 통일.
  - **Comment #4 (3.4절 벤치마크 중복 `567` vs `291` 구분)**: 전체 Ro5 벤치마크 중복 **`567`종**과 2-of-3 합의 활성(`420,156`종) 내 실제 제외분 **`291`종**을 구분하고 `420,156 − 291 = 419,865`종 산술을 명시.
  - **Comment #5 (4.5절 ADMET 52항목 CNS 분포 유사성 방향)**: `admet_52_analysis_summary.json` 원본 대조를 통해 반대로 서술된 표현을 **`"BACE1 후보 풀(419,865종) 대비 CNS 승인 약물(388종) 분포에 더 가까워진 항목이 최종 185종에서 33개, 핵심 43종에서 31개"`**로 정정.
  - **Comment #6 (5.3절 Gate 2 `5HU1_ASP93H_ASP289m` Asp 접촉 수)**: `gate2_gate3_validation_summary.json` 원본 대조로 비동결 비교 상태 `5HU1_ASP93H_ASP289m`의 정확한 수치(`Any 6/6, Dual 3/6, Asp93 ≤ 3.5 Å = 5/6, Asp289 ≤ 3.5 Å = 4/6`)를 동결 상태 `5HU1_ASP93m_ASP289H`(`Any 5/6, Dual 4/6, Asp93 = 4/6, Asp289 = 5/6`)와 구분 명시.
  - **Comment #7 (7장 및 보고서 전체 `645종` 표현 통일)**: `"미실험 후보 645종"` 표현을 전면 금지하고 요약·본문·표·결론 및 `generate_pipeline_figure.py` 전체에서 **`"조사한 데이터베이스 범위에서 BACE1 실험 활성 기록이 확인되지 않은 후보 645종"`**(표 축약: `"BACE1 실험 활성 기록 미확인 후보(조사 DB 범위)"`)으로 통일.
  - **작업 위생 및 여백·간격 미세 조정**: `SKILL.md`에 `report/` 폴더 내 임시 `.py` 스크립트 생성 금지(`_verified_evidence_pack.json`만 읽기) 명시; `scripts/md_to_docx.py`의 본문 `11.0 pt` 및 그림 가독성 폭을 그대로 유지하면서 표 뒤 빈 문단 줄간격·문단/제목/그림 여백을 미세 조정해 `20쪽 이하` 수렴 안정성 확보; `scripts/collect_audit_summary.py` 및 `scripts/validate_report.py`(`Gate4_Rubric` + `Gate8_ScientificAccuracy`) 동기 업데이트.

## v1.2.0 (2026-12-15)
- **`v2_draft` 정밀 과학 감사 및 구조 전면 개편 (독립 장 구성 + 11대 과학적 정확성 가드레일 + 풀사이즈 그림 가독성)**:
  - `scripts/collect_audit_summary.py`: 원스톱 검증 팩트시트(`report/logs/_verified_evidence_pack.json`, ~26 KB) 자동 생성으로 전면 확장 — Lipinski 염 제거 미수행 명시, 3-GNN CPU 추론·모델별 Cal/Lockbox AUC·반올림 전 임계값, ADMET 외부 검증 참고값(Youden) vs 실제 선별값(Safety-focused `0.4806`/`0.7395`) 구분, GNINA `5HU1_ASP93m_ASP289H` vs `4DJV_aligned_ASP93H_ASP289m` 양성자화 구분 및 Gate 1 공결정 2종 리도킹, REINVENT4 비교 참조 DB 범위 신규성, 단계별 실제 시드(`2026`/`20261213`/`20261214~19`/`20261221~27`), `MoleculeNet BACE 1,513` AD 참조셋 구분, 사전학습 누출 미상 한계 일체 포함.
  - `SKILL.md` & `references/beginner_friendly_writing_guide.md` & `references/report_style_and_rubric.md`: 기계적 `①~⑥` 소제목 및 `독자 확인 포인트` 남발 제거, **Lipinski(2장) → GNN(3장) → ADMET(4장) → GNINA(5장) → REINVENT4(6장)** 독립 장 구성 + 자연스러운 4단 흐름(원리→기준 이유→적용 기준→결과·해석), ChEMBL + DeNovo 대표 4종 결합 플레이트 모두 수록(총 8종 그림), 목표 `16~19쪽`(본문 11pt, 하드 상한 20쪽).
  - `scripts/md_to_docx.py`: 그림 내부 글씨 판독성 보강(가로형 최소 `14.8 cm`~`17.2 cm`, 정사각 `13.0~14.2 cm`, 세로형 4패널 `representative_4_combined_plate` 최대 높이 `19.2 cm` 허용).
  - `scripts/validate_report.py`: `Gate8_ScientificAccuracy` 신설(`염 제거` 오기, 3-GNN GPU 추론 오기, `5HU1`/`4DJV` 동일 양성자화 오기, `High AD 우선 검증` 모순, `완전 무누출` 단정, 실제 AMES/hERG 선별 임계값 누락 자동 차단) 및 ChEMBL/DeNovo 대표 플레이트 2종 동시 수록 검증 추가.
  - `scripts/generate_pipeline_figure.py`: 비교 DB 기준 신규성 및 BACE1 활성 기록 미확인 645종 표현 정확화.

## v1.1.2 (2026-12-15)
- **`v2_final` `edit` 루프 중단 교훈 반영 (안전·비용 가드레일 및 교수님 실제 조건 우선화)**:
  - `SKILL.md`: ① 초안 작성 전 전체 목차·절별 분량 계획 필수화, ② 대규모 수정 시 부분 `edit` 반복 대신 `write` 일괄 재작성 의무화, ③ 동일 도구 오류 3회 연속 발생 시 즉시 반복 중단 및 전략 전환 규칙 추가, ④ 임의 `37 KB` 바이트 제한 집착 제거 → 교수님 실제 조건(`본문 11.0 pt, 최대 20페이지 이하`)을 `md_to_docx.py --pdf` 실측 페이지로 직접 검증하도록 전환, ⑤ 실행 한도(`30분` 또는 세션 비용 `$3.00` 도달 시 자동 중단, 자동 재실행 금지 및 원인 보고) 명시.
  - `references/report_style_and_rubric.md` & `scripts/validate_report.py`: 임의 `recommended_max_md_bytes: 38000` 제거, 교수님 실제 조건 `1 <= pages <= 20` 및 본문 `11.0 pt` 중심 검증 유지.
  - 실행 래퍼(`run_solar_pro4_report.py`): 실시간 벽시계 `1,800초(30분)` 워치독, 실시간 누적 비용 `$3.00` 한도 초과 시 OpenCode 서버 세션 즉시 중단(`/session/{id}/abort`) + 클라이언트 프로세스 종료, 자동 재실행 금지 구현.

## v1.1.1 (2026-12-15)
- **`v2` 1차 생성(23쪽 초과) 시각·분량 감사 반영 (20쪽 상한 수렴 및 표·그림 가독성 보강)**:
  - `SKILL.md` & `references/beginner_friendly_writing_guide.md`: 6단계 서술(①~⑥)을 24개 `###` 소제목 대신 각 절 내 간결한 굵은 라벨 목록(항목당 1~2문장)으로 표준화하고 `final.md` 목표 크기를 `28~37 KB`로 명시하여 `15~18쪽`(≤20쪽)에 수렴하도록 조정, 빠른 SSOT 우선 조회 원칙 및 문서 말미 메타 문구 금지 추가.
  - `references/data_contract_and_ssot.md`: `그림 1`(`fig_01_pipeline_overview_funnel.png`)의 실제 2-레인 가로형 흐름도 구성을 정확히 명시(독자 확인 포인트 설명 일치 보장).
  - `scripts/md_to_docx.py`: 3열 부록 출처표 고정 열 폭(`[1.8, 10.6, 5.0] cm`) 및 경로 줄바꿈(`\u200b`) 적용으로 `[S1]`/`[F1]` 코드 열 눌림 해결, 가로형 그림 최소 가독 폭(`13.0 cm`) 보장.
  - `scripts/validate_report.py`: JSON 출력에 `md_bytes` 및 `recommended_max_md_bytes: 38000` 노출.

## v1.1.0 (2026-12-15)
- **Word 메모 피드백 Round 1 (`reviewed_v1.docx`, Comment #0) 전면 반영**:
  - `references/beginner_friendly_writing_guide.md` 신설: 화학·딥러닝 초심자도 이해하고 작성자 본인이 교수님께 직접 설명할 수 있도록 6단계 표준 서술 프레임워크(① 무엇을 하는 단계인가 → ② 왜 필요한가 → ③ 어떤 AI 모델을 사용했는가 → ④ 어떤 원리로 작동하는가 → ⑤ 선별 기준 → ⑥ 결과 및 의미), 4대 AI 모델(3-GNN·ADMET-AI·GNINA 3D CNN·REINVENT4 RL) 직관적 작동 원리 해설, 전문용어·약어 첫 등장 시 쉬운 한국어 풀이 사전, 통계 수치 의미 병기 규칙, `독자 확인 포인트` 작성법 및 `v1` 오탈자 방지 체크리스트 추가.
  - `scripts/generate_pipeline_figure.py` 신설: `experiment/REPORT_DATA_INDEX.json`의 공식 검증 수치를 읽어 보고서 앞부분에 배치할 300 DPI 한국어 전체 연구 흐름·단계별 후보 압축 퍼널 그림(`report/figures/fig_01_pipeline_overview_funnel.png`)을 GPU 없이 자동 생성.
  - `SKILL.md` & `references/report_style_and_rubric.md`: 6단계 서술 구조 의무화, 본문 표/그림 캡션의 긴 파일 경로를 짧은 출처 코드(`[S1]`/`[F1]`)로 간소화하고 보고서 말미 **부록 출처 목록 표**로 분리 정리, 가독성 중심 목표 분량 `14~18쪽`(본문 11pt, 하드 상한 `20쪽` 엄수)으로 재설계.
  - `scripts/md_to_docx.py`: 표 제목(`표 N.`)에 `keep_together=True` 추가(2~3쪽 표 제목 줄 분할 차단) 및 `독자 확인 포인트` 시각 들여쓰기 적용.
  - `scripts/validate_report.py`: `Gate7_Hygiene` 추가(일본어 문자 혼입, `β-세팅`·`복부 구출`·`돌연변이 상태`·`기지국`·`ymax` 등 `v1` 오탈자 자동 차단), `Gate4_Rubric`에 전체 흐름도 그림(`fig_01_pipeline_overview_funnel.png`) 삽입 검증 추가, `Gate6_Pages` 목표 범위 `10~18쪽`(하드 상한 `20쪽`) 반영.

## v1.0.3 (2026-12-15)
- **v1_r2 시각·형식 감사 반영 (캡션 내 대괄호 이미지 파싱 오류·중복 그림 제목·표 헤더 고아 행·ChEMBL 대표 4종 ID 정정)**:
  - `scripts/md_to_docx.py`: `IMG_RE`를 캡션 내부 `[...]` 허용 정규식으로 수정(`representative_4_combined_plate.png` 원문 텍스트 노출 차단), 표 헤더 행 모든 셀에 `keep_with_next=True` 적용(페이지 하단 표 헤더 단독 고아 방지).
  - `scripts/validate_report.py`: `IMG_RE` 동일 수정 + `Gate3_UnparsedImage`(미파싱 `![` 줄 차단) + `Gate3_DuplicateCaption`(이미지 상단 중복 `**그림 N.**` 문단 차단) 추가.
  - `references/data_contract_and_ssot.md`: `representative_4_combined_plate.png` ChEMBL 대표 4종 ID를 원본 `final_candidates_integrity_summary.json`과 100% 일치(`CHEMBL6193479`, `CHEMBL4209360`, `CHEMBL5925403`, `CHEMBL3965121`)하도록 정정.
  - `SKILL.md`: 중복 `**그림 N.**` 문단 금지 및 한국어·영문 전문 용어/화합물 ID 자체 교정 규칙 명시.

## v1.0.2 (2026-12-15)
- **v1 재생성 시각·형식 감사 반영 (22쪽 초과 및 중복 그림·표 분할·인라인 렌더링 개선)**:
  - `scripts/md_to_docx.py`: 굵은 글씨 내부 백틱(``**`...`**``) 및 이탤릭(`*...*`) 인라인 파싱 수정, 모든 표 행 `w:cantSplit` 적용(페이지 경계 행 분할 차단), `표 N.` 제목 `keep_with_next` 적용, 문서 말미 빈 페이지 유발 `<!-- pagebreak -->` 무시, 하단 중앙 페이지 번호(`- PAGE / NUMPAGES -`) 추가, A4 여백(`1.8/1.5 cm`)·표(`8.5 pt`)·최대 그림 높이(`11.8 cm`) 조정(본문 11.0 pt 엄수).
  - `scripts/validate_report.py`: 동일 그림 중복 삽입 차단(`Gate3_DuplicateFigure`) 및 고유 그림 수 대비 DOCX `word/media/` 실삽입 교차 검증 보강.
  - `SKILL.md` & `references/`: 임시 근거 JSON 출력 경로를 `report/logs/_verified_evidence_pack.json`으로 고정(3경로 Skill 미러 무결성 100% 유지), 고유 그림 6~7종·`final.md` 15~20 KB·10~12쪽 수렴 예산·각 그림 실제 내용 명세(`representative_4_combined_plate.png` = ChEMBL 대표 4종) 및 `PASS` 전 아카이브 금지 규칙 명시.

## v1.0.1 (2026-12-15)
- **사전 생성 시각 점검 반영 (v1 재현 개선)**:
  - `SKILL.md` & `references/report_style_and_rubric.md`: 그림 Markdown 단독 줄·무백틱 규칙, 실제 그림 포함 10~12쪽 밀도 관리, 정확한 계층 산술(`미실험 645 = 미실험 Tier C1 144 + Tier C2 501`, `통합 647 = Tier C1 146 + Tier C2 501`) 명시.
  - `scripts/validate_report.py`: DOCX `word/media/` 실제 삽입 이미지 개수 교차 검증 게이트 추가 (텍스트 오렌더링 원천 차단).
  - `scripts/md_to_docx.py`: `{width=..cm}` 및 세로형 그림 최대 높이(`15.5 cm`) 자동 맞춤 보강.

## v1.0.0 (2026-12-15)
- **초기 제작**: 교수님 공식 예제 ZIP 2종(`W13_학생실습_보고서예시포함 (2).zip`, `ai_synthesis_final_project_example.zip`) 구조 준수.
- **SSOT 우선 설계**: `experiment/REPORT_DATA_INDEX.json` 및 `experiment/final_audit_remediation/` 최우선 참조, 정오표 금지어(`seed=42`, 스캐폴드 `322`, 미보정 유의 단정) 자동 차단 내장.
- **형식·검증 규격**: 본문 `11pt` (`맑은 고딕`), 최대 `20쪽` (권장 `10~12쪽`), 7대 자동 검증(`validate_report.py`), GPU-free 실행 지원.
- **피드백 루프 구축**: `extract_docx_comments.py` (OOXML `comments.xml` + 본문 앵커/절 추출) 및 `manage_feedback_loop.py` (버전 보존·피드백 추적·전후 비교) 구축.
- **미러링**: `skill/`, `.opencode/skills/`, `.agents/skills/` 3개 경로 바이트 동일 미러링 완료.

### Round 1 / Comment #0 → Skill v1.1.0 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,references/report_style_and_rubric.md,references/data_contract_and_ssot.md,scripts/generate_pipeline_figure.py,scripts/md_to_docx.py,scripts/validate_report.py`
- **반영 요약**: Round 1 Word comment fully incorporated into Skill v1.1.0: 6-step beginner-friendly stage structure, 4-model intuitive explanations, glossary & stat interpretation, 300 DPI pipeline overview funnel figure, reader observation points, short [S#]/[F#] captions with Appendix source table, and automated v1 typo/hygiene gate.
- **재생성 검증 버전**: `v2`

### Round 2 / Comment #0 → Skill v1.2.1 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/validate_report.py`
- **반영 요약**: Added personal/academic disease selection motivation (pharmacology course + acquaintance with AD) in Ch 1.1 with multifactorial Alzheimer etiology guardrail (never claim A-beta accumulation alone causes AD).
- **재생성 검증 버전**: `v3_pending`

### Round 2 / Comment #1 → Skill v1.2.1 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/collect_audit_summary.py,scripts/validate_report.py`
- **반영 요약**: Removed any claim of salt-form deduplication in Ch 2.2; restricted description strictly to RDKit canonical isomeric SMILES exact-match deduplication (165 rows).
- **재생성 검증 버전**: `v3_pending`

### Round 2 / Comment #2 → Skill v1.2.1 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/collect_audit_summary.py,scripts/validate_report.py`
- **반영 요약**: Corrected Ro5 exclusion wording in Ch 2.3: kept >=3 of 4 rules (2,501,910), excluded >=2 violations (395,729 = 5,774 + 88,188 + 301,767), not >=1 violation.
- **재생성 검증 버전**: `v3_pending`

### Round 2 / Comment #3 → Skill v1.2.1 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/collect_audit_summary.py,scripts/validate_report.py`
- **반영 요약**: Standardized GNN sigmoid output wording report-wide to uncalibrated model prediction score (확률 보정이 확인되지 않은 모델 예측 점수); blocked 실제 활성 확률 / 활성일 확률.
- **재생성 검증 버전**: `v3_pending`

### Round 2 / Comment #4 → Skill v1.2.1 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/collect_audit_summary.py,scripts/validate_report.py`
- **반영 요약**: Distinguished total Ro5 benchmark duplicates (567) vs benchmark duplicates actually excluded from 2-of-3 consensus active pool (291): 420,156 - 291 = 419,865.
- **재생성 검증 버전**: `v3_pending`

### Round 2 / Comment #5 → Skill v1.2.1 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/collect_audit_summary.py,scripts/validate_report.py`
- **반영 요약**: Fixed inverted ADMET 52-endpoint CNS similarity direction in Ch 4.5: 33 endpoints (Final 185) and 31 endpoints (Core 43) moved CLOSER to CNS 388 vs BACE1 pool 419,865.
- **재생성 검증 버전**: `v3_pending`

### Round 2 / Comment #6 → Skill v1.2.1 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/collect_audit_summary.py,scripts/validate_report.py`
- **반영 요약**: Corrected Gate 2 non-frozen 5HU1_ASP93H_ASP289m Asp contact counts (Any 6/6, Dual 3/6, Asp93 <=3.5A = 5/6, Asp289 <=3.5A = 4/6) distinct from frozen 5HU1_ASP93m_ASP289H (Asp93 4/6, Asp289 5/6).
- **재생성 검증 버전**: `v3_pending`

### Round 2 / Comment #7 → Skill v1.2.1 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/collect_audit_summary.py,scripts/generate_pipeline_figure.py,scripts/validate_report.py`
- **반영 요약**: Replaced 미실험 후보 645종 report-wide (summary, prose, tables, conclusion, pipeline figure) with 조사한 데이터베이스 범위에서 BACE1 실험 활성 기록이 확인되지 않은 후보 645종.
- **재생성 검증 버전**: `v3_pending`

### Round 3 / Comment #0 → Skill v1.2.3 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/validate_report.py`
- **반영 요약**: Banned all remaining AI writing-instruction meta phrases and internal SSOT keys in prose/Table 7; display thresholds to 4-6 decimals in body/Tables 2-3 while preserving exact full-precision values in Appendix & Skill.
- **재생성 검증 버전**: `v5_pending`

### Round 3 / Comment #1 → Skill v1.2.3 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/validate_report.py`
- **반영 요약**: Removed (v2) version tag from subtitle.
- **재생성 검증 버전**: `v5_pending`

### Round 3 / Comment #2 → Skill v1.2.3 (resolved)
- **수정 파일**: `SKILL.md`
- **반영 요약**: Empty draft comment immediately superseded by Comment #3 on the exact same anchor.
- **재생성 검증 버전**: `v5_pending`

### Round 3 / Comment #3 → Skill v1.2.3 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/validate_report.py`
- **반영 요약**: Updated summary BACE1 phrasing to Aβ 생성에 관여하는 주요 효소인 β-세크레타아제 1(BACE1).
- **재생성 검증 버전**: `v5_pending`

### Round 3 / Comment #4 → Skill v1.2.3 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/validate_report.py`
- **반영 요약**: Updated 1.2절 phrasing to 분자량 및 위상학적 극성 표면적(TPSA).
- **재생성 검증 버전**: `v5_pending`

### Round 3 / Comment #5 → Skill v1.2.3 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/collect_audit_summary.py,scripts/validate_report.py`
- **반영 요약**: Removed independent Part 1/Part 2 wording in 1.3절 and 8.5절; accurately described Part 2 expanding from Part 1 seeds before integration.
- **재생성 검증 버전**: `v5_pending`

### Round 3 / Comment #6 → Skill v1.2.3 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/validate_report.py`
- **반영 요약**: Updated 3.2절 phrasing to 외부 데이터에서의 일반화 성능을 평가.
- **재생성 검증 버전**: `v5_pending`

### Round 3 / Comment #7 → Skill v1.2.3 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/validate_report.py`
- **반영 요약**: Updated Table 3 column header to Youden J 최대화 임계값.
- **재생성 검증 버전**: `v5_pending`

### Round 3 / Comment #8 → Skill v1.2.3 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/validate_report.py`
- **반영 요약**: Clarified non-monotonic KS distance across stages in 4.5절 and replaced 이봉성/이분성 with 두 개의 봉우리로 나뉘는 분포(이중 분포).
- **재생성 검증 버전**: `v5_pending`

### Round 3 / Comment #9 → Skill v1.2.3 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/collect_audit_summary.py,scripts/validate_report.py`
- **반영 요약**: Corrected 306 compounds in 5.4절 and Table 4 from 5HU1 ∩ 4DJV intersection to the deduplicated union selected after 5HU1 for 4DJV cross-docking (Option B 117 U Pareto P3 76 U Rescue 125).
- **재생성 검증 버전**: `v5_pending`

### Round 3 / Comment #10 → Skill v1.2.3 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/collect_audit_summary.py,scripts/validate_report.py`
- **반영 요약**: Standardized CNNaffinity wording across 5.4절, 8.2절, Table 7 to 결합 친화도에 대한 계산적 예측 지표.
- **재생성 검증 버전**: `v5_pending`

### Round 3 / Comment #11 → Skill v1.2.3 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/collect_audit_summary.py,scripts/validate_report.py`
- **반영 요약**: Specified exact 2-State Joint Pareto P3 numerator/denominator/cohort (71/84 = 84.5% vs ChEMBL 13/84 = 15.5% from 462 vs 185 = 647) and barred overclaiming Joint Pareto superiority.
- **재생성 검증 버전**: `v5_pending`

### Round 3 / Comment #12 → Skill v1.2.3 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/collect_audit_summary.py,scripts/validate_report.py`
- **반영 요약**: Replaced GNN 평균 확률 with GNN 평균 예측 점수 in 6.3절 and distinguished the 15 In-Loop RL reward components (verified in prod_track*.toml) from post-generation separate evaluations.
- **재생성 검증 버전**: `v5_pending`

### Round 3 / Comment #13 → Skill v1.2.3 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/collect_audit_summary.py,scripts/validate_report.py`
- **반영 요약**: Applied same Joint Pareto P3 71/84 (84.5%) cohort definition and non-overclaim rule to 6.4절 (duplicate of Comment #11).
- **재생성 검증 버전**: `v5_pending`

### Round 3 / Comment #14 → Skill v1.2.3 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/collect_audit_summary.py`
- **반영 요약**: Verified warning_unreliable_reg_extrapolation (ChEMBL 68/185=36.8%, DeNovo 108/462=23.4%, Unified 176/647=27.2%) from 5 underlying ADMET regression columns with 0 NaNs via apply_audit_remediations.py.
- **재생성 검증 버전**: `v5_pending`

### Round 3 / Comment #15 → Skill v1.2.3 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/collect_audit_summary.py`
- **반영 요약**: Distinguished low external discrimination (DILI Lockbox ROC-AUC 0.579, sens 55.4%, spec 55.0%) from high candidate alert rate (93.7%/94.5% at >=0.5) in 8.3절 and Table 7.
- **재생성 검증 버전**: `v5_pending`

### Round 3 / Comment #16 → Skill v1.2.3 (resolved)
- **수정 파일**: `SKILL.md,references/beginner_friendly_writing_guide.md,scripts/validate_report.py`
- **반영 요약**: Standardized chiral phrasing across 8.3절, 8.4절, 8.6절, Table 7 to 입체이성질체의 구조 확인 및 개별 평가.
- **재생성 검증 버전**: `v5_pending`

---

## v1.3.1 (2026-12-17) — 독립 감사·표 7 자동 생성·양방향 인용·20쪽 고정·독립 작업환경 정비

### 배경 (`v8_v130` 독립 감사에서 적발된 5건의 구조적 문제 해결)
1. **23페이지 초과 및 `--max-pages 23` 검증 우회**: `v8_v130` 세션에서 Solar Pro 4가 `--max-pages 23`을 전달하여 자체 JSON을 `PASS`로 통과시킴.
2. **표 7의 5HU1/4DJV 열 뒤바뀜, 촉매 Asp 접촉 오기, `LLE` 오정의 및 14열 과밀**: 8종 모두 `4DJV` 값이 `5HU1` 열에 들어가고 `4DJV`가 `—`로 누락되었으며, 5종의 촉매 Asp 접촉이 원본 TSV와 불일치함.
3. **구버전 `v7` 파일 열람에 따른 64.7 KB 팽창 및 구 캡션 혼입**: 기존 `report/final.md`를 먼저 읽어 `fig_02`에 `8항목 히스토그램·KDE` 구 캡션과 삭제된 `[F0]`/`[S1]`~`[F5]` 고아 코드가 남음.
4. **참고문헌 5/18 미인용**: 본문에 인용되지 않은 5편(`#5, #8, #9, #11, #17`)이 목록에만 잔존.
5. **내부 변수명 및 Skill/데이터 경로 본문 노출**: `minimizedAffinity`, `Isomers_enumerated`, `chiral_resolution_flag`, `skill/bace1-screening-report/...`가 본문에 노출됨.

### 변경 사항
- **신규 `scripts/build_rep8_table.py`**: 원본 `final_unified_647_candidates_audited.tsv.gz`에서 7열 대표 8종 표 7(`table7_rep8_autogenerated.md`)과 셀 단위 진실원천 JSON을 자동 생성.
- **`scripts/collect_audit_summary.py` (`v1.3.1`)**: `metric_definitions_strict`(`LLE` vs `LE`), `representative_8_compounds_ground_truth`, `report_figures_8_exact_catalog`(실제 8종 그림 구성·깨끗한 캡션·폭), `primary_track_counts_462_exclusive`(`132/278/52`), `Tier C1` 스캐폴드 중앙값 `δ=+0.167` 병기 및 구 표현 정리.
- **`scripts/validate_report.py` (`v1.3.1`, 10-Gate)**:
  - `Gate0_TamperAttempt`: `HARD_MAX_PAGES = 20` 영구 고정, `--max-pages > 20` 전달 시 즉시 FAIL.
  - `Gate9_Rep8TableCellIntegrity`: MD 및 DOCX 표 7의 열 개수(6~7열)와 8개 화합물별 `MW/logP/QED`, `5HU1/4DJV CNNaffinity`, `LLE(5HU1)`, `5HU1/4DJV 촉매 Asp 접촉`을 원본 TSV와 셀 단위 대조.
  - `Gate10_CitationConsistency`: 본문 ↔ 참고문헌 양방향 인용 일치 검증(미인용 참고문헌 및 목록 누락 인용 모두 차단).
  - `Gate3`·`Gate7`·`Gate8` 강화: `fig_02` 구 캡션(`8항목/히스토그램/KDE`), 그림 폭 `<11.0 cm`, 고아 코드(`[F0]`/`[S1]` 등), 내부 변수명/경로 노출, `LLE` 오정의, ChEMBL 대표 4종 전원 이중 확인 오기 차단.
- **신규 외부 독립 감사기 `scripts/independent_report_audit.py` + `scripts/skill_scripts_sha256_manifest.json`**: 스크립트 SHA-256 변조 검증, Solar JSONL 로그의 `--max-pages` 우회·스크립트 편집·과거 보고서 열람 적발, 고정 20쪽 독립 재검증 및 MD/DOCX/PDF 일치 검증.
- **`scripts/md_to_docx.py`**: 7열 표 7 전용 열 폭 프리셋(`17.5 cm` A4 본문 폭 맞춤) 추가로 ID·소수 깨짐 방지.
- **`SKILL.md` (`v1.3.1`)**: 장별 쪽수·글자수 배분표(`16~18쪽` 목표, `~14,500~16,500자`, 고정 상한 `20쪽`) 및 3단계 Pre-Flight·외부 독립 감사 절차 명문화.
- **독립 작업 환경 준비**: 과거 보고서·백업·로그가 전혀 없는 깨끗한 작성 디렉터리(`C:\Users\DS\bace1-clean-authoring-v131`) 구성(기존 저장소 파일 삭제·변경 0건).
