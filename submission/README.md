# 확정본 제출 구성과 교수님 재현 안내

## 정본과 제출 선택

사용자 확정 보고서는 `report/revisions/submission_final/final.md`, `final.docx`, `final.pdf`이며 PDF22쪽·본문11pt·그림8개·대표8종·문헌23편이다. 이 파일들은 더 수정하거나 재렌더링하지 않았다. 정본과 실제 그림8개의 해시는 `file_manifest.json`에 있다. 이번 준비는 **파일 선택 목록과 제외 규칙**을 만든 것이며 파일을 삭제·이동하거나 별도 복제 트리를 만들지 않았다. 최초 GitHub 업로드는 검증된 452개 checkout에서 사용자가 수행했고(commit `7fe283c`), Skill v1.4.1 보완은 commit `5ac4335`로 반영했다.

제출 대상은 정본3종, canonical `skill/bace1-screening-report/`, 원자료·기존 계산 결과·보존 자세, 실제 그림과 도구의 비교 자산, 모델/참조 CSV, 기존 렌더러·검증기·의존성·라이선스·이 문서들이다. `.opencode/skills`·`.agents/skills`는 같은 Skill의 로컬 미러이므로 제출에서 중복 제외한다. OpenCode는 `opencode.json`의 `skills.paths=["./skill"]`로 canonical Skill을 찾는다.

원자료 진입점은 `experiment/REPORT_DATA_INDEX.json`이다. 연구 테이블과 기존 분석 요약은 근거 자료이며 새 모델 실행은 필요 없다. 포함된 `experiment/`의 원시 실행 코드에는 당시 절대 경로가 남아 있을 수 있다. 그 코드를 그대로 실행하는 전체 GPU 파이프라인 재현을 약속하지 않는다. 보고서 재현은 준비된 자료·그림·Skill로 범위를 한정한다. 상세 범위·파일별 선택과 제외 사유는 manifest에 있다.

## 8개 교정과 그림 선택

`skill/bace1-screening-report/references/final_submission_revision.md`의 **확정된 마지막8개 교정** 절을 우선한다. 과거20쪽 수정 계획·96행 상세 문서는 역사 자료다. 정본을 다시 개선하라는 지시로 사용하지 않는다.

- 비유의와 효과 소멸을 구별하고 그림2는 P10–90/P25–75/중앙값으로 설명한다.
- 트랙 중복 허용132/285/52와 배타132/278/52(A/B공통7개)를 구별한다.
- 4209360 단일/단일, 21341은3.01/3.47Å의 이중 근접, 21483·18642는 두 상태 점수 기준과 Asp 접촉을 구별한다.
- A43/B180/C153·27 및 초기RL 메모리43을 구별한다. Gate1 입력 조건과 AD1513행/고유모체1512종을 구별한다.

**정본 그림1~7은 `report/figures/`, 그림8만 `report/preimplementation/v140/figures/fig_08_denovo_rep4_structures_and_poses.png`다.** 그림7·8의17·18쪽 전용 배치를 유지한다. 과거 `report/figures/fig_08_...png`는 로컬 보존 자료로 제외했다. v140의 다른 그림·geometry·원자료 계약은 기존 검증기의 비교 자산이므로 포함하되 정본 그림 전체를 대체하지 않는다.

## 보고서 작성 요청 처리

교수님 기본 요청은 아래 한 줄이면 충분하다. 파일 형식·출력 경로·작성 규칙은 따로 지정하지 않아도 Skill 내부 지침이 처리한다.

```text
GitHub 링크 + 이 Skill을 참고해서 보고서를 작성해 줘.
```

Skill은 이 요청을 **실제 MD·DOCX·PDF 생성 요청**으로 처리한다. 저장소 요약이나 작성 계획만 제시하고 종료하지 않는다. GitHub 링크나 빈 폴더에서 시작한 경우 먼저 저장소를 별도 로컬 경로에 복제하거나 필수 파일(`SKILL.md`·근거 자료·그림 8개·`file_manifest.json`·`md_to_docx.py`·`requirements.txt`)을 확보하고, Python과 렌더링 환경을 사전 확인한다(무단 설치·임의 유료 서비스 사용·누락 렌더러 임의 작성 금지). 그다음 Skill의 최우선 절차에 따라 근거 자료로 본문을 새로 작성하고 `report/reproduced/final.*`(이미 있으면 `report/reproduced/run_YYYYMMDD_HHMM/`)에 MD·DOCX·PDF를 모두 생성한다. MD만 생성된 상태는 전체 보고서 생성 성공으로 판정하지 않으며 환경 제약과 미검증 항목을 사실대로 보고한다. 정본을 복사·덮어쓰지 않으며, 과거 오류·교정 지시·피드백 번호·AI 지시문·내부 작업 기록을 본문에 쓰지 않는다. 재현 시험 결과와 한계는 [reproduction_test_record.md](reproduction_test_record.md)에 있다.

## 설치와 별도 경로 렌더링

아래는 교수님이 명시적으로 재현할 때 사용할 안내이며 제출 정리 과정에서는 실행하지 않았다. 가상환경에서 `pip install -r requirements.txt`를 수행할 수 있다. PDF 변환에는 **Windows의 Microsoft Word+pywin32 또는 LibreOffice**, 한국어 글꼴이 추가로 필요하다. 해당 프로그램·글꼴은 이 저장소에 배포하지 않는다. 새 PC에서 설치·연결 시험을 수행한 것은 아니다.

```powershell
python -B skill/bace1-screening-report/scripts/md_to_docx.py report/revisions/submission_final/final.md report/reproduced/final.docx --pdf report/reproduced/final.pdf
```

새 보고서는 본문을 작성한 MD를 입력으로 같은 렌더러를 사용한다(예: `report/reproduced/final.md` → `final.docx`·`final.pdf`). 출력 경로는 정본과 다르게 지정한다. 다른 환경의 글꼴·렌더러·패키지 버전으로 쪽수·바이너리 해시가 달라질 수 있다. 정본은 동결PDF와 manifest 해시가 기준이다. 확정MD의 각 그림 참조는 저장소 루트 기준으로 해결된다.

**선택적 상세 예시** — 위 기본 요청만으로 충분하다. 아래는 조건을 직접 지정하고 싶을 때만 사용한다. 실제 모델 호출은 제출 정리에 포함하지 않았다.

```text
skill/bace1-screening-report/SKILL.md와 확정 교정 근거를 읽어라.
report/revisions/submission_final/final.md의 구조·핵심 성과·8개 교정을 기준으로,
저장된 원자료와 실제 그림·문헌만 사용하여 보고서를 재현하라.
원자료에 없는 수치·실험을 만들지 말고 예측과 실측을 구별하라.
대표8종 비교·개별 설명·그림8개·문헌23편을 유지하고 본문11pt·최대22쪽을 지켜라.
기존 정본과 연구자료를 수정·복사하지 말고 report/reproduced/에 final.md·final.docx·final.pdf를 생성하라.
과거 오류·교정 지시·피드백·작업 기록은 본문에 쓰지 말고, 요약이나 계획만 제시하고 종료하지 마라.
96개 전항목 PASS나 반복 개선을 목표로 삼지 말고 새 실행의 모델·로그를 별도로 기록하라.
```

기존 설정과 실행 기록에서 확인한 지정은 `upstage/solar-pro4#max`다. 사용자의 본인 인증과 별도 실행 요청이 필요하며 API 키를 저장소에 쓰지 않는다. `opencode.json`은 baseURL·모델·Skill 경로만 포함하고 키는 포함하지 않는다.

## 기존 검사기의 적용 범위

`scripts/verify_submission_integrity.py`는 원자료·경로·라이선스·기본 보안을 검사하는 기존 도구다. 전체 로컬 폴더에는 제출 제외 자료가 있으므로 이 검사 결과를 제출 manifest와 동일시하지 않는다. 실제 게시 후 정리된 checkout에서 실행할 수 있다. 이번에는 모델·과학 분석이나 전체96개 검사를 재실행하지 않았다.

`skill/bace1-screening-report/scripts/validate_report.py`와 `scripts/independent_report_audit.py`는 그대로 보존했다. 과거20쪽 하드 제한·숫자인용·분할표·v9 기준본 정책 때문에 확정22쪽에도 FAIL이 날 수 있다. 원결과를 수정하거나 검사기를 약화하지 않는다. 사용자 승인과 마지막8개 교정의 범위 검증은 `provenance_summary.json`으로 구분한다. 이를 전체 과학 감사PASS로 확대하지 않는다.

## 공개 제외와 AI 검증로그

중간/검토 보고서, v9~v12, 복제 Skill 미러, 캐시·임시 코드, 원시 프롬프트·대화/실행 로그·로컬 DB·백업·장부는 로컬 보존하고 제출 대상에서 제외한다. 파일 삭제는 하지 않았다. API 키·인증 정보·제한 배포 데이터·가상환경은 공개 대상이 아니다. 원시 로그는 민감정보 패턴 검사가 깨끗해도 자동 공개하지 않는다.

실제 자료 위치는 `AI_LOG_INDEX.md`에 정리했다. 마지막8개 수정의 `edits.json`과 작성/교정/승인 해시 요약은 제출에 포함한다. 기존 전체 본문의 미확인 작성 출처는 소급 증명하지 않는다. 교수님 HWPX 양식은 프로젝트에서 확인되지 않아 최종 양식을 만들지 않았으며, 최종 로그 작성 때 실제 항목에 맞춰 원기록을 사용한다.
