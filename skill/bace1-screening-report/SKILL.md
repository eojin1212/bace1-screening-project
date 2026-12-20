---
name: bace1-screening-report
description: BACE1 딥러닝 후보물질 탐색 보고서를 작성한다. "GitHub 링크/이 Skill을 참고해서 보고서를 작성해 줘" 같은 요청은 저장소 요약이 아니라 저장소 파일을 확보한 뒤 별도 경로에 실제 MD·DOCX·PDF를 새로 생성하라는 뜻이다. 사용자 확정 22쪽 정본과 원자료·그림은 수정하지 않는다.
version: 1.4.2
---

# BACE1 보고서 Skill v1.4.2 — 보고서 작성 요청 처리와 확정본 보존

## 보고서 작성 요청을 받으면 (최우선 절차)

"GitHub 링크 + 이 Skill을 참고해서 보고서를 작성해 줘", "이 Skill을 참고해서 보고서를 작성해 줘", "보고서를 재현해 줘"처럼 보고서 작성·재현을 요청받으면 **실제 보고서 파일(MD·DOCX·PDF)을 생성하는 요청**으로 처리한다. 저장소 요약·구조 설명·작성 계획만 제시하고 종료하지 않으며, 추가 확인을 기다리지 않고 아래 절차를 순서대로 끝까지 수행한다.

1. **저장소 확보:** GitHub 링크로 요청받았거나 현재 작업 폴더가 저장소 루트가 아니면(예: 빈 작업 폴더), **먼저 저장소를 별도 로컬 경로에 복제(`git clone`)하거나 보고서 작성·렌더링에 필요한 전체 파일을 저장소에서 로컬로 확보**한 뒤 그 저장소 루트에서 작업한다. 웹 요약이나 일부 파일만 읽고 MD만 작성하지 않는다.
2. **필수 파일 사전 확인:** 보고서를 작성하기 전에 실제 저장소 루트 기준으로 아래 파일이 로컬에 존재하는지 확인한다.
   - `skill/bace1-screening-report/SKILL.md` 및 근거 문서(`references/final_submission_revision.md`, `references/report_wide_writing_rules.md`, `references/bibliography_provenance_v132.json`)
   - 원자료 색인 `experiment/REPORT_DATA_INDEX.json` 및 참조 표
   - 실제 그림 8개(`report/figures/fig_01~07*.png` 7개 + `report/preimplementation/v140/figures/fig_08_denovo_rep4_structures_and_poses.png` 1개)
   - 제출 목록 `submission/file_manifest.json`
   - 렌더링 스크립트 `skill/bace1-screening-report/scripts/md_to_docx.py`(및 같은 폴더의 `report_support.py`)와 의존성 파일 `requirements.txt`
   - 누락된 저장소 파일이 있으면 먼저 저장소에서 확보한 뒤 진행한다. 기존 렌더러(`md_to_docx.py`)가 저장소에 실제로 누락된 경우 임의로 새 렌더러를 작성하지 말고 그 사실을 보고한다.
3. **Python·렌더링 환경 사전 확인:** Python 실행 가능 여부, `python-docx` 등 필수 패키지, PDF 변환 도구(Windows Microsoft Word+pywin32 또는 LibreOffice)와 한국어 글꼴을 확인한다. 환경 제약·패키지 부재·설치 권한 부족이 있으면 사실대로 보고한다. 임의의 유료 서비스 사용이나 사용자 승인 없는 무단 설치는 금지한다.
4. **출력 경로 및 새로 작성:** 출력 경로는 저장소 루트 기준 `report/reproduced/final.md`, `final.docx`, `final.pdf`다. 해당 파일이 이미 있으면 덮어쓰지 말고 `report/reproduced/run_YYYYMMDD_HHMM/`에 쓴다. 정본 `report/revisions/submission_final/`, 과거 `report/final.*`, `report/figures/`, `experiment/`, `models/`에는 쓰지 않는다. 확정본을 통째로 복사하거나 파일명만 바꾸지 않고, 아래 근거 문서·원자료·실제 그림·문헌으로 본문을 직접 작성한다(확정본은 장 구성과 핵심 수치를 대조하는 참고 자료로만 읽는다). 연구 모델의 재학습·재추론·도킹·신규 실험은 하지 않고 저장된 결과만 사용한다.
5. **DOCX·PDF 렌더링:** MD 작성 후 반드시 저장소 루트에서 `python -B skill/bace1-screening-report/scripts/md_to_docx.py report/reproduced/final.md report/reproduced/final.docx --pdf report/reproduced/final.pdf`를 실행하여 DOCX·PDF까지 변환한다. MD의 그림 경로는 저장소 루트 기준으로 쓴다.
6. **완료 판정 및 보고:** **MD·DOCX·PDF 세 파일이 모두 생성되고, PDF 쪽수(최대 22쪽)·그림 8개 실제 삽입·대표 8종·문헌 23편을 확인했을 때만 전체 보고서 생성 성공으로 판정한다.** MD만 생성된 상태는 전체 보고서 생성 성공으로 판정하지 않으며 **부분 완료(MD만 생성)**로 보고한다. 미생성 파일, 실제 원인(저장소 파일 누락, 패키지·Word/LibreOffice·글꼴 부재, 설치 권한 부족 등), 미검증 항목(쪽수·그림 삽입 여부 등)을 사실대로 보고하고 생성하지 않은 파일을 생성했다고 쓰지 않는다.

## 새 보고서 본문에 쓰지 않는 것

새 보고서는 연구 결과 보고서다. 과거 판본의 오류, 교정·수정 지시와 경위, 피드백 번호·96행 검토, 마지막 8개 교정 목록, 검증기 결과, AI 지시문·실행 로그, 내부 변수명·JSON 키·파일 경로·해시를 본문에 쓰지 않는다. 정정된 사실은 "정정했다"는 설명 없이 올바른 값으로만 서술한다. 근거 문서의 교정 절은 올바른 사실을 알려 주는 자료이며 본문에 옮길 내용이 아니다.

## 근거 자료

1. [최종 교정 근거](references/final_submission_revision.md), [공통 작성 규칙](references/report_wide_writing_rules.md), 저장소의 `submission/README.md`를 읽는다. `submission/file_manifest.json`이 제출 대상·확정본 해시·실제 그림 경로를 명시한다.
2. `experiment/REPORT_DATA_INDEX.json`으로 원자료를 찾고, 기존 검증된 표·그림·서지 자료를 재사용한다. 과거 보고서·정오표·TSV의 해석 라벨보다 실제 계산 조건·원행·최신 정정 근거가 우선한다.
3. 원96행의 번호·의미·이력은 보존한다. 전항목 PASS·재검토는 목표가 아니다. 공개 저장소의 원96행 자료는 재작성 지시가 아닌 검토 이력이다.
4. 최종 8개 교정은 효과 소멸 해석 제거, 그림2 범위·중앙값, 중복/배타 트랙 집계, 4209360 단일/단일, 21341 실제수용체 거리3.01/3.47Å에 따른 이중 근접과 그림8 교체, 21483·18642 점수/접촉 구분, 전략별 입력, Gate1·AD 정의 구분이다. 새 보고서는 이 정정된 사실을 따른다. 반복 수정·장별 신규 작성 절차를 재개하지 않는다.

## 형식과 내용 기준

목표는 **표지·참고문헌 포함 20쪽 내외, 최대 22쪽, 본문 11pt**다. 기존 여백·행간을 과도하게 줄이지 않는다. 그림 8개·대표 8종·문헌 23편과 핵심 표, 구조·대표8종 비교와 개별 설명을 유지한다. 표7의 기존 비교표를 불필요하게 3패널로 늘리지 않는다. 숫자 인용으로의 전면 전환은 필수가 아니며, 실제 출처 연결·서지 오류는 정정한다.

원자료에 없는 수치·선정 이유·실험을 만들지 않는다. 예측 점수·도킹 거리·독성 경고를 실험 활성·수소결합·실측 독성으로 해석하지 않는다. 원정밀도는 자료에 보존하고 본문에는 필요한 정밀도만 쓴다.

최종 그림1~7은 `report/figures/`, 그림8은 `report/preimplementation/v140/figures/fig_08_denovo_rep4_structures_and_poses.png`의 실제 자산이다. 과거 `report/figures/fig_08_...png`를 사용하지 않는다. 그림을 새로 생성하지 않는다.

## 확정본 보존과 유지보수 규칙

사용자는 2026-12-20 **`report/revisions/submission_final/final.{md,docx,pdf}`의 22쪽 보고서를 최종 제출본으로 확정**했다. 정본은 이 한 세트이며 manifest 해시로 확인한다. 정본의 본문·Word·PDF·그림을 수정하거나 같은 경로에 재렌더링하지 않는다. 과거20쪽 `report/final.*`와 v12 계획은 역사 자료다.

검증은 기존 도구의 원결과를 보존하고 실제 과학 오류와 형식·정책 불일치를 구분한다. 기존 검증기의20쪽 하드 기준과 v9/숫자인용/분할표 계약은 그대로이므로 22쪽 보고서에도 FAIL이 날 수 있다. 원결과를 그대로 기록하며 전체96개 반영·보고서 전체 과학 감사 PASS로 확대하지 않는다.

작성 이력은 Solar 원본 실행과 사용자 승인 Codex의 최종8개 교정을 구분한다. Codex 수정분을 Solar 작성으로 소급하지 않으며 기존 전체 본문의 미확인 작성 출처도 보존한다. 재현 시험 기록은 `submission/reproduction_test_record.md`, 상세 로그 위치는 `submission/AI_LOG_INDEX.md`를 따른다. 이 프로젝트의 유지보수 작업에서는 Solar 등 유료 API를 사용자 승인 없이 호출하지 않는다. 보고서 작성을 요청받은 에이전트는 자신의 세션에서 위 절차대로 바로 작성한다.

로컬의 중간본·로그·예산 장부·Skill 변경 전 원문은 삭제하지 않는다. 공개 제출에서 제외하는 자료와 사유는 `submission/file_manifest.json`에 기록한다. API 키·인증 DB·원시 대화 로그를 공개 제출에 넣지 않는다. GitHub 반영은 사용자가 직접 승인·실행한다.
