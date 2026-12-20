---
name: bace1-screening-report
description: BACE1 보고서를 Solar Pro 4(max)로 장별 작성하고 96개 피드백·과학 근거·분량·작성 이력을 검증한다. 작성 지침과 외부 검토를 분리하며 검증된 장을 재사용한다.
version: 1.4.0
---

# BACE1 보고서 Skill v1.4.0 — v12 장별 절차

저장소 루트는 `opencode.json`이 있는 폴더다. **실제 보고서 본문과 요약은 Solar Pro 4(max)만 작성한다.** Codex는 작성 패키지·도구를 준비하고 근거·분량·과학적 정확성·피드백을 검토한다.

## 현재 승인 범위

현재는 v12 **준비와 오프라인 검증만** 승인됐다. Solar 실행·유료 API·본문 직접 작성/수정·신규 실험·GitHub 업로드는 금지한다. 기존 v9/v10/v11, 연구 데이터·그림·로그·원96개 피드백을 보존한다. 별도 작성 승인 뒤에만 `run --execute`를 사용한다.

## 현재 작성·재현 절차

1. [공통 문체·과학적 구분·단계별 검토](references/v12_chapter_workflow.md)를 읽는다.
2. `report/preimplementation/v12_chapters/README.md`에서 공간 실측, 장별 글자 예산, 프롬프트, 재현 명령을 확인한다.
3. `packages/ch01`부터 `ch08`까지 각 장의 `prompt.md`, `package.json`, `evidence.json`을 사용한다. 각 장은 원자료에서 새로 구성하고 이전 보고서 문장을 읽어 부분 수정하지 않는다.
4. 장별 자동 검사·전체 예상 판면·Codex 근거 검토를 통과한 장을 해시로 고정한다. 검증된 장을 다시 쓰지 않는다. 요약은 8장 승인 후 마지막에 작성한다.
5. 코드는 제목·고정 표/그림·첫 등장 인용번호만 통합한다. 본문을 편집하지 않는다. 기존 검증기와 독립 감사를 그대로 실행하고 원96행의 최종 검토를 완료한다.

## 근거와 검증 계약

- `experiment/REPORT_DATA_INDEX.json`의 priority_1 정정 원자료가 우선이다. 역사적 단계 자료는 이를 덮어쓰지 않는다.
- 원96행은 `report/preimplementation/v11_compression/feedback_96_verification.json`에 보존되어 있다. v12의 `feedback_routing.json`은 96행을 빠짐없이 장별/통합 검토로 배정한다. v11의 31 확인·56 부분반영·8 미반영·1 절차보존은 이전 결과이며 v12 통과로 승계하지 않는다.
- 과학 근거는 [v11_scientific_dossier.md](references/v11_scientific_dossier.md), 장별 근거 문서, v12 패키지의 원자료 연결을 따른다. 원값·시드·환경·상세 시간은 재현성 자료에 보존하고 본문에는 필요한 정밀도와 해석만 쓴다.
- 그림1~8, 대표8종, 표1~7의 10개 패널, 참고문헌23편을 유지한다. 표2~7 원셀 계약과 수용체별 화합물 대응을 변경하지 않는다.
- 목표 **참고문헌 포함18~20쪽·본문11pt**. 글꼴 축소나 과도한 여백 조정은 금지한다. 기존 검증기의20쪽 상한을 유지한다. 21~22쪽은 다른 오류가 없어도 사용자 별도 승인 대상이며 원FAIL을 보존한다. 23쪽 이상은 실패다.
- Gate0~10, 동결9개 핵심 스크립트, 독립 감사의 과학·수치·인용 검증을 변경하거나 생략하지 않는다. 단어 존재 검사는 과학적 정확성의 증거가 아니다.

## 실행 제한과 보존

기본 명령은 읽기 전용 계획이다.

```powershell
python -B scripts/v12_chapter_workflow.py plan
python -B scripts/v12_chapter_workflow.py run --chapter ch01
```

별도 승인 후 각 장을 한 번씩 실행한다. 기본9회(8장+요약), 전체 최대11회, 한 장 최대2회이며 수정 실행에는 별도 승인과 `--retry`가 필요하다. 자동 반복·재시도는 없다. 전체 활성 실행시간30분·관측비용$3, 장별 최대8분·$0.50, 동일 도구 오류3회 중단을 적용한다. 사람 검토 대기시간은 활성 실행시간에서 제외한다. 누락된 비용/작성 이력은 실패로 처리한다. 미완료 시도와 잠금은 로그 대조 전 자동 해제하지 않는다.

산출물은 승인 후 `report/revisions/v12_chapters/`에만 만든다. 준비 단계에서는 이 폴더를 만들지 않는다. 각 시도의 프롬프트·본문·JSONL·DB 스냅숏·모델 설정·검토 기록·SHA-256을 보존한다.

## 보존 이력

원96행, Word 메모, 기존 트래커·통합계획·장별 근거를 유지한다. 이전 진입점은 [skill_v140_pre_v12_archive.md](references/skill_v140_pre_v12_archive.md), 그 이전 전체 Skill은 [skill_v140_precompression_archive.md](references/skill_v140_precompression_archive.md)에 바이트 그대로 보존했다. 과거 승인·단일 작성 명령·분량 목표는 당시 이력이며 현재 v12 절차로 대체한다.
