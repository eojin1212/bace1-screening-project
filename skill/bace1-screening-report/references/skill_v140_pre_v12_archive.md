---
name: bace1-screening-report
description: BACE1 기말 보고서의 Solar Pro 4 작성·압축 수정, 원96개 피드백·과학 근거 보존, 표·그림·수치·인용·판면 검증에 사용한다. 핵심 작성 지침과 외부 세부 검증을 분리한다.
version: 1.4.0
---

# BACE1 보고서 Skill v1.4.0 — 현재 진입점

작업 기준은 opencode.json이 있는 저장소 루트다. 최종본문은 **Solar Pro 4(max)**가 작성한다. Codex는 Skill·근거·프롬프트·렌더러·검증도구를 정비한다.

## 현재 승인 범위

사용자는 v10 사후감사에 따른 최종수정 **준비만** 승인했다. 이번 단계에는 Solar 실행·보고서 본문 직접수정·유료 API·신규실험·GitHub 작업을 하지 않는다. 기준본은 report/revisions/v10_v140/final.md다. v9/v10·연구자료·그림·로그를 보존한다. 다음 출력은 report/revisions/v11_v140/로 계획하며 작성은 별도 승인 대기다.

## 작성자가 먼저 읽을 자료

1. 핵심 작성 지침: [v11_authoring_brief.md](references/v11_authoring_brief.md). 독자·압축원칙·주배치·필수내용을 설명한다.
2. 압축 계획: [2026-12-19-v11-compression-plan.md](plans/2026-12-19-v11-compression-plan.md). 장별 예산·반복위치·보존내용을 따른다.
3. 과학적 근거: [v11_scientific_dossier.md](references/v11_scientific_dossier.md). 원행은 report/preimplementation/v11_compression/input/scientific_evidence.json에서 필요한 지표만 대조한다.
4. 자동표2~7·서지23편: report/preimplementation/v11_compression/input/. 그림은 보존된 report/preimplementation/v140/figures/figure_manifest.json의8종을 사용한다.

## 외부 검토자가 읽을 자료

- report/preimplementation/v11_compression/feedback_96_verification.json 및 .md: **R88+M8 원96행**, v10 평가·근거·후속 연결. 작성 후 행별 검증하며 본문으로 전사하지 않는다.
- 원 plans/2026-12-17-v9-final-revision-checklist.md, references/report_wide_writing_rules.md와 장별 과학근거는 보존한다. 최신 사용자 분량 지시가 과거 분량 목표보다 우선한다.
- v10 사후감사: report/revisions/v10_v140/postverification/. 모델·max·원MD 동일성은 확인됐으나28쪽·인용·표4·과학 서술로 최종FAIL이다.

## 현재 형식·과학 계약

- **참고문헌 포함18~20쪽 목표·본문11pt**. 현재A4여백·행간·그림폭을 유지하고 내용 중복을 줄인다. 그림1~8·대표8종·핵심표1~7·문헌23편 보존.
- 기존 검증기의 **20쪽 상한 유지**.21~22쪽은 다른 검증을 모두 통과해도 별도검토·사용자승인 대상이며 자동PASS가 아니다.23쪽 이상 반려. scripts/review_report_page_exception.py는 원FAIL을 보존한 채 분류만 한다.
- 표 원셀·8ID·수용체 대응, 원정밀도에서1회반올림, 첫등장 숫자인용, 과학 정의와 계산예측 한계를 유지한다. Gate0~10·동결9개 도구·독립감사의 과학/수치 기능을 변경하거나 생략하지 않는다.
- 긴 원값·시드·상세 실행정보는 원자료와 근거JSON에 보존한다. 본문에는 필요한 표시정밀도와 해석을 사용하고 표·그림의 모든 수치를 다시 나열하지 않는다.

## 후속 승인 후 실행·검증

준비 프롬프트: report/preimplementation/v11_compression/solar_pro4_v11_prompt.md.

    python -B scripts/run_solar_v140_guarded.py --revision v11 --dry-run

--execute는 별도승인 후에만 사용한다. 단일Solar Pro4 max·30분/$3관측비용/동일오류3회중단·자동재시도없음을 유지한다. 작성 후 외부세션이 원MD를 보존한 채 DOCX/PDF로 변환하고 원검증기·96행대조·가독성·모델로그·독립감사를 수행한다.21~22쪽은 원FAIL과 별도승인 판정을 함께 남긴다.

## 보존 이력

이전 Skill 원문 전체는 [skill_v140_precompression_archive.md](references/skill_v140_precompression_archive.md)에 바이트 그대로 보관했다. 과거 승인·보류·구형분량·v9절차는 당시 이력이다. 원96행·Word26메모·원트래커·통합계획·장별근거를 삭제하거나 약화하지 않는다. 필요할 때만 역사를 찾고 과거 지시를 현재 본문으로 복사하지 않는다. 원자료의 진실원천은 experiment/REPORT_DATA_INDEX.json과 experiment/final_audit_remediation/다.
