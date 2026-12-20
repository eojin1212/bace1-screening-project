# Word 메모(Comment) 기반 피드백 반복 개선 표준 운영 절차 (SOP)

## 핵심 원칙 (교수님 지침 준수)
- **보고서 본문 직접 수정 금지**: 검토자(교수님 또는 본인)가 `report/final.docx`에 남긴 메모(Comment)를 반영할 때, `report/final.docx`나 `report/final.md`를 손으로 고치지 않는다.
- **Skill 수정 → 새 세션 재생성**: 모든 수정 사항은 반드시 `skill/bace1-screening-report/SKILL.md` 또는 `references/*.md`·`scripts/*.py`에 일반화 가능한 규칙으로 반영한 뒤, `.opencode/skills/`·`.agents/skills/` 미러를 동기화하고 **새 Solar Pro 4 세션**에서 보고서를 처음부터 재생성한다.
- **버전 보존 및 비교**: 모든 생성 버전(`v1`, `v2`, ...)은 `report/versions/<ver>/`에 보존하고 자동 비교 리포트를 남긴다.

---

## 단계별 실행 절차

### 1단계: 현재 보고서 스냅샷 보존
```bash
python skill/bace1-screening-report/scripts/manage_feedback_loop.py archive \
  --version v1 --md report/final.md --docx report/final.docx --pdf report/final.pdf
```

### 2단계: 검토 완료 DOCX에서 Word 메모 및 해당 본문 위치 추출
```bash
python skill/bace1-screening-report/scripts/extract_docx_comments.py \
  --docx report/versions/v1/reviewed_with_comments.docx \
  --out skill/bace1-screening-report/feedback/comments_round1.json \
  --md-out skill/bace1-screening-report/feedback/comments_round1.md
```
- 추출 정보: `comment_id`, `author`, `date`, `nearest_heading`(해당 절), `anchored_text`(메모가 드래그 지정된 정확한 본문 구절), `paragraph_context`(해당 문단 전문), `comment_text`(교수님/검토자 메모 내용).

### 3단계: 피드백 추적표 등록 및 Skill 지침 수정
```bash
python skill/bace1-screening-report/scripts/manage_feedback_loop.py ingest \
  --comments skill/bace1-screening-report/feedback/comments_round1.json --round 1
```
- `skill/bace1-screening-report/feedback/feedback_tracker.json`의 각 항목에 대해:
  1. `SKILL.md` 또는 `references/*.md`의 해당 규칙을 보완한다.
  2. `manage_feedback_loop.py resolve --round 1 --comment-id <ID> --skill-file SKILL.md --change-summary "..." --skill-version 1.1.0`으로 반영 여부와 Skill 변경 이력을 기록한다.
  3. `feedback/skill_changelog.md`에 버전 변경 요약을 남기고, `skill/bace1-screening-report/`를 `.opencode/skills/bace1-screening-report/` 및 `.agents/skills/bace1-screening-report/`에 미러링한다.

### 4단계: 수정된 Skill로 Solar Pro 4 보고서 재생성 및 자동 검증
- 새 Solar Pro 4 세션에서 `skill/bace1-screening-report/SKILL.md`를 읽어 `report/final.md`를 재생성한다.
- `md_to_docx.py`로 `report/final.docx` · `report/final.pdf`를 생성하고 `validate_report.py`를 통과시킨다.

### 5단계: 신규 버전 보존 및 버전 간 비교 검증
```bash
python skill/bace1-screening-report/scripts/manage_feedback_loop.py archive \
  --version v2 --md report/final.md --docx report/final.docx --pdf report/final.pdf
python skill/bace1-screening-report/scripts/manage_feedback_loop.py compare \
  --old v1 --new v2 --out skill/bace1-screening-report/feedback/diff_v1_vs_v2.md
```
- 비교 항목: 총 글자·문단·표·그림 수, PDF 페이지 수 변화, `validate_report.py` 통과 여부, 해당 라운드 메모 해결률(`resolved / total`), 본문 핵심 차이 요약.
