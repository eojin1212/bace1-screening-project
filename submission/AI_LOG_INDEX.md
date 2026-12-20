# AI 검증로그 원자료 위치

아래 경로는 프로젝트 루트 기준이다. **원시 대화·프롬프트·로그·백업은 로컬 보존 자료**이며 제출 manifest에서 제외한다. 공개 요약과 원기록을 구별한다. 이번 파일 정리에서 새로운 모델 실행이나 보고서 작성은 하지 않았다.

| 기록 | 로컬 위치 / 제출 여부 |
|---|---|
| 최종 작성 준비 사용자 지시 전문·기존 Skill 원문·A/B/C 분류 | `report/preimplementation/final_submission_handoff/preparation_record.json`의 `user_prompt_verbatim`, `original_skill_texts`, `feedback_classification` — 로컬만 |
| 준비된 Solar 프롬프트 | `report/preimplementation/final_submission_handoff/solar_local_revision_prompt.md` — 로컬만 |
| **실제 최종 Solar 실행 프롬프트** | `report/revisions/submission_final/prompt.md` — 로컬만 |
| 실제 Solar 응답·도구 실행 원기록 | `report/revisions/submission_final/solar_execution_log.jsonl`, `solar_stderr.log` — 로컬만 |
| 실제 실행 시간 기록 | `report/revisions/submission_final/execution_timing.json` — 로컬만 |
| Solar 단계 변경 기록 | `report/revisions/submission_final/change_record.md` — 로컬만 |
| Codex 마지막 교정 직전 파일·Solar 로그의 보존본 | `report/revisions/submission_final/codex_correction/before/` — 로컬만 |
| Codex 8개 교정의 전후 문구 | `report/revisions/submission_final/codex_correction/edits.json` — 제출 포함 |
| Codex 교정·렌더링·범위 검증·전체 파일 보존 해시 | `report/revisions/submission_final/codex_correction/correction_record.json`, `README.md` — 로컬만 |
| 이전 실패·사후 감사 | `report/revisions/v10_v140/postverification/`, `report/revisions/v11_v140/verification/`, `report/revisions/v12_chapters/` — 로컬만 |
| 원96행 검토 이력 | `report/preimplementation/v11_compression/feedback_96_verification.json` — 제출 포함, 전체 반영 완료를 뜻하지 않음 |
| 확정 보고서·실제 그림 경로·파일 해시 | `submission/file_manifest.json` — 제출 포함 |
| 공개용 작성·Codex 교정 범위 요약 | `submission/provenance_summary.json` — 제출 포함 |
| 이번 제출 정리의 변경 전 문서·파일 해시·검사 결과 | `submission/local_preparation_record.json` — 로컬만 |

OpenCode 원본 세션 DB는 프로젝트 밖의 사용자 로컬 자료다. DB·인증 저장소를 제출하지 않는다. 이전 Codex 원시 대화 파일의 경로는 준비 기록의 `user_prompt_source` 또는 `agent_response_record`에서 찾을 수 있으며 원본 transcript도 공개 대상에서 제외한다. 요약만으로 실제 모델·reasoning·결제 내역 전체를 확정하지 않는다.

최종 기록에는 **Solar의 원본 작성**, **사용자 승인 Codex의8개 교정**, **사용자의22쪽 확정**, **본문을 바꾸지 않은 제출 정리**를 날짜·담당별로 분리한다. Codex 수정분을 Solar 작성으로 소급하지 않는다. 실행하지 않은 API·검증·GitHub 업로드를 완료로 기록하지 않는다.

교수님 제공 `AI 검증로그 양식_코딩에이전트용.hwpx`의 실제 항목을 확인한 뒤 위 자료를 옮겨 작성한다. 양식이 확인되지 않은 상태에서 임의 제출 양식을 만들지 않았다.
