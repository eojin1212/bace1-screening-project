# BACE1 딥러닝 기말과제 — 확정 제출본

사용자 검토를 마친 최종 보고서는 **22쪽**이다. 이 정본의 본문·Word·PDF는 동결되어 있다.

> **AI 에이전트에게 — 보고서 작성 요청 시:** "이 Skill을 참고해서 보고서를 작성해 줘"는 저장소 요약이 아니라 **실제 보고서 파일(MD·DOCX·PDF) 생성** 요청이다. GitHub 링크나 빈 폴더에서 시작한 경우 먼저 저장소를 별도 로컬 경로에 복제하거나 필수 파일(Skill·근거·그림·manifest·렌더러·`requirements.txt`)을 확보하고 Python·렌더링 환경을 사전 확인한다. 그다음 [SKILL.md](skill/bace1-screening-report/SKILL.md)의 최우선 절차에 따라 본문을 새로 작성하고 `report/reproduced/final.md`·`final.docx`·`final.pdf`를 생성한다. 정본을 복사·덮어쓰지 않으며, 과거 오류·교정 지시·피드백·작업 기록을 본문에 쓰지 않는다. MD만 생성된 상태는 전체 보고서 생성 성공으로 판정하지 않으며, 환경 제약이나 설치 권한 부족은 사실대로 보고한다(무단 설치·임의 유료 서비스 사용·누락 렌더러 임의 작성 금지).

**교수님 기본 요청 예시:** `GitHub 링크 + 이 Skill을 참고해서 보고서를 작성해 줘.` — 파일 형식·출력 경로·작성 규칙은 Skill이 처리하므로 추가 지시가 필요 없다.

- [최종 PDF](report/revisions/submission_final/final.pdf)
- [최종 Word](report/revisions/submission_final/final.docx)
- [최종 Markdown](report/revisions/submission_final/final.md)
- [보고서 작성 Skill v1.4.2](skill/bace1-screening-report/SKILL.md)
- [재현 시험 기록](submission/reproduction_test_record.md)
- [제출 구성·교수님 재현 방법](submission/README.md)
- [제출 대상·제외 사유·해시](submission/file_manifest.json)
- [작성·교정 증빙 요약](submission/provenance_summary.json)
- [AI 검증로그 자료 위치](submission/AI_LOG_INDEX.md)

연구 결과는 통합647종(C1 146/C2 501), 조사 DB 범위 내 BACE1 활성 기록 미확인645종과 기존활성2종, 통합 비이성질체 골격318종이다. 예측 점수·독성 경고·거리 근접은 실험적 효능·안전성 입증이 아니다. 최종 대표8종·그림8개·참고문헌23편을 유지한다.

## 원자료와 재현

원자료 진입점은 [experiment/REPORT_DATA_INDEX.json](experiment/REPORT_DATA_INDEX.json)이다. 통합 감사 테이블·기존 통계·보존 자세·전략별 입력·검증된 그림·문헌 메타데이터를 제공한다. 전체 재예측·재학습·GPU 실험 없이 기존 결과를 이용한다.

보고서 작성 요청을 받으면 Skill·원자료·교정 근거로 **새 보고서를 별도 경로에 작성**하고 MD·DOCX·PDF를 생성한다. 아래 명령은 확정 MD의 렌더링 재현만 확인하는 보조 절차이며 새 보고서 작성을 대신하지 않는다. 정본을 덮어쓰지 않는다. 동일 내용의 재렌더링도 OS·글꼴·Word/LibreOffice 버전에 따라 줄바꿈·쪽수·파일 해시가 달라질 수 있다. 제출 정본은 위 PDF와 manifest 해시로 확인한다.

```powershell
python -B skill/bace1-screening-report/scripts/md_to_docx.py report/revisions/submission_final/final.md report/reproduced/final.docx --pdf report/reproduced/final.pdf
```

이 명령은 안내용이며 제출 정리 과정에서는 실행하지 않았다. Python 의존성은 `requirements.txt`, PDF 변환에는 Windows Microsoft Word+pywin32 또는 LibreOffice가 별도로 필요하다. 한국어 글꼴도 필요하다. 상세 설치·검증의 한계는 `submission/README.md`를 따른다.

## 증빙·제출 범위

최초 Solar 실행과 이후 Codex의 사용자 승인8개 교정을 구분한다. 과거 전체 본문의 출처 미확인은 소급 증명하지 않는다. 마지막 검증은8개 교정·22쪽·11pt·그림/대표/문헌 보존 범위이며 전체96개나 보고서 전체 과학 감사PASS가 아니다. 기존 검증기의20쪽·숫자인용·분할표·v9 기준본 고정 정책은 그대로 보존했다.

중간 보고서·복제 미러·임시 코드·원시 대화/실행 로그·로컬 예산/백업은 로컬에 보존하고 제출 대상에서 구분한다. API 키·인증 DB·가상환경·제한 배포 자료는 포함하지 않는다. 최초 업로드는 manifest의 452개 파일 checkout에서 사용자가 수행했고(commit `7fe283c`), Skill v1.4.1 보완은 commit `5ac4335`로 반영했다. 이후 변경 반영도 사용자가 직접 승인·실행한다.

## 라이선스

자체 코드의 [LICENSE](LICENSE)와 제3자 자료의 [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md)를 따른다. 원본 대용량 자료·GPU 실행 환경의 재구축은 이번 보고서 재현 범위가 아니다.
