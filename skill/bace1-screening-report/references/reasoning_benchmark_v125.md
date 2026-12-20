# Solar Pro 4 Reasoning 비교 테스트 근거 및 실행 재현 명세 (`v1.2.5`)

본 문서는 `Skill v1.2.5`에서 `upstage/solar-pro4`의 **`reasoning_effort: "max"`**를 보고서 작성 및 재현의 기본 설정으로 채택한 실측 근거, 실행 환경 사양, 벤치마크 설계 정오표(`E-Bench-hERG`) 및 평가 한계를 기록한다.

- **보존 위치 (입력·설정·출력·재평가 스크립트 일체)**: `report/logs/reasoning_benchmark_v125/`
  - 실행 설정: `report/logs/reasoning_benchmark_v125/config/opencode_benchmark.json`
  - 입력·프롬프트·가드레일: `report/logs/reasoning_benchmark_v125/inputs/`
  - 3개 조건 6건 원본 출력: `report/logs/reasoning_benchmark_v125/outputs/{OFF,high,max}/`
  - OpenCode DB 대조 검증 로그 및 재평가 결과: `report/logs/reasoning_benchmark_v125/logs/benchmark_summary_verified.json`, `report/logs/reasoning_benchmark_v125/logs/reevaluation_results.json`
  - 읽기 전용 재평가 스크립트: `report/logs/reasoning_benchmark_v125/evaluate_benchmark_readonly.py`

---

## 1. 보고서 재현 표준 실행 환경

| 항목 | 표준 설정 | 비고 |
|---|---|---|
| 모델 / Variant | `upstage/solar-pro4` (`#max` 권장, 프로젝트 `opencode.json` 기본값 `reasoningEffort: "max"`) | 차선 실용 하한 `#high`; `OFF`/`none` 비권장 |
| Context Window | `524,288` tokens (512K) | `limit.context = 524288` |
| 최대 출력 토큰 | `131,072` tokens (128K) | `limit.output = 131072` (추론 토큰은 Output 단가 과금) |
| `temperature` | 미지정 (Upstage API 서버 기본값) | 임의 override 없음 |
| OpenCode CLI | `v2.0.11+` (`@ai-sdk/openai-compatible`, `https://api.upstage.ai/v1`) | `-m provider/model#variant` 형식 사용 |
| 필수 Upstage 플러그인 | `strip-upstage-store` | Upstage 미지원 `store` 필드 제거 |
| OS / 호출 안전 주의 | Windows에서 `opencode.exe` 직접 호출, 단일 행 프롬프트(개행 0건), `stdin=DEVNULL` | GPU 불필요 |
| 실행 가드레일 | 벽시계 `30분(1,800초)`, 세션 비용 `$3.00`, 동일 도구 오류 `3회` 연속 시 즉시 중단 | 자동 재시도 금지 |

---

## 2. 읽기 전용 재평가 결과 요약 (`OFF` vs `high` vs `max`)

총 테스트 비용: OpenCode DB 기준 **`$0.1357`** (JSONL 스트리밍 합계 `$0.1180`, 상한 `$0.50` 준수, 자동 재시도 0회).

| 조건 | Task A 과학 정확도 | Task A 위생·분량 | Task B 정밀 `edit` | `edit` 오류 | 총 Reasoning 토큰 (DB) | 최대 단일 Context | 총 시간 | 총 비용 (DB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`OFF`** (`default`) | **6/7** (Item 2 논리 오류) | 3/4 (`38줄`, 내부키 노출) | **7/9** (Decoy 훼손 + 내부 변수명 잔존) | 0/5 | **0** (`0/11` 턴) | 17,608 | 26.8 s | $0.0259 |
| **`high`** (`#high`) | **7/7** | 3/4 (`59줄` 초과, 오타 1건) | **8/9** (내부 변수명 괄호 잔존) | 0/6 | **5,349** (`17/17` 턴) | 24,803 | 81.3 s | $0.0504 |
| **`max`** (`#max`) | **7/7** (원본 16자리 정밀도) | 1/4 (`32줄`, **금지 문구 역인용**) | **9/9 완벽** (Decoy 보존·전 항목 해결) | **0/6** | **4,601** (`19/19` 턴) | 28,246 | 88.2 s | $0.0594 |

### 채택 근거 및 `v1.2.5` 보완 규칙
1. `max`는 과학적 정확도(`7/7`)와 정밀 `edit` 편집 안정성(`9/9`, Decoy 무손상, 내부 변수명 완전 제거, `edit` 오류 `0/6`) 모두 최고 성적을 기록했으며, `high` 대비 비용 증가폭도 제한적(`+18%`, Task B에서는 오히려 더 빠르고 저렴)이다.
2. `max` Task A에서 확인된 **과잉 직역(금지 표현·내부 변수명을 준수 확인 절에서 역으로 인용하는 현상)**은 `SKILL.md` 및 `validate_report.py`(`Gate7_Hygiene`)에 **준수 확인·부정 설명 목적이라도 금지 표현·내부 변수명 인용 금지** 규칙을 추가하여 구조적으로 차단한다.

---

## 3. 벤치마크 설계 정오표 (`E-Bench-hERG`) 및 테스트 한계

1. **`hERG` 임계값 구분 (`E-Bench-hERG`)**:
   - **실제 후보 선별 및 최종 보고서(`report/final.md`) 적용 기준**: `admet_external_validation_summary.json`의 **`hERG.safety_focused`** (`< 0.7394779920578003`, 반올림 `0.7395`; Calibration 목표 민감도 `≥ 85%` [실측 `85.03%`] → Lockbox 실측 민감도 **`82.15%` (`82.2%`)**, 특이도 `32.43%`, ROC-AUC `0.6451`). 근거: `experiment/bace_admet_tier_selection_summary.json` 및 `experiment/admet_filtering_sensitivity_analysis.py`.
   - **본 Reasoning 벤치마크 프롬프트 사용값**: 동일 원본 JSON의 보조 민감도 행인 **`hERG.sens_ge_0.90`** (`0.6573692560195923`; Calibration 목표 `≥ 90%` [실측 `90.03%`] → Lockbox 실측 민감도 `86.64%`, 특이도 `24.54%`). 세 조건 모두 동일 프롬프트·동일 원본 JSON을 받아 상대 비교 타당성은 유지되나, 실제 보고서 작성·검증에서는 반드시 **`safety_focused` (`< 0.739478`, `85% → 82.2%`)**만 사용한다.
2. **평가 한계 (명시적 제한사항)**:
   - **단일 실행 비교 (`n=1`)**: 총 `$0.50` 예산 한도 내에서 조건·과제별 1회씩 측정했으므로 반복 실행 간 확률적 분산은 정량화되지 않았다.
   - **짧은 Context 기반 평가 (`14K~28K` tokens)**: 20페이지 전체 보고서 생성(`~150K~250K` tokens) 대비 짧은 컨텍스트에서 측정된 결과이므로, 장문 전체 보고서 재현 시 `max`의 소요 시간·비용 비율은 기존 가드레일(30분/`$3.00`) 하에서 모니터링해야 한다.
