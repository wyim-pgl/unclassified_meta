# 새로 찾은 taxa에 대한 calibration된 confidence score

**그림 설명.** 지어낸 자료로 본 recovery-confidence benchmark(정답을 아는 자료로 하는 성능 시험). (a) model에 들어가는
증거 열, 절대 들어가지 않는 열, 그리고 네 개의 data split(자료를 나눈 몫): train은 ridge(계수를 0 쪽으로 줄이는 penalty)
logistic regression을 맞추고, dev는 이를 다시 calibration(확률이 실제 비율과 맞도록 조정하는 일)하고 threshold(기준값)를
고정하며, test와 external은 점수만 매긴다. (b) test 후보 7개의 증거, 기존 규칙의 call, 확률, 정답. 그 아래는 고정된
threshold에서, 그리고 규칙의 false call 수에 맞춘 지점에서 규칙, unique-read 순위, model이 낸 맞는 call과 틀린 call이다.
(c) test 확률을 10분의 1 구간으로 나눈 reliability curve, 그리고 점수를 평가하는 규칙.

## 단계

1. sample과 후보 taxon(분류군)마다 한 행인 표를 만든다(panel a). feature(model 입력 변수, `model.FEATURES`):
   `unique_reads`는 log(1 + n)으로, `unique_fraction`, `bootstrap_cv`, `identity`, `breadth`, `score_margin`,
   `tail_p`. toy에는 이 중 셋이 있다. 빠진 값은 training median으로 채운다. feature는 training 평균과 SD로
   중심을 맞추고 scale을 맞춘다.
2. `python -m benchmarks.recovery_confidence fit --table T --out MODEL`: `train` 행에서, intercept는 자유롭게 두고
   기울기에 단위 ridge penalty를 준 logistic regression(panel a, 첫 box. weight는 panel b).
3. `dev` 행에서, training logit을 sigmoid로 다시 calibration하며 기울기는 1 쪽으로 줄인다. dev에서 기존 규칙이 낸
   false call 수가 허용량이 된다. 그 안에서 가장 낮은 score threshold를 model과 unique-read 순위에 대해 저장한다
   (panel a, 둘째 box. panel b의 "p >= 0.27").
4. `score`는 `scores.tsv`에 `recovery_probability`를 덧붙인다. `evaluate --table TEST --model MODEL --out OUT`
   (`--bootstrap` 1000, `--seed` 104729)은 `test`와 `external` 행에서 규칙, unique-read 순위, model을 비교한다
   (panel b, 아래 표): 고정된 threshold에서의 call(`locked_*`)과, 각 순위를 규칙의 관측된 false call 수에서 잘랐을 때의
   맞는 call(`matched_*`). 독립 unit에 대한 paired bootstrap(자료를 복원 추출해 다시 계산하는 일) 구간이 함께 나온다.
5. `calibration.tsv`: 확률의 10분의 1 구간마다 평균 확률과 실제로 있는 비율, 그리고 Brier score(panel c).
6. 결정(panel c): test set, 그 reference-holdout stratum, `--external-truth-dataset`으로 지정한 모든 cohort에서 두
   baseline(비교 기준이 되는 기존 방법)에 대한 구간이 0보다 위에 있고, 고정된 threshold가 규칙보다 false call을 늘리지
   않으면서 맞는 call을 더할 때만 `eligible_for_figure_review`이다. 이 중 하나라도 실패하면
   `retain_existing_figure`, cohort나 그 증거가 없으면 `pending_independent_evidence`이다.
7. leakage(시험 자료의 정보가 학습에 새는 일) 방지(panel a): sample, unit, source genome은 하나의 split과 하나의
   unit에만 속할 수 있다. test와 external 행은 model과 함께 저장된 식별자를 다시 쓸 수 없다. Zymo 자료는
   `external`에서만 받는다.

## 코드 위치

- `benchmarks/recovery_confidence/model.py`: `FEATURES`, `feature`, `validate`, `ridge_logit`, `fit`,
  `probability`, `select_cutoff`.
- `benchmarks/recovery_confidence/evaluation.py`: `RankedCalls.matched_tp`, `summarize`, `figure_decision`,
  `evaluate`.
- `benchmarks/recovery_confidence/__init__.py`(command와 옵션), `prepare_native.py`(규칙의 call은
  `assignment_confidence`가 `moderate` 또는 `high`인 경우), `src/unclassified_meta/uncertainty.py`: `classify`.
  `benchmarks/_provenance.py`(표 읽기, 입력 snapshot, seal(출력 폴더를 manifest로 봉인하는 일)된 출력).

## 한계

- `input/candidates.tsv`는 지어낸 것이다. 후보 5개씩인 unit 40개를 seed를 준 생성기로 뽑았고(NumPy seed 24,
  시도한 seed 5개 중 가장 읽기 쉬운 것), 실제 규칙 대신 `rule_call = unique_fraction >= 0.5 and unique_reads >= 10`을
  썼다. 숫자는 작동 방식만 보여 주며 성능 추정치가 아니다.
- slide script는 fit, 재calibration, threshold, matched 비교, bootstrap, calibration을 다시 구현한다.
  그 weight, threshold, count, 구간, Brier score는 이 worktree에서 같은 표에 실행한
  `benchmarks.recovery_confidence`(`model.fit`, `evaluation.evaluate`)의 값과 같다.
- 보이지 않는 것: `sequence_only`와 `empty` 행, reference status별 stratum, `prepare_native`, model과 weight hash를
  담아 seal된 `provenance.json`, version 1 model.
- 이 모델은 탐색 분석에 쓴다.
  `locked_*`는 dev에서 고정한 운영점이다. `matched_*`는 평가 뒤에 하는 곡선 비교이며 배포용 threshold가 아니다.
  Zymo run은 dataset 이름과 run accession 두 개로만 알아본다.
- panel b 표의 일곱 행은 일치와 불일치의 각 종류를 보이도록 script가 고른 것이다.
