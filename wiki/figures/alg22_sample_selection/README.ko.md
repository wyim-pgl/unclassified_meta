# CPU 예산 안에서 더 깊이 분석할 sample 고르기

**그림 설명.** 지어낸 자료로 본 sample-selection benchmark(정답을 아는 자료로 하는 성능 시험). (a) shallow pass(얕게 돌린
첫 분석)에서 얻는 model 입력, deep pass(깊게 돌린 분석)에서 얻는 target log(1 + new taxa / CPU hours), 그리고 split(자료를
나눈 몫): train은 ridge(계수를 0 쪽으로 줄이는 penalty) regression을 맞추고, dev는 penalty를 고르며, test는 한 번만 순위를
매긴다. (b) held-out(학습에 쓰지 않고 남겨 둔) sample 8개의 shallow feature(model 입력 변수), 예측 rate, 두 가지 순서, deep-pass 비용과
수확. 그 아래는 CPU hours의 40%로 각 순서가 실행하는 sample이다. (c) CPU-hour 예산에 따라 찾은 새 taxa(분류군):
predicted-rate 순서, unclassified-read(classifier가 배정하지 못한 read) 순서, random 순서 100개의 평균, 사후에 본 최선의
부분집합, 그리고 채택 규칙.

## 단계

1. 각 sample의 shallow run과 deep run을 짝짓는다. feature(`model.FEATURES`): `shallow_read_depth`는
   log(1 + n)으로, `unclassified_fraction`, `duplication_rate`, `unique_support_fraction`, 선택 사항으로
   `shallow_assembled_fraction`, `kmer_diversity`(panel a).
2. `python -m benchmarks.sample_selection fit --table T --out MODEL`: `train` 행의
   z = log1p(`true_additional_taxa` / `additional_cpu_hours`)에 대한 closed-form ridge regression이며 intercept에는
   penalty를 주지 않는다. penalty는 0.01, 0.1, 1, 10, 100 중 `dev`에서 제곱 오차가 가장 작은 값이고, 같으면 더 강한
   penalty를 고른다(panel a, box).
3. `score`는 `predicted_recovery_per_cpu_hour` = max(0, expm1(z))를 덧붙인다(panel b, "predicted taxa per h").
4. `evaluate --table HELDOUT --model MODEL`(`--budget-fractions` 0.2,0.4,0.6,0.8,1.0 또는 `--budgets`,
   `--seeds` 100, `--seed` 104729). split과 domain별로, label이 있는 cohort와 없는 cohort를 따로 본다. 각 예산에서 sample은
   queue(실행 대기 순서) 순서대로 실행된다. `additional_cpu_hours`가 예산에 들어가지 않는 첫 sample이 남은 예산을 다 쓰고
   queue를 끝낸다. 실행 전에는 비용을 모르므로, 뒤에 있는 더 싼 sample을 대신 고르지 않는다
   (`cost_knowledge=prospective`. panel b, 아래 부분). queue: `random`, `unclassified_reads_desc`
   (`shallow_read_depth` x `unclassified_fraction`), `predicted_rate_desc`. `oracle_upper_bound`는 queue가 아니다.
   관측된 비용이 예산에 들어가는 부분집합 중 관측된 outcome이 가장 큰 것이며, exact 0/1 knapsack(정해진 예산 안에서 가치가
   최대인 조합을 고르는 문제)이다(`cost_knowledge=ex_post_oracle`, `policy_role=oracle_reference_only`. panel c, 점선).
5. 출력은 `budget_comparison.tsv`, `domain_summary.tsv`, `decision_summary.tsv`이다. `adopt_for_prioritization`이 되려면
   true label이 있는 held-out domain이 하나 이상 있어야 하고, 평가한 모든 domain에서 100% 미만 예산들의 평균 recovery가
   predicted 순서 쪽이 unclassified-read 순서와 random 둘 다보다 높아야 하며, label이 있는 모든 domain에 독립 unit
   (`unit_id`, `MIN_UNITS_FOR_ADOPTION`)이 5개 이상 있어야 한다. 아니면
   `insufficient_gain_keep_heuristic`이다(panel c). toy test set에는 unit이 8개 있다.
6. leakage(시험 자료의 정보가 학습에 새는 일) 방지(panel a): deep-pass 열은 절대 feature가 아니다. `unit_id`가 두 split에
   있거나, test 또는 external의 `unit_id`나 `sample_id`가 model과 함께 저장되어 있으면 run이 멈춘다.

## 코드 위치

- `benchmarks/sample_selection/model.py`: `FEATURES`, `DEEP_COLUMNS`, `ALPHAS`, `shallow_feature`, `validate`,
  `fit_ridge`, `fit`, `predict_rate`.
- `benchmarks/sample_selection/evaluation.py`: `_select_prospective_prefix`, `_solve_exact_knapsack`, `_evaluate_cohort`, `MIN_UNITS_FOR_ADOPTION`, `ADOPTION_RULE`,
  `evaluate`.
- `benchmarks/sample_selection/__init__.py`(command와 옵션). `benchmarks/_provenance.py`(표 읽기, 입력 snapshot, seal(출력 폴더를 manifest로 봉인하는 일)된 출력. 세 benchmark가 같이 쓴다).

## 한계

- `input/samples.tsv`는 seed를 준 생성기(NumPy seed 1)로 지어낸 것이다. 수확은 duplication이 클수록 줄고 CPU hours는
  unclassified read가 많을수록 늘도록 만들었으므로, unclassified-read 순서는 처음부터 불리하다. 같은 생성기의 다른
  seed(시도한 4개 중 3과 4)에서는 sample 12개로 맞춘 model이 read 순서에 졌다. slide는 작동 방식을 보여 줄 뿐
  결과가 아니다.
- slide script는 fit, 예측, 예산 안에서의 실행을 다시 구현한다. 그 penalty, 예측 rate, 예산별로 찾은 taxa 수, 결정은
  이 worktree에서 같은 표에 실행한 `benchmarks.sample_selection`(`model.fit`, `evaluation.evaluate`)의 값과 같다.
- `oracle_upper_bound`는 관측된 비용과 outcome에 대한 정확한 최적값이므로 어떤 queue도 이보다 높을 수 없다. slide는
  이를 "best subset in hindsight"라고 부르고, sample 8개의 부분집합 256개를 모두 시도해 찾는다. code는
  Pareto-frontier dynamic program을 쓴다(outcome 합이 크면 branch and bound). 참고용일 뿐이며 채택 규칙에는
  들어가지 않는다.
- queue는 예산을 남길 수 있다. 40%에서 predicted-rate queue는 13.2 CPU hours 중 10.5에 sample 3개를 끝내는데,
  넷째가 들어가지 않기 때문이다. code는 그래도 예산 전체를 쓴 것으로 보고한다.
- 보이지 않는 것: label이 없는 field cohort의 `supported_novel_candidates`, `candidate_ids`와
  `missed_candidates_vs_full`, 여러 domain, random 순서의 SD.
