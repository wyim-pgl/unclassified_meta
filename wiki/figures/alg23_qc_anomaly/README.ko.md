# multivariate anomaly score로 QC 검토할 sample 순위 매기기

**그림 설명.** 지어낸 자료로 본 QC-anomaly benchmark(정답을 아는 자료로 하는 성능 시험). (a) model에 들어가는 QC metric과,
한 domain과 assay의 reference(정상 sample의 기준 분포)를 두 batch(같이 처리된 sample 묶음)의 깨끗한 training sample에서
추정하는 방법. (b) 새 batch의 held-out(학습에 쓰지 않고 남겨 둔) sample 8개를 anomaly score(reference에서 떨어진 거리)가
높은 순으로 놓고, 기존 규칙의 alert, 가장 큰 metric 편차, 실험실의 QC 기록을 함께 보여 준다. 그 아래는 규칙과 score 상위
2개가 각각 찾은 anomaly, false alarm, 놓친 것이다. (c) host(숙주) fraction 대 unique support fraction: S4는 각 단일
기준은 통과하지만 reference의 경향에서 벗어나 있다. recommendation은 자동 제외를 절대 허용하지 않는다.

## 단계

1. sample마다 한 행이며 `sample_id`, `unit_id`, `batch_id`, `domain`, `assay`, `split`과 QC metric
   (`model.METRIC_SPECS`)을 가진다: `total_reads`는 log(1 + n)으로, `host_fraction`, `rrna_fraction`,
   `unclassified_fraction`, `unique_support_fraction`은 logit으로, `duplication_rate`(panel a). toy는 셋을 쓴다.
2. `python -m benchmarks.qc_anomaly fit --table T --out MODEL`은 `train`과 `reference` 행을 쓰며,
   `confirmed_anomaly` 행은 빼고 `rule_flag`는 읽지 않는다. (domain, assay)마다 깨끗한 sample이 4개 이상 있어야 한다:
   center = batch median들의 median, 0 쪽으로 줄인 batch offset, MAD scale, 3.5 scale에서 자른 residual,
   Ledoit-Wolf shrinkage covariance, 대각 between-batch variance(`--no-batch-adjustment`는 batch 부분을 끈다)
   (panel a, 목록).
3. `score`는 `anomaly_score`(Mahalanobis distance. training에서 보지 못한 batch에는 within-batch에 between-batch를
   더한 covariance를 쓴다), `anomaly_rank_in_stratum`, `top_contributing_metrics`를 쓴다(panel b,
   "anomaly score"와 "largest deviations" 열). 순위는 관측된 metric 수에 맞는 chi-square 분포에서 제곱 거리의
   upper tail(`chi2_tail_z`)로 행을 정렬하므로, metric 수가 다른 행도 한 scale에 놓인다. toy처럼 metric이 모두
   있으면 score의 순서와 같다.
4. `evaluate --table T --model MODEL --review-budgets 5,10,20`을 `test`와 `external` 행에 실행한다: 규칙의
   alert 수와 각 budget에서, `existing_rule`과 `multivariate_anomaly_rank`가 찾은 confirmed anomaly, 정상 sample에 대한
   false alarm, 놓친 것(panel b, 아래 표). 둘은 규칙 자신의 alert 수에서만 비교한다
   (`matched_rule_budget=true`). 다른 budget에서 `additional_found_vs_rule`은 `NA`이다.
   `pending_review`와 빈 행은 순위에는 들어가지만 따로 센다. QC metric이 하나도 없는 행은
   score가 `NA`이고 순위에 들어가지 않으며 `n_unscorable_samples`로 센다. 규칙의 alert와 confirmed 합계는
   score를 매길 수 있든 없든 모든 held-out 행을 센다.
5. split, domain, assay, batch별로: ROC AUC, average precision, 그리고 규칙의 false alarm 수에서 순위가 찾는
   anomaly. `ranking_for_human_review_only`가 되려면 confirmed anomaly가 있는 독립 unit(`unit_id`)이 5개 이상,
   confirmed normal unit이 하나 이상 있어야 하고, 맞춘 false alarm 수에서 anomaly를 더 찾아야 한다. 아니면 `do_not_adopt_auto_exclusion`이다(panel c).
6. leakage(시험 자료의 정보가 학습에 새는 일) 방지(panel a): training 행과 held-out 행이 `sample_id`, `unit_id`,
   `batch_id` 중 하나를 같이 가지면 run이 멈춘다. 정답은 `independent_qc_status`이며 `rule_flag`가 아니다.

## 코드 위치

- `benchmarks/qc_anomaly/model.py`: `METRIC_SPECS`, `HUBER_CLIP`, `MIN_TRAIN_SAMPLES`, `validate`,
  `ledoit_wolf_covariance`, `_robust_scale`, `fit`, `chi2_tail_z`, `score_rows`, `_format_attributions`.
- `benchmarks/qc_anomaly/evaluation.py`: `RankedCalls.matched_tp`, `evaluate`,
  `MIN_CONFIRMED_FOR_REVIEW_ADOPTION`.
- `benchmarks/qc_anomaly/__init__.py`(command와 옵션). `benchmarks/_provenance.py`(표 읽기, 입력 snapshot, seal(출력 폴더를 manifest로 봉인하는 일)된 출력).

## 한계

- `input/qc_samples.tsv`는 지어낸 것이다. reference sample 12개는 seed를 준 생성기(NumPy seed 3, 시도한 3개 중
  하나)에서 나왔고 test sample 8개는 손으로 적었다. `rule_flag`는 기존 규칙을 대신하며, read가 5 million 미만,
  host fraction이 0.90 초과, 또는 unique support가 0.30 미만일 때로 정했다. benchmark 자체는 `rule_flag`를 주어진
  값으로 받으며 기준을 정의하지 않는다.
- slide script는 한 stratum(domain과 assay로 나눈 층)에 대해 fit과 scoring을 다시 구현한다. 그 score, shrinkage,
  count는 이 worktree에서 같은 표에 실행한 `benchmarks.qc_anomaly`(`model.fit`, `model.score_rows`,
  `evaluation.evaluate`)의 값과 같다.
- slide의 식은 code가 계산하는 형태이다(z는 marginal SD로 나눈 값, R은 correlation matrix). 이는
  (x - center)' covariance^-1 (x - center)와 같은 거리이다.
- 보이지 않는 것: 여러 stratum, batch offset의 `kappa` shrinkage, 동점, ROC AUC와 average precision.
- 보이지 않는 것: QC metric 일부 또는 전부가 빠진 행(일부만 빠진 행은 관측된 metric으로 score를 매긴다).
- confirmed anomaly가 2개(unit 2개)뿐이라 toy는 `ranking_for_human_review_only`에 닿을 수 없다.
