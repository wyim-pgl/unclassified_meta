[알고리즘](Algorithms.md) / 학습 모델: 증거 층과 benchmark

학습 모델은 모두 덧붙이는 층이고, held-out 자료에서 기존 규칙과 비교한다.

* [database hit이 없는 contig를 위한 학습 기반 evidence layer](#database-hit이-없는-contig를-위한-학습-기반-evidence-layer)
* [알 수 없는 한 생물의 contig를 하나의 bin으로 묶기](#알-수-없는-한-생물의-contig를-하나의-bin으로-묶기)
* [새로 찾은 taxa에 대한 calibration된 confidence score](#새로-찾은-taxa에-대한-calibration된-confidence-score)
* [CPU 예산 안에서 더 깊이 분석할 sample 고르기](#cpu-예산-안에서-더-깊이-분석할-sample-고르기)
* [multivariate anomaly score로 QC 검토할 sample 순위 매기기](#multivariate-anomaly-score로-qc-검토할-sample-순위-매기기)

## database hit이 없는 contig를 위한 학습 기반 evidence layer

![database hit이 없는 contig를 위한 학습 기반 evidence layer](../figures/alg19_learned_unhit_classification/alg19_learned_unhit_classification.png)

제안 단계의 설계이며, 지금 실행되는 것은 panel a뿐이다. (a) 구현된 census(hit 없는 contig를 세는 집계): contig(read를 이어 붙여 만든 서열)의 category가 `unclassified`이고 best hit이 비어 있으면 "no hit"으로 센다. toy run에서는 contig 8개 중 3개가 no hit이고, 사용된 unclassified read(classifier가 배정하지 못한 read) 4,000개 중 180개(4.5%)를 가져가 gate(다음 단계로 갈지 정하는 조건)를 통과한다. (b) 제안된 layer: 서열로 학습한 공개 model이 no-hit contig와 open reading frame(stop codon 사이의 읽기 틀)에 label을 붙이고, 그 결과를 `hit_evidence.tsv`의 별도 열에 쓴다. (c) 제안이 고정하는 제약, 그리고 reference에서 빼 둔 held-out(학습에 쓰지 않고 남겨 둔) taxa(분류군)에서 alignment(read를 서열에 맞춘 자리)만 쓴 경우와 alignment에 학습 layer를 더한 경우를 비교하려는 계획.

#### 단계

1. `python benchmarks/domain_repro/unhit_and_merge_audit.py unhit-census --run LABEL=RUN_DIR -o OUT`은 각 run의
   seal(출력 폴더를 manifest로 봉인하는 일)된 `contigs/contigs.fa`, `tables/contig_category.tsv`,
   `tables/contig_counts.tsv`, `tables/input_summary.tsv`를 읽는다(panel a, file sheet).
2. `category == unclassified`이고 `best_hit`이 비어 있는 contig가 "no hit"이다(panel a, 표의 c5, c6, c8 행).
3. census는 이 contig들에 다시 mapping된 read를 더해 `input_summary.tsv`의 `reads_used`로 나눈다
   (실제로 assemble(read를 이어 붙여 contig를 만드는 일)된 read 수. 이 열이 없으면 `unclassified_reads`). 또한
   아미노산 `--min-orf-aa`(기본 60)개 이상인 six-frame open reading frame을 센다(`--orf-mode stop_to_stop`).
4. gate(panel a, box): 비율이 `--min-unhit-read-pct`(기본 2.0) 이상이거나 no-hit contig 수가 `--min-unhit-contigs`
   (기본 25) 이상이면 `proceed_to_ml_evidence_eval`, 아니면 `stop_small_unhit_pool`이다. 출력은
   `unhit_contig_census.tsv`, `unhit_contigs_detail.tsv`이며 seal된다.
5. 제안(panel b): 후보 공개 model을 no-hit contig와 open reading frame에만 실행하고, 그 label을 `hit_evidence.tsv`의
   별도 열로 더한다. model 이름, version, weight hash는 `provenance.json`에 기록한다.
6. 제안(panel c): 옵션을 켜든 끄든 count, EM(여러 후보에 맞는 read를 추정 비율로 나누는 반복 계산) 값, 기존 call을
   똑같이 유지하고, layer가 있을 때와 없을 때의 recovery와 잘못된 배정을 held-out 수준별로 비교한다.

#### 코드 위치

- `benchmarks/domain_repro/unhit_and_merge_audit.py`: `run_unhit_census`, `count_6frame_orfs`, `build_parser`
  (옵션과 기본값).
- `tests/test_unhit_and_merge_audit.py`(gate 값).
- 학습 layer의 코드는 없다. `hit_evidence.tsv`는 `src/unclassified_meta/taxa.py`가 쓴다.

#### 한계

- 학습 layer, 그 옵션 이름, 출력 열은 구현되어 있지 않다. panel b와 c는 열려 있는 issue
  "learned classification for contigs/ORFs with no hit"을 따른다. 이름이 나온 tool 종류는 후보일 뿐이다.
- panel c 표의 label은 `input/contigs.tsv`에 직접 적어 넣은 예시 값이며 model 출력이 아니다.
- toy는 contig가 너무 적어 contig 수 threshold(기준값)를 넘지 못한다. read 비율만으로 통과한다.
- open reading frame은 언급만 하고 toy에서는 세지 않는다(`input/`에 서열이 없다).
- 이 slide를 위해 census script는 읽기만 했고 실행하지 않았다. gate 계산은 slide script에서 다시 구현했다.

파일: [`figures/alg19_learned_unhit_classification/`](../figures/alg19_learned_unhit_classification) (입력 data, script, PNG, PDF, SVG).

## 알 수 없는 한 생물의 contig를 하나의 bin으로 묶기

![알 수 없는 한 생물의 contig를 하나의 bin으로 묶기](../figures/alg20_contig_bin/alg20_contig_bin.png)

toy contig 6개에 대한 `contig-bin`. (a) 입력: 길이, GC, reference hit, sample 6개의 read 수. plot은 coverage(contig를 덮은 read의 양)를 log(1 + reads per kb)로 보여 준다. (b) contig 쌍의 증거: GC 차이, tetranucleotide(TNF, 4-mer 빈도) cosine similarity, coverage의 Pearson 상관과 cosine similarity, paired-end mate bridge(두 contig의 끝을 잇는 read pair). 연결 규칙과 complete-linkage(두 묶음의 모든 쌍이 조건을 만족해야 합치는 방식) 병합 단계도 함께 보여 준다. (c) 결과: c1, c2, c3이 `bin_0001`이 된다. c4와 c5는 서로 맞지만 c5에 reference hit이 있어, 이 쌍은 `split_diagnosis.tsv`에만 적힌다. c6은 sample에 걸쳐 c1과 같이 움직이지만 GC가 달라 혼자 남는다. 학습되는 model은 없다. 모든 threshold는 고정된 옵션이다.

#### 단계

1. `unclassified-meta contig-bin --run RUN -o OUT [--bam FILE]`은 seal된
   `contigs/contigs.fa`, `tables/contig_category.tsv`, `tables/contig_counts.tsv`를 읽는다. metadata나 group
   인자는 없다(panel a).
2. contig는 길이가 `--min-bin-contig-len`(500) bp 이상이고 reference hit이 없을 때 bin(같은 생물에서 온 것으로 묶은
   contig 집합)에 들어갈 자격이 있다(`--include-protein-like`를 주면 DIAMOND blastx contig도 받는다).
3. contig마다: GC 비율과, reverse complement를 합친 4-mer 빈도 136개(pseudocount 1, 단위 길이). 쌍마다: TNF cosine
   similarity, sample에 걸친 log(1 + reads per kb)의 Pearson r과 cosine, 두 contig의 끝을 잇는 read pair 수
   (`--min-mapq` 10, `--max-end-dist` 1000)(panel b, 표).
4. 쌍은 GC 차이가 `--max-gc-diff`(0.05) 이하이고, mate가 `--min-mate-links`(3) 이상이면서 TNF가
   `--min-tnf-sim-mate`(0.85) 이상이거나, r이 `--min-cov-corr`(0.90) 이상, cosine이 `--min-cov-cosine`(0.92) 이상,
   TNF가 `--min-tnf-sim`(0.92) 이상일 때 연결된다. coverage는 sample이 `--min-samples-coabundance`(6)개 이상이고
   둘 이상의 sample에 read가 있으며 read가 `--min-total-reads`(20)개 이상일 때만 증거로 센다.
5. 연결된 각 group 안에서 cluster는 complete linkage로 합쳐지며, 쌍 점수의 평균이 가장 높은 것부터 합친다. 두 cluster에
   걸친 모든 쌍이 GC, coverage, TNF 하한 검사를 통과해야 하고, 평균 TNF가 threshold에 닿아야 한다(panel b, 번호가
   붙은 병합). nucleotide reference hit이 서로 다른 contig는 합치지 않는다. code는 이웃한 cluster 쌍마다 누적 합계를
   두고 병합 후보를 heap에 넣어 두므로, 병합할 때 모든 쌍을 다시 훑지 않는다. 결과는 같다.
6. 출력(panel c): `contig_bins.tsv`, `bin_summary.tsv`, `split_diagnosis.tsv`. `MANIFEST.json`으로 seal된다.
   `split_diagnosis.tsv`는 4단계를 통과하지만 기본 panel(정량 대상 서열과 decoy를 모은 reference)에서 두 행에 놓이는 쌍
   (`anchored_vs_unmatched`, `multi_reference_hit`)과, 한 행에 있지만 조성이 맞지 않는 쌍(`lumped_incompatible`)을
   적는다.
7. `panel-build --contig-bins OUT`(기본은 꺼짐)은 한 bin의 구성원을 하나의 feature(panel에서 한 생물로 세는 단위)
   `denovo|bin_0001|unmatched`로 만든다. 이 옵션이 없으면 그런 contig 각각이 한 행이다.

#### 코드 위치

- `src/unclassified_meta/contig_bins.py`: `_composition_features`, `_PairMetrics`, `_candidate_evidence_pairs`, `_pair_edge_evidence`,
  `_complete_linkage_bins`, `_extract_mate_bridges`, `_diagnose_splits`, `add_arguments`, `run_contig_bin`,
  `read_contig_bins`.
- `src/unclassified_meta/panel.py`: `define_features`(`contig_bins` 인자), `run`(`--contig-bins`).
- `src/unclassified_meta/cli.py`: `contig-bin`, `panel-build --contig-bins`.

#### 한계

- TNF similarity와 mate-bridge 수는 `input/pairs.tsv`에 준 toy 값이다. slide는 이 값을 서열이나 alignment(read를
  서열에 맞춘 자리)에서 계산하지 않는다. coverage 통계, 연결, 병합, split 쌍은 script가 `input/`에서 계산한다.
- toy bin과 split 행은 이 worktree의 `contig_bins._PairMetrics`,
  `_complete_linkage_bins`, `_diagnose_splits`와 대조했다(같은 bin c1, c2, c3. 같은
  `anchored_vs_unmatched` 쌍 c4, c5).
- 쌍 점수(0.5 TNF + 0.5 r, mate bridge 하나당 0.05씩 20개까지 더함)는 숫자로만 보여 준다.
- 이전 제안은 학습 기반 binner(VAMB, SemiBin2 종류)를 이름으로 들었다. 구현된 command는 학습 model을 쓰지 않는다.
- `lumped_incompatible`과 `multi_reference_hit` 행은 예시에 없다.

파일: [`figures/alg20_contig_bin/`](../figures/alg20_contig_bin) (입력 data, script, PNG, PDF, SVG).

## 새로 찾은 taxa에 대한 calibration된 confidence score

![새로 찾은 taxa에 대한 calibration된 confidence score](../figures/alg21_recovery_confidence/alg21_recovery_confidence.png)

지어낸 자료로 본 recovery-confidence benchmark(정답을 아는 자료로 하는 성능 시험). (a) model에 들어가는 증거 열, 절대 들어가지 않는 열, 그리고 네 개의 data split(자료를 나눈 몫): train은 ridge(계수를 0 쪽으로 줄이는 penalty) logistic regression을 맞추고, dev는 이를 다시 calibration(확률이 실제 비율과 맞도록 조정하는 일)하고 threshold를 고정하며, test와 external은 점수만 매긴다. (b) test 후보 7개의 증거, 기존 규칙의 call, 확률, 정답. 그 아래는 고정된 threshold에서, 그리고 규칙의 false call 수에 맞춘 지점에서 규칙, unique-read 순위, model이 낸 맞는 call과 틀린 call이다. (c) test 확률을 10분의 1 구간으로 나눈 reliability curve, 그리고 점수를 평가하는 규칙.

#### 단계

1. sample과 후보 taxon마다 한 행인 표를 만든다(panel a). feature(model 입력 변수, `model.FEATURES`):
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

#### 코드 위치

- `benchmarks/recovery_confidence/model.py`: `FEATURES`, `feature`, `validate`, `ridge_logit`, `fit`,
  `probability`, `select_cutoff`.
- `benchmarks/recovery_confidence/evaluation.py`: `RankedCalls.matched_tp`, `summarize`, `figure_decision`,
  `evaluate`.
- `benchmarks/recovery_confidence/__init__.py`(command와 옵션), `prepare_native.py`(규칙의 call은
  `assignment_confidence`가 `moderate` 또는 `high`인 경우), `src/unclassified_meta/uncertainty.py`: `classify`.
  `benchmarks/_provenance.py`(표 읽기, 입력 snapshot, seal된 출력).

#### 한계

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

파일: [`figures/alg21_recovery_confidence/`](../figures/alg21_recovery_confidence) (입력 data, script, PNG, PDF, SVG).

## CPU 예산 안에서 더 깊이 분석할 sample 고르기

![CPU 예산 안에서 더 깊이 분석할 sample 고르기](../figures/alg22_sample_selection/alg22_sample_selection.png)

지어낸 자료로 본 sample-selection benchmark. (a) shallow pass(얕게 돌린 첫 분석)에서 얻는 model 입력, deep pass(깊게 돌린 분석)에서 얻는 target log(1 + new taxa / CPU hours), 그리고 split: train은 ridge(계수를 0 쪽으로 줄이는 penalty) regression을 맞추고, dev는 penalty를 고르며, test는 한 번만 순위를 매긴다. (b) held-out sample 8개의 shallow feature(model 입력 변수), 예측 rate, 두 가지 순서, deep-pass 비용과 수확. 그 아래는 CPU hours의 40%로 각 순서가 실행하는 sample이다. (c) CPU-hour 예산에 따라 찾은 새 taxa: predicted-rate 순서, unclassified-read 순서, random 순서 100개의 평균, 사후에 본 최선의 부분집합, 그리고 채택 규칙.

#### 단계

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
6. leakage 방지(panel a): deep-pass 열은 절대 feature가 아니다. `unit_id`가 두 split에
   있거나, test 또는 external의 `unit_id`나 `sample_id`가 model과 함께 저장되어 있으면 run이 멈춘다.

#### 코드 위치

- `benchmarks/sample_selection/model.py`: `FEATURES`, `DEEP_COLUMNS`, `ALPHAS`, `shallow_feature`, `validate`,
  `fit_ridge`, `fit`, `predict_rate`.
- `benchmarks/sample_selection/evaluation.py`: `_select_prospective_prefix`, `_solve_exact_knapsack`, `_evaluate_cohort`, `MIN_UNITS_FOR_ADOPTION`, `ADOPTION_RULE`,
  `evaluate`.
- `benchmarks/sample_selection/__init__.py`(command와 옵션). `benchmarks/_provenance.py`(표 읽기, 입력 snapshot, seal된 출력. 세 benchmark가 같이 쓴다).

#### 한계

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

파일: [`figures/alg22_sample_selection/`](../figures/alg22_sample_selection) (입력 data, script, PNG, PDF, SVG).

## multivariate anomaly score로 QC 검토할 sample 순위 매기기

![multivariate anomaly score로 QC 검토할 sample 순위 매기기](../figures/alg23_qc_anomaly/alg23_qc_anomaly.png)

지어낸 자료로 본 QC-anomaly benchmark. (a) model에 들어가는 QC metric과, 한 domain과 assay의 reference(정상 sample의 기준 분포)를 두 batch(같이 처리된 sample 묶음)의 깨끗한 training sample에서 추정하는 방법. (b) 새 batch의 held-out sample 8개를 anomaly score(reference에서 떨어진 거리)가 높은 순으로 놓고, 기존 규칙의 alert, 가장 큰 metric 편차, 실험실의 QC 기록을 함께 보여 준다. 그 아래는 규칙과 score 상위 2개가 각각 찾은 anomaly, false alarm, 놓친 것이다. (c) host(숙주) fraction 대 unique support fraction: S4는 각 단일 기준은 통과하지만 reference의 경향에서 벗어나 있다. recommendation은 자동 제외를 절대 허용하지 않는다.

#### 단계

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
6. leakage 방지(panel a): training 행과 held-out 행이 `sample_id`, `unit_id`,
   `batch_id` 중 하나를 같이 가지면 run이 멈춘다. 정답은 `independent_qc_status`이며 `rule_flag`가 아니다.

#### 코드 위치

- `benchmarks/qc_anomaly/model.py`: `METRIC_SPECS`, `HUBER_CLIP`, `MIN_TRAIN_SAMPLES`, `validate`,
  `ledoit_wolf_covariance`, `_robust_scale`, `fit`, `chi2_tail_z`, `score_rows`, `_format_attributions`.
- `benchmarks/qc_anomaly/evaluation.py`: `RankedCalls.matched_tp`, `evaluate`,
  `MIN_CONFIRMED_FOR_REVIEW_ADOPTION`.
- `benchmarks/qc_anomaly/__init__.py`(command와 옵션). `benchmarks/_provenance.py`(표 읽기, 입력 snapshot, seal된 출력).

#### 한계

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

파일: [`figures/alg23_qc_anomaly/`](../figures/alg23_qc_anomaly) (입력 data, script, PNG, PDF, SVG).
