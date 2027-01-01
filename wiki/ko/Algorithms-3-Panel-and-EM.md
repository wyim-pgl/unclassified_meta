[알고리즘](Algorithms.md) / Stage 4: panel, equivalence class, EM과 불확실성

assembly로 얻은 contig가 셀 수 있는 feature가 되는 과정과, 여러 feature에 맞는 read를 배정하는 방법.

* [panel-build: contig는 feature가 되고, 나머지는 모두 decoy가 된다](#panel-build-contig는-feature가-되고-나머지는-모두-decoy가-된다)
* [panel-quant: fragment마다 후보 집합 하나, 그다음 equivalence class](#panel-quant-fragment마다-후보-집합-하나-그다음-equivalence-class)
* [EM 배정: 여러 target에 맞는 read는 추정 풍부도에 따라 나눈다](#em-배정-여러-target에-맞는-read는-추정-풍부도에-따라-나눈다)
* [배정을 얼마나 믿을 수 있나: realization, read bootstrap, confidence class](#배정을-얼마나-믿을-수-있나-realization-read-bootstrap-confidence-class)

## panel-build: contig는 feature가 되고, 나머지는 모두 decoy가 된다

![panel-build: contig는 feature가 되고, 나머지는 모두 decoy가 된다](../figures/alg07_panel_build/alg07_panel_build.png)

`panel-build`가 끝난 `run`의 contig(read를 이어 붙여 만든 서열)로 정량용 panel(정량 대상 서열과 decoy를 모은 reference)을 만드는 과정이다. **a**, 예시 contig 일곱 개와 각 contig의 category, 분류한 method, 가장 가까운 reference, 그 hit의 identity(서열 일치율), 합친 read-back fragment(read pair 하나 또는 single read 하나) 수. **b**, feature(panel에서 한 생물로 세는 단위): 가장 가까운 reference가 같은 contig가 bin(같은 생물에서 온 것으로 묶은 contig 집합) 하나를 이룬다. fragment로 가중한 nucleotide identity가 class `same`과 `like`를 가른다. protein에만 hit가 있으면 `protein_like`가 된다. hit가 없는 contig는 cluster(서열이 비슷한 contig 묶음)로 묶는다. `like` bin의 reference genome은 따로 feature 하나가 된다. **c**, `panel.fa`의 모든 서열과, `seq2feature.tsv`가 그 서열에 대해 기록하는 feature 또는 decoy(대상이 아닌 read를 받아 내는 서열) class.

#### 단계

1. **contig 고르기 (a).** `--categories`(기본값 `virus`, 예시는 `virus,unclassified`)나 `--contigs FILE`로
   `tables/contig_category.tsv`의 contig 중 target이 될 것을 고른다. contig k7(bacteria)은 고르지 않는다.
2. **가장 가까운 reference로 bin 만들기 (b).** nucleotide hit가 있는 contig는 자기 `best_hit`의 bin에 들어간다.
   bin의 identity는 BLASTN identity를 `tables/contig_counts.tsv`의 fragment 수로 가중한 평균이다(그 table이 없으면
   contig 길이로 가중한다): (99.1 x 900 + 93.0 x 60) / 960 = 98.72. `--same-identity`(기본값 95) 이상이면 class는
   `same`이고 label은 reference 이름이다. 그보다 낮으면 class는 `like`이고 label은 `-like`로 끝난다.
3. **protein에만 있는 hit.** `diamond_blastx`로 분류된 contig는 protein 제목에 적힌 생물별로 bin에 넣는다. class는
   `protein_like`, label은 `X-like (protein only)`이다.
4. **hit가 없는 contig.** 이 contig끼리 BLASTN(megablast)을 돌린다. 짧은 쪽 contig의 50 % 이상에 걸쳐 identity가
   90 % 이상인 쌍을 single linkage(한 쌍만 이어져도 같은 cluster로 묶는 방식)로 잇는다. cluster 하나가 feature
   하나이며 `denovo|cluster_NNNN|unmatched`가 된다. `--contig-bins`를 주면 `contig-bin`의 bin을 대신 쓴다.
5. **reference genome.** `--no-reference-genomes`를 주지 않으면 nucleotide bin의 이름이 된 genome을 넣는다.
   `same` bin이면 같은 feature에 넣고, `like` bin이면 그 옆에 별도의 `...|reference` feature로 넣는다.
6. **decoy (c).** host(숙주) genome, rRNA reference, run의 나머지 contig를 `decoy_host:<name>`, `decoy_rrna`,
   `decoy_other_contigs`로 덧붙인다(`--no-host-decoy`, `--no-rrna-decoy`, `--no-other-contig-decoy`). category가
   이미 불러온 host나 rRNA인 contig는 한 번 더 넣지 않는다.
7. **파일.** `panel.fa`와 그 Bowtie 2 index, `features.tsv`, `seq2feature.tsv`(sequence, feature_or_decoy, kind,
   source), `decoys.tsv`(decoy, source, n_sequences, total_length), 그리고 맨 마지막에 쓰는 `provenance.json`
   (panel_id, artifact identity, parameter, namespace(reference와 그 release를 나타내는 문자열), input checksum,
   tool version, feature 수, target 서열 수, decoy 서열 수).

#### 코드 위치

- `src/unclassified_meta/panel.py`: `define_features`, `_bin_row` (bin, 가중 identity, class, label)
- `src/unclassified_meta/panel.py`: `cluster_unmatched`, `single_linkage` (hit가 없는 contig)
- `src/unclassified_meta/panel.py`: `build_panel` (reference genome, decoy, `seq2feature.tsv`, provenance)
- `src/unclassified_meta/panel.py`: `refs_namespaces` (namespace 문자열), `verify_panel` (seal(출력 폴더를
  manifest로 봉인하는 일) 확인)
- `src/unclassified_meta/cli.py`: `panel-build`의 옵션과 기본값

#### 한계

- contig, accession, namespace 문자열(`refseq_viral_r230`, `refseq_viral_protein_r230`)은 예시용으로 지어낸
  것이다. 실제 namespace에는 run이 기록한 release가 들어간다.
- 그리지 않은 것: `--strain-clusters`(strain cluster마다 feature 하나, `parent_feature`), `--contig-bins`,
  `--extra-targets`, Kraken2/Centrifuger contig bin, `mixed_identity`, `short_contigs_only`,
  `circular_candidate` 열, 그리고 reference를 `references.used.json`과 대조하는 확인.
- script는 package를 import하지 않고 예시 table에서 `define_features`를 따라 계산한다. feature id, label, 가중
  identity를 `panel.define_features`와 한 번 비교했고 일치한다.

실행: `~/miniconda3/bin/python alg07_panel_build.py`

파일: [`figures/alg07_panel_build/`](../figures/alg07_panel_build) (입력 data, script, PNG, PDF, SVG).

## panel-quant: fragment마다 후보 집합 하나, 그다음 equivalence class

![panel-quant: fragment마다 후보 집합 하나, 그다음 equivalence class](../figures/alg08_equivalence_classes/alg08_equivalence_classes.png)

`panel-quant`가 target과 decoy로 이루어진 panel에 대해 read를 세는 방법이다. **a**, 예시 fragment 열 개와 Bowtie 2가 보고한 alignment(read를 서열에 맞춘 자리), 그 점수. 가장 높은 점수의 alignment만 fragment의 후보 집합을 정한다. **b**, 후보 집합이 같은 fragment를 equivalence class(같은 후보 집합을 가진 read 묶음)로 모은다. ledger(feature에 세지 않은 fragment를 결과별로 적는 장부) 정책에서는 class마다 outcome이 하나다. **c**, sample의 count. `--ambiguous ledger`(기본값)에서는 후보가 여럿인 class를 어느 feature에도 세지 않고, `--ambiguous em`에서는 그 fragment를 후보들에게 나눈다. 막대 그림은 세 feature를 비교한다.

#### 단계

1. **align (a).** Bowtie 2가 `--sensitive -k 10`(`--preset`, `-k/--max-alignments`)으로 sample의 read를
   `panel/index`에, 곧 target과 decoy에 함께 align한다.
2. **가장 좋은 alignment (a).** mate(pair의 한쪽 read)마다 `AS`가 그 mate의 최고 점수와 같은 alignment만
   남긴다. 점수가 낮은 것은 무시한다(f01). read pair에서는 두 mate에서 남긴 alignment를 합친다.
3. **후보 집합 (a).** 남긴 서열을 하나씩 `seq2feature.tsv`에서 찾는다. 같은 feature의 서열 두 개는 후보 하나가
   된다(f02). feature와 decoy class를 정렬한 집합이 그 fragment의 class다. 빈 집합은 unmapped를 뜻한다(f10).
4. **equivalence class (b).** class별로 fragment를 세어 `equivalence_classes.tsv`(sample, candidates,
   fragments)에 쓴다. `unique_counts.tsv`에는 target이 하나뿐인 class가 들어간다.
5. **ledger 정책 (b, c).** target 하나: 그 feature에 센다. target 여럿: `ambiguous`. target과 decoy:
   `ambiguous_decoy`. decoy class 하나: `decoy_<class>`. decoy class 여럿: `decoy_mixed`. 후보 없음: `unmapped`.
   `--ambiguous ledger`에서 `counts.tsv`의 값은 정수다.
6. **EM 정책 (c).** `--ambiguous em`에서는 mapped class를 `em.expected_counts`로 fit한다(EM: 여러 후보에 맞는
   read를 추정 비율로 나누는 반복 계산). decoy도 후보로 경쟁한다. feature는 `counts.tsv`에 기대 fragment 수(소수
   6자리)를 받고, decoy class는 `ledger.tsv`에 받는다. 이때 `ambiguous`, `ambiguous_decoy`, `decoy_mixed`는 0이다.
7. **확인.** 두 mode 모두에서 sample의 outcome을 더하면 input fragment 수(여기서는 10)가 되어야 한다.

#### 코드 위치

- `src/unclassified_meta/fragments.py`: `run_bowtie2`, `sam_fragments`, `best_refs`, `fragment_class`,
  `count_classes`, `outcome_of_class`
- `src/unclassified_meta/panel.py`: `quantify`, `_ledger_policy`, `write_class_tables`, `load_seq2feature`
- `src/unclassified_meta/em.py`: `expected_counts`, `round_preserving`
- `native/um-fragments`: 같은 counting loop를 가진 선택 사항 helper(Python이 불러 쓰는 별도 실행 파일)

#### 한계

- 예시는 single read와 짧은 서열 이름(`c1`, `chr1`)을 쓴다. 실제 panel 서열의 이름은 `contig|...`, `ref|...`,
  `decoy|host:<name>|...`이다. A, B, C는 feature id를 대신한다.
- script는 package와 같은 시작점에서 plain EM으로 예시 class를 fit하고 tangent-plane bound(접평면으로 구한
  상한)에서 멈춘다. package는 같은 map을 SQUAREM(EM 가속법)으로 가속한다. 예시 결과를 `em.expected_counts`와 한 번
  비교했고, 기록되는 소수 6자리까지 모두 일치한다.
- 그리지 않은 것: `--reads-scope`, sample별 cache, `--imputations`, provenance seal(출력 폴더를 manifest로
  봉인하는 일).

실행: `~/miniconda3/bin/python alg08_equivalence_classes.py`

파일: [`figures/alg08_equivalence_classes/`](../figures/alg08_equivalence_classes) (입력 data, script, PNG, PDF, SVG).

## EM 배정: 여러 target에 맞는 read는 추정 풍부도에 따라 나눈다

![EM 배정: 여러 target에 맞는 read는 추정 풍부도에 따라 나눈다](../figures/alg09_em_assignment/alg09_em_assignment.png)

`--ambiguous em`과 `--assign em` 뒤에서 도는 EM(여러 후보에 맞는 read를 추정 비율로 나누는 반복 계산)이다(`em.expected_counts`). **a**, 한 sample의 예시 equivalence class 여섯 개, target 비율의 log-likelihood(로그 가능도), 그리고 반복을 시작하기 전에 정해지는 것: 서로 독립인 group, 최적 share가 정확히 0인 target, laminar(class끼리 포함되거나 겹치지 않는) group의 closed form(반복 없이 바로 구하는 해). **b**, E-step과 M-step. 첫 몇 EM step의 기대 read 수, log-likelihood, certified bound(최댓값까지 남은 거리의 보증된 상한), 손으로 계산한 step 하나, 그리고 기록되는 count. **c**, plain EM과 SQUAREM(EM step 두 번으로 다음 위치를 외삽하는 가속법)의 EM step별 certified bound와 정지 수준, 가속 규칙.

#### 단계

1. **class (a).** input은 `{candidate set: reads}`이다. 여기서는 target A-D에 걸친 class 여섯 개에 read 108개가
   있다.
2. **group (a).** read를 공유하지 않는 target은 따로 fit한다(`_class_components`).
3. **dominated target (a).** D는 A와 함께만 나오고, A는 더 많은 class에 들어 있다. D의 share를 A로 옮겨도
   likelihood는 결코 낮아지지 않으므로, fit 전에 D를 정확히 0으로 둔다(`dominated`).
4. **laminar group (a).** group의 어느 두 class도 포함 관계이거나 서로 겹치지 않으면 최댓값에 closed form이
   있다(`_Tree.flow`): child의 share는 그 아래 read 수를 parent 아래 read 수로 나눈 값이다. 예시에는 교차하는
   class({A, B}와 {B, C})가 있어 EM이 필요하다.
5. **시작 (b).** 공유 class마다 dominated가 아닌 후보들에게 똑같이 나눈다: 58, 36, 14, 0.
6. **E-step과 M-step (b).** 기대 read 수 x_i = theta_i * (i가 든 class에 대해 n_j / (그 class의 share)를 더한
   값). 새 비율 theta_i = x_i / N. 표에는 step 0-4와 마지막 plain EM step이 있다.
7. **정지 규칙 (b, c).** bound max_i(x_i / theta_i) - N은 log-likelihood가 최댓값보다 얼마나 아래에 있는지를
   제한한다. 이 bound, 또는 `_dual_gap`의 더 좁은 dual bound가 min(`gap_tol` 0.5, `dual_tol` 1e-4) 이하이면 fit을
   멈춘다. `max_iter`는 200000이다. 거기에 이르지 못한 fit은 `converged = False`가 되고 `panel-quant`는 error로
   멈춘다.
8. **SQUAREM (c).** code는 EM step 두 번으로 외삽하고 EM step을 한 번 더 한 뒤, log-likelihood가 두 번째 EM
   step의 값보다 낮지 않을 때만 그 결과를 받아들인다. 그렇지 않으면 step 길이를 plain EM step 쪽으로 옮긴다.
   예시는 plain EM step 22번, 또는 SQUAREM iteration 4번(EM step 12번)이 필요하다.
9. **반올림 (b).** `round_preserving`은 소수 6자리로 쓰고, 나머지가 가장 큰 값부터 올려서 기록된 count의 합이
   read 수와 같게 한다.

#### 코드 위치

- `src/unclassified_meta/em.py`: `expected_counts`, `_class_components`, `_fit_component`, `dominated`
- `src/unclassified_meta/em.py`: `_Classes.estep`, `_Classes.loglik`, `_grad`, `_gap`, `_dual_gap`, `_squarem`
- `src/unclassified_meta/em.py`: `_Tree` (laminar closed form), `round_preserving`, `GAP_TOL`, `DUAL_TOL`
- `native/um-em` (`--engine native`): Rust로 쓴 같은 kernel; `native/um-em/README.md`

#### 한계

- script는 예시 class에 대해 plain EM, SQUAREM(backtracking이 있는 scheme S3), 두 가지 bound를 구현한다.
  `_newton_polish`는 뺐다. package는 작고 느린 group에서 128번째 iteration마다만 이것을 시도한다.
- 그림의 x축은 계산한 EM step 수다. SQUAREM iteration 한 번에는 EM step 두 번에 더해, 시도한 외삽마다 한 번이
  든다. package는 SQUAREM iteration 수를 보고한다(여기서는 4).
- 그림은 두 방법 모두 tangent-plane bound(접평면으로 구한 상한)를 보여 준다. package는 dual bound에서 조금 더
  일찍 멈출 수 있다. 예시 class에서 script의 SQUAREM 결과를 `em.expected_counts`와 한 번 비교했다: count가 같고
  iteration도 똑같이 4번이다.
- genome 길이 보정은 그리지 않았다. code에 없기 때문이다. EM은 read count에 대해 계산한다.

실행: `~/miniconda3/bin/python alg09_em_assignment.py`

파일: [`figures/alg09_em_assignment/`](../figures/alg09_em_assignment) (입력 data, script, PNG, PDF, SVG).

## 배정을 얼마나 믿을 수 있나: realization, read bootstrap, confidence class

![배정을 얼마나 믿을 수 있나: realization, read bootstrap, confidence class](../figures/alg10_imputation_bootstrap/alg10_imputation_bootstrap.png)

EM count 뒤에 있는 불확실성을 세 가지로 본다. 예시는 target이 세 개인 sample 하나다. **a**, posterior realization(애매한 read를 모두 한 후보에 넣어 뽑은 정수 결과 하나): 공유 class의 후보별 share를 Dirichlet 분포에서 뽑고, 공유 read를 쪼개지 않은 read 단위로 뽑는다. realization 스무 개 중 네 개와 그 평균, SD. **b**, read bootstrap(read를 복원 추출해 다시 계산하는 일): 모든 input fragment를 class에 대한 multinomial 한 번으로 복원 추출하고(unmapped read 포함) EM을 다시 fit한다. replicate(다시 뽑은 한 벌) 네 개와 백 개의 요약. **c**, EM count에 대한 bootstrap count의 비, 그리고 feature별 confidence class와 그것을 정하는 규칙.

#### 단계

1. **class (a).** input fragment 700개: A만 300, B만 8, A와 B 공유 100, C만 150, unmapped 142. EM count는
   A 397.40, B 10.60, C 150이다.
2. **realization (a).** laminar group에서는 정확하게 뽑는다: share를
   Dirichlet(자기 read 수 + prior 0.5)에서 뽑고, 공유 read를 read 단위의 multinomial 한 번으로 뽑는다. 교차하는
   class가 있는 group은 같은 두 추출을 되풀이하는 Gibbs chain을 쓴다(500 sweep, 후보 256개에서 importance
   resampling으로 시작). `em-uncertainty --realizations`(기본값 20)가 이것을 쓴다. `panel-quant --imputations M`은
   `da --imputations`용으로 같은 종류의 table을 쓰고, `da --imputations`는 fit들을 Rubin's rules로 합친다.
3. **read bootstrap (b).** `--bootstraps`(기본값 100). replicate 하나는 후보 tuple 순으로 정렬한 class에 대한
   multinomial(input fragments, class fragments / input fragments) 한 번이며 unmapped class도 포함한다. 그래서
   replicate의 fragment 합계는 그대로다. replicate의 mapped class에 EM을 다시 fit한다.
4. **요약 (b).** `em_bootstrap_abundance.tsv`: `em`, `boot_mean`, `boot_sd`, `boot_p2_5`, `boot_p97_5`,
   `boot_cv`(`boot_mean`이 `--min-mean-for-cv`, 기본값 1 이상일 때 준다).
5. **taxa-uncertainty (b).** classifier(read를 분류군에 배정하는 프로그램)의 class와 그 밖의 read에 대해 같은
   방식으로 뽑는다. panel이 unclassified read(classifier가 배정하지 못한
   read)를 센 merged table에서는 multinomial 한 번이 양쪽을 모두 덮는다.
6. **confidence class (c).** `unique_fraction` = unique fragment 수 / EM fragment 수이며 sample 전체의 합으로
   계산한다. `low`: fraction이 `--unique-fraction-cut`(기본값 0.5, `em_driven`)보다 작거나, unique fragment가
   10개보다 적거나, bootstrap CV(SD를 평균으로 나눈 값)의 median이 0.5보다 크거나, EM이 unique의 2배보다 크다.
   `high`: low가 아니고, fraction이 0.8 이상, CV가 0.2 이하, identity class가 `same` 또는 `reference`,
   `mixed_identity`가 아니다. `moderate`: 그 밖의 경우. 여기서 A는 moderate(0.755), B는 low(unique fragment 8개),
   C는 high다.

#### 코드 위치

- `src/unclassified_meta/em.py`: `imputations`, `_Tree.flow`, `_chains`, `_sir_starts`, `PRIOR`, `SWEEPS`
- `src/unclassified_meta/uncertainty.py`: `resample_classes`, `_sample_task`, `run`, `classify`,
  `confidence_rule`, `add_arguments`
- `src/unclassified_meta/taxa_uncertainty.py`: `_sample_task` (세 가지 bootstrap 배치), `_taxa_criteria`
- `src/unclassified_meta/panel.py`: `quantify` (`--imputations`), `src/unclassified_meta/em.py`: `rubin`

#### 한계

- 예시 group은 laminar다. 그래서 script는 fit에 closed form을, 추출에 정확한
  Dirichlet-tree draw를 쓴다. 교차하는 class용 Gibbs chain은 한 줄로 설명만 하고 돌리지 않는다.
- script는 package와 같은 seed 방식(bootstrap은 `default_rng([seed, 3, sample_index])`, realization은 stream 4)과
  같은 추출 순서를 쓴다. script의 EM count, 처음 몇 realization과 replicate, bootstrap 평균과 SD를
  `uncertainty._sample_task`와 한 번 비교했고 일치한다. 이것은 `--engine python`에서 성립한다. native
  engine(EM을 계산하는 구현(Python 또는 Rust))은 자기 random stream을 쓴다.
- sample이 하나뿐이다: `boot_cv_median`은 sample에 대한 median이고 합계는 sample에 대한 합이다.
- 그리지 않은 것: 다른 기준(`even_split`, `any_candidate`), aggregation, 출력 그림 두 개, `taxa-uncertainty`의
  joint-EM 배치, Rubin's rules 자체.
- bootstrap과 realization은 library(sequencing 한 번에 올린 sample 하나) 하나 안의 read sampling과 배정을
  나타낸다. biological replicate가 아니다.

실행: `~/miniconda3/bin/python alg10_imputation_bootstrap.py`

파일: [`figures/alg10_imputation_bootstrap/`](../figures/alg10_imputation_bootstrap) (입력 data, script, PNG, PDF, SVG).
