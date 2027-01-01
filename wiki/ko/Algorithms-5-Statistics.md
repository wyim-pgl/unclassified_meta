[알고리즘](Algorithms.md) / Stage 5: bleed floor, detection, differential abundance, robustness

count table에서 group 사이의 검정된 차이까지.

* [다른 library에서 넘어온 read: bleed floor](#다른-library에서-넘어온-read-bleed-floor)
* [EM count에서의 0: 존재와 structural zero를 뒷받침하는 근거](#em-count에서의-0-존재와-structural-zero를-뒷받침하는-근거)
* [imputation table에 걸친 differential abundance: ANCOM-BC2와 Rubin 규칙](#imputation-table에-걸친-differential-abundance-ancom-bc2와-rubin-규칙)
* [differential abundance 판정은 다른 방법과 다른 sample에서도 유지되는가?](#differential-abundance-판정은-다른-방법과-다른-sample에서도-유지되는가)

## 다른 library에서 넘어온 read: bleed floor

![다른 library에서 넘어온 read: bleed floor](../figures/alg15_bleed_floor/alg15_bleed_floor.png)

library(sequencing 한 번에 올린 sample 하나) 네 개(H1, H2 healthy; D1, D2 diseased)와 taxon(분류군) 세 개로 된 예제 lane(같이 sequencing된 library 묶음)에 `bleed-floor`를 적용한다. (a) count table과 칸마다의 `pooled_other`: 같은 lane의 다른 library에 있는 그 taxon의 read 수다. (b) 노출된 marker(누출률을 재는 데 쓰는 read가 많은 taxon)마다의 implied rate, library별 누출률(그 값들의 0.10 quantile(분위수)), 기대 누출 lambda = rate x pooled_other, 그리고 floor max(k x lambda, lambda의 Poisson 0.999 quantile)를 보인다. 이 floor가 bleed floor(다른 library에서 넘어온 read로 설명되는 상한)다. (c) 칸마다의 flag(판정 표시), floor에 견준 관측 count, read가 모두 floor 아래인 group(`bleed_only_zero`)을 보인다. count는 하나도 바뀌지 않는다. ANCOM-BC2의 structural zero(한 group의 모든 sample에서 0인 경우) 규칙은 그 group에서 여전히 존재한다고 본다.

#### 단계

1. 입력(panel a, 위): `taxa-table` 또는 `panel-quant`의 봉인된 `counts.tsv`, `--group`이 있는 metadata, 그리고
   선택으로 `--lane`(기본: 모든 sample이 한 lane). 예제 table은 `input/counts.tsv`다.
2. `pooled_other[s,t]`(panel a, 둘째 table): s의 lane에 있는 다른 library에서 taxon t를 더한 값이다.
3. marker와 노출(panel a, 주석): lane마다 read가 가장 많은 `--markers`(50)개 taxon을 고르며, 각각 read가
   `--min-marker-reads`(100000) 이상이어야 한다. library s에서 그 marker의 `pooled_other`가 `--min-marker-reads`
   이상이면 marker가 노출된 것이다. 예제에서 각 virus는 자기가 사는 library에서는 노출되지 않는다(panel b의 줄표).
4. library별 rate(panel b, 첫째 table): 노출된 marker마다 r = (count + 0.5) / pooled_other를 구하며 count 0도
   넣는다. `rate[s]`는 이 값들의 `--quantile`(0.10, 선형 보간)이다. library에는 노출된 marker가 `--min-markers`(3)개
   있어야 하고 rate가 `--max-rate`(0.05) 이하여야 한다. 아니면 `unassessed`다.
   예제에는 taxon이 세 개뿐이라 `--min-markers 2`로 돌렸다. 이 점은 slide에 적혀 있다.
5. 기대 누출(panel b, 둘째 table): lambda[s,t] = rate[s] x pooled_other[s,t].
6. floor(panel b, 셋째 table): max(`--k`(3) x lambda, `--poisson-level`(0.999)에서의 lambda의 Poisson quantile).
   `pooled_other`가 0인 곳은 0이다. lambda가 작은 곳에서는 quantile이 값을 정한다(table 아래에 이름을 적은 세 칸).
7. 칸별 flag(panel c, table과 plot): `zero`(count 0), `below_bleed_floor`(0 < count <= floor),
   `above_bleed_floor`(count > floor), `no_rate`(rate가 없는 library의 0이 아닌 count). plot은 예제의 각 칸을
   floor 곡선에 견주어 보인다. 점선은 k x lambda만 그린 것이다.
8. group별(panel c, 아래): `bleed_by_group.tsv`는 taxon과 group마다 0이 아닌 sample 수와 floor 위의 sample 수를
   센다. `bleed_only_zero`는 read는 있으나 floor 위인 것이 하나도 없는 group을 표시한다.

예제 숫자는 `unclassified_meta.bleed.estimate`, `flags`, `by_group`과 대조했다(rate, floor, flag, group 판정이
같다). script 자체는 package를 import하지 않는다.

#### 코드 위치

- `src/unclassified_meta/bleed.py`: `pooled_other`, `lane_markers`, `estimate`(노출, implied rate, quantile,
  `--absent-markers`), `poisson_quantile`, `poisson_sf`, `floors`, `flags`, `by_group`, `run`, `load`
- `src/unclassified_meta/manifest.py`: `sealed_bytes`(봉인된 입력은 각각 한 번 읽어 sha256과 대조한다)
- `src/unclassified_meta/cli.py`: `bleed-floor`의 옵션과 기본값
- `src/unclassified_meta/detection.py`: `load_bleed`, `_floors`(`detection --bleed-floor`)
- README.md, "Reads leaked from other libraries: `bleed-floor`"

#### 한계

- 예제는 `--min-markers 2`를 쓴다. 기본값 3이면 library H1, H2, D1은 `unassessed`가 된다. 실제 실행은 marker를
  최대 50개 쓰므로 0.10 quantile이 marker 하나에 훨씬 덜 민감하다.
- 그리지 않은 것: 여러 lane, `--absent-markers`(없다고 알려진 쌍에서 rate = sum(count) / sum(pooled_other);
  글 한 줄뿐), 폴더에 `unique_counts.tsv`가 있을 때 거기서 가져오는 rate count(없으면 1 미만의 count를 0으로 둔
  것), `tail_p`, `bleed_markers.tsv`, `no_rate`와 `zero` flag(글로만), library에 rate가 없을 때 비어 있는
  `structural_zero_bleed_aware`.
- 이 model은 library 하나의 누출률이 모든 taxon에 같고, 노출된 marker 가운데 적어도 `--quantile`만큼의 비율은
  그 library에 없다고 가정한다.

파일: [`figures/alg15_bleed_floor/`](../figures/alg15_bleed_floor) (입력 data, script, PNG, PDF, SVG).

## EM count에서의 0: 존재와 structural zero를 뒷받침하는 근거

![EM count에서의 0: 존재와 structural zero를 뒷받침하는 근거](../figures/alg16_detection_structural_zero/alg16_detection_structural_zero.png)

healthy sample 셋과 diseased sample 셋에 있는 예제 taxon 하나에 `detection`을 적용한다. (a) sample별 근거: LCA(가장 낮은 공통 조상) read, unique read(후보가 이 taxon 하나뿐인 read), EM(여러 후보에 맞는 read를 추정 비율로 나누는 반복 계산) 기대 count, imputation(애매한 read를 한 후보에 넣어 만든 정수 table 하나) 네 개에 걸친 평균과 0이 아닌 비율, 그리고 bleed floor와 그 flag다. plot은 세 가지 count 출처를 sample별로 보인다. healthy sample에는 unique read가 없지만 EM은 그 가운데 둘에 공유 read의 일부를 준다. (b) group별 요약: 출처마다 count != 0인 sample, read 수, 그리고 그 group의 모든 sample이 0인지를 보인다. (c) 뒤따르는 검정이 하는 일: structural zero(한 group의 모든 sample에서 0인 경우)는 ANCOM-BC2가 받은 table에 자기 규칙을 적용한 것이며, EM 값은 쓰인 그대로 남는다.

#### 단계

1. 입력: `--em`, 곧 봉인된 `taxa-table --per-read --assign em` 폴더(`counts.tsv`, `unique_counts.tsv`,
   `imputations/counts_NNN.tsv`), `--group`이 있는 metadata, 선택으로 `--lca`(같은 rank(종, 속 같은 분류 단계)와
   taxonomy 이름의 `taxa-table --assign lca` 폴더)와 `--bleed-floor`(`--em` 또는 `--lca`의 `counts.tsv`로 만든
   봉인된 `bleed-floor` 폴더). 예제 자료: `input/evidence.tsv`, `input/imputations.tsv`.
2. sample별(panel a): `lca_count`, `unique_count`, `em_expected`, `imputation_mean`, `imputation_nonzero_frac`
   (count가 0보다 큰 imputation의 비율), 그리고 `--bleed-floor`가 있으면 `bleed_floor`와 `bleed_flag`. 어떤 행을
   평가하지 않은 출처는 `NA`로 쓴다(예: 합친 table에서 panel(정량 대상 서열과 decoy를 모은 reference)에만 있는
   feature(panel에서 한 생물로 세는 단위)의 LCA).
3. group별(panel b): 출처마다 `<source>_present_samples`(count != 0), `<source>_reads`(합),
   `struc_zero_<source>`(그 group의 모든 sample이 0). 어떤 값에도 threshold(기준값)를 두지 않는다. 기대 read 0.31과
   0.08도 존재로 센다. `--bleed-floor`가 있으면 floor 위의 sample 수, `struc_zero_bleed_aware`,
   `bleed_only_zero`가 붙는다.
4. imputation(panel b, 주석): `imputation_all_zero_frac`는 그 group의 모든 sample이 0인 imputation의 비율이다
   (예제에서 healthy 0.50). 그 비율이 0과 1 사이(양 끝 제외)이면 `inconsistent`가 참이다.
5. 해석(panel b, 주석): 각 group은 unique, EM, LCA read의 합에서 처음 맞는 class(zero, shared only, LCA only,
   LCA zero, unique)를 받는다. 예제는 healthy에 "shared only", diseased에 "unique"를 주며 ` | `로 잇는다.
6. 뒤따르는 단계(panel c): EM 기대 table에 `da`를 돌리면 healthy sample 둘이 0이 아니므로, ANCOM-BC2의 규칙(모든
   sample의 count가 정확히 0인 group)은 structural zero로 부르지 않고 그 taxon을 검정한다.
   `da --imputations --struc-zero`는 fit(table 하나에 model을 맞춘 결과) 4개 가운데 2개에서 healthy가 모두 0임을
   찾아 `mi_structural_zeros.tsv`에 적고, 합친 추정값 없이 p = 1을 준다. `da-robustness`는
   `unique_zero_in_group`을 세우며, 이 때문에 결론은 `exploratory`에 머문다.

예제 table은 `unclassified_meta.detection.detection_tables`와 대조했다(sample별 값, group 열, bleed 열, 해석
문구가 같다). script는 package를 import하지 않는다.

#### 코드 위치

- `src/unclassified_meta/detection.py`: `load_em`, `load_lca`, `load_bleed`, `_lca_unassessed_mask`(NA 행),
  `detection_tables`, `_classify`, `interpretation`, `run`
- `src/unclassified_meta/manifest.py`: `sealed_bytes`(봉인된 입력은 각각 한 번 읽어 sha256과 대조한다)
- `src/unclassified_meta/r/ancombc2.R`: `struc_zero`, `neg_lb`, `structural_zeros.tsv`(존재는 count != 0)
- `src/unclassified_meta/da.py`: `combine_structural_zeros`, `combine_imputations`
- `src/unclassified_meta/robustness.py`: `group_unique_support`, `conclude`(조건 6)
- Reference.md, "Zeros with EM counts: `detection`"

#### 한계

- taxon 하나뿐이다. `detection_summary.tsv`(feature당 한 행, `struc_zero_levels_<source>`)는 table로 그리지 않았다.
- 예제의 bleed floor 값은 계산한 것이 아니라 입력으로 준 것이다(`alg15_bleed_floor` 참조).
- panel c는 code 경로에서 따라 나오는 바를 적은 것이다. 예제 taxon에 ANCOM-BC2 fit을 돌리지는 않았다. ANCOM-BC2가
  표시한 taxon이 그 fit의 결과 table에서 빠진다는 점은 `r/ancombc2.R`과 README에서 가져왔다.
- `--neg-lb`(ANCOM-BC2의 민감도 분석)와 `--feature`는 보이지 않았다.
- LCA나 unique read에서의 structural zero는 read 근거이지, 생물학적으로 없다는 증명이 아니다.

파일: [`figures/alg16_detection_structural_zero/`](../figures/alg16_detection_structural_zero) (입력 data, script, PNG, PDF, SVG).

## imputation table에 걸친 differential abundance: ANCOM-BC2와 Rubin 규칙

![imputation table에 걸친 differential abundance: ANCOM-BC2와 Rubin 규칙](../figures/alg17_da_ancombc2_mi/alg17_da_ancombc2_mi.png)

예제 fit에 `da --imputations`를 적용한다. `da`는 differential abundance(group 사이의 풍부도 차이 검정)를 하는 command다. (a) ANCOM-BC2를 EM 기대 table과 M개의 imputation table 각각에 돌린다. pooling(여러 fit의 결과를 하나로 합치는 일)에는 imputation fit M개만 들어간다. (b) taxon 하나를 M = 3개 fit에 걸쳐 합친다: 평균 추정값, within 분산과 between 분산, 전체 분산, lambda(`fmi`), Barnard-Rubin 자유도, 양측 p. plot은 각 fit과 합친 추정값을 표준오차와 함께 보인다. (c) taxon 다섯 개의 `mi_results.tsv`와 BH로 보정한 q, 그리고 `mi_structural_zeros.tsv`: structural zero(한 group의 모든 sample에서 0인 경우)는 taxon마다 fit에 걸쳐 세기만 하고 결코 합치지 않는다.

#### 단계

1. fit(panel a): `r/ancombc2.R`을 같은 `--formula`, `--group`, `--prv-cut`(0.10), `--alpha`(0.05), `--p-adjust`로
   `counts.tsv`(`ancombc2_results.tsv`에 쓰며 pooling에는 결코 들어가지 않는다)와 봉인된
   `imputations/counts_NNN.tsv` 모두(`imputations/ancombc2_results_NNN.tsv`; fit의 model 경고는
   `imputations/warnings_NNN.txt`로 보관한다)에 돌린다. LFC(log fold change, 로그
   배수 변화)는 자연로그 배수 변화다. `--formula`와 `--rand-formula`에는 변수 이름과 formula 연산자만 쓴다.
   `log()` 같은 함수 호출은 어떤 fit도 돌리기 전에 거부한다.
2. 어떤 fit을 세는가(panel c, 주석): 한 taxon에서 fit의 LFC, SE, p가 유한하고 ANCOM-BC2가 검정할 수 있었을 때 그
   fit을 센다. W != 0인데 p = 1이면 잔차 자유도가 없는 검정에 ANCOM-BC2가 채워 넣은 값이다(`untestable`).
   M개 fit을 모두 셀 때만 taxon을 합친다.
3. fit의 자유도(panel b, table): ANCOM-BC2가 자유도를 쓰지 않으므로 fit 자신의 W와 p에서 되찾는다. fit에 걸친
   중앙값이 nu_com이다(예제에서 8.0).
4. Rubin 규칙(panel b): Q = LFC의 평균; W = SE^2의 평균; B = LFC의 분산(ddof 1); T = W + (1 + 1/M) B;
   합친 SE = sqrt(T); lambda = (1 + 1/M) B / T, `fmi_<term>`으로 쓴다.
5. Barnard-Rubin(panel b): nu_m = (M - 1) / lambda^2; nu_obs = nu_com (nu_com + 1) / (nu_com + 3) x (1 - lambda);
   nu = 1 / (1/nu_m + 1/nu_obs); p는 자유도 nu의 t = Q / sqrt(T)에서 구한다. 예제에서 모든 fit은
   p < 0.02이지만 fit끼리 어긋나서 합친 p는 0.074다.
6. 보정(panel c): `--p-adjust BH`(기본; holm, BY, bonferroni, none도 받는다)를 term마다, 적어도 한 fit에서 검정된
   모든 taxon에 건다. 합치지 않은 taxon은 p = 1을 유지하고 family에 남는다. `diff`에는 q < `--alpha`와 합친
   taxon이 필요하다.
7. structural zero(panel c, 아래; `--struc-zero`가 있을 때만): 각 fit의 `structural_zeros.tsv`를
   `imputations/structural_zeros_NNN.tsv`로 보관한다. `mi_structural_zeros.tsv`는 taxon마다 `n_fits`,
   `n_fits_absent`, `frac_fits_absent`, `absent_in_groups`, `inconsistent`를 준다. 이 표시는 결코 합치지 않으며,
   어느 fit에서 표시된 taxon은 p = 1 말고는 합친 LFC, SE, p를 받지 않는다.

예제 fit(`input/fits.tsv`; p 값은 자유도 8의 t 분포에서 만들었다)은 `unclassified_meta.da.combine_imputations`와
대조했다. taxon 다섯 개 모두 합친 LFC, SE, df, fmi, p, q, status가 같다.
script는 package를 import하지 않으며, t 분포에 `scipy.stats`를 쓴다.

#### 코드 위치

- `src/unclassified_meta/da.py`: `check_formula`, `run_ancombc2`, `imputation_inputs`, `_fit_imputations`, `_untestable`,
  `combine_imputations`, `p_adjust`, `combine_structural_zeros`
- `src/unclassified_meta/em.py`: `rubin`, `df_from_p`, `two_sided_p`
- `src/unclassified_meta/r/ancombc2.R`: fit(`pseudo_sens = TRUE`, `struc_zero`, `neg_lb`), `structural_zeros.tsv`
- `src/unclassified_meta/cli.py`: `da`의 옵션과 기본값
- `docs/MI_POOLING_AUDIT.md`; README.md, "Reads that fit several taxa: EM and multiple imputation"

#### 한계

- 이 slide를 위해 ANCOM-BC2 fit을 돌리지 않았다. fit별 LFC, SE, W, p는 예제 입력이다.
- 그리지 않은 것: `diff_robust_<term>`(합친 판정과, fit의 절반 이상에서 ANCOM-BC2 자신의 `diff_robust`),
  `n_fits`, `n_untestable`, status `untestable`과 `not_estimated`, `--rand-formula`, `--neg-lb`,
  `--reference-level`, batch R worker.
- M = 3은 손으로 따라 읽기 위한 것이다. README는 imputation 10개를, `fmi`가 0.3을 넘으면 20개 이상을 권한다.

파일: [`figures/alg17_da_ancombc2_mi/`](../figures/alg17_da_ancombc2_mi) (입력 data, script, PNG, PDF, SVG).

## differential abundance 판정은 다른 방법과 다른 sample에서도 유지되는가?

![differential abundance 판정은 다른 방법과 다른 sample에서도 유지되는가?](../figures/alg18_robustness/alg18_robustness.png)

예제 결과에 `da-robustness`를 적용한다. differential abundance 판정이 얼마나 견고한지 보는 command다. (a) prevalence filter(일정 비율 이상의 sample에 있는 taxon만 남기는 일)를 한 번 건 뒤, 같은 sample, formula, 기준 level로 ANCOM-BC2, ALDEx2, LinDA(선택으로 MaAsLin 3)를 돌린다. (b) taxon 다섯 개의 primary fit을 dot matrix로 그린다. 효과의 부호는 위 또는 아래 방향 삼각형으로, q < 0.05이면 속을 채운다. 옆에는 유의한 방법의 수와 concordance(방법들 사이의 일치) class를 적는다. 세 방법이 모두 동의하는 판정은 "Robust across three complementary differential abundance frameworks"로 보고한다. (c) 따로 열로 보고하는 반복 점검: unit(같은 개체에서 나온 sample 묶음) 하나 빼기, unit에 걸친 exact sign-flip 검정, share(table 합계에서 차지하는 비율) 점검, 그리고 `conclusion` 뒤의 규칙이다.

#### 단계

1. 설계(panel a): prevalence filter `--prv-cut`(0.10)을 primary table에 한 번 걸고 각 방법 자체의 filter는 끈다.
   모든 방법이 같은 sample, `--formula`, 기준 level, `--p-adjust`(BH)를 받는다. `--methods`의 기본값은
   `ancombc2,aldex2,linda`이고 `maaslin3`은 선택이다. 효과는 척도가 서로 달라서(자연로그, log2 CLR) 방향과 순위로만
   비교한다. `--formula`와 `--rand-formula`에는 변수 이름과 formula 연산자만 쓴다. `log()` 같은 함수 호출은
   거부한다.
2. concordance(panel b; `input/primary.tsv`): taxon마다 n = q < `--alpha`(0.05)인 방법의 수다. class는 처음 맞는
   것이다: `none`(n = 0), `conflicting_direction`(유의한 방법들의 부호가 다르다), `single_method`(n = 1),
   `all_significant_same_direction`(요청한 모든 방법), `majority_significant_same_direction`(절반 초과),
   `partial_significant_same_direction`(절반 이하; 방법이 네 개 있어야 한다).
3. 다시 맞추기(panel b, 아래): unique만의 table, bootstrap(read를 복원 추출해 다시 계산하는 일) table
   (`--bootstrap-fits`, 기본 20), posterior realization(`--realization-fits` 10), leave-one-out table, 다른
   prevalence 기준(`--prv-cuts` 0.25,0.5). 방향 안정도는 성공한 fit 가운데 primary와 부호가 같은 비율이고, 유의성
   안정도는 q < alpha이면서 그 부호인 비율이다. 요청한 bootstrap 또는 realization fit 가운데 성공한 것이 절반에
   못 미치면 둘 다 평가하지 않는다. 이들의 p 값은 결코 합치지 않는다.
4. unit 하나 빼기(panel c, 첫째 table; `input/loo.tsv`; `--unit`): 빼면 q < alpha를 잃게 되는 unit이 driver이며
   `single_sample_driven`을 세운다. leave-one-out fit은 효과의 부호가 primary와 같을 때만 유의한 것으로 센다.
   `replicate_consistency`에는 모든 leave-one-out fit이 성공해야 하고, driver가 없어야 하며, 유의한 방법에서
   leave-one-out 방향 안정도가 0.9 이상이어야 한다.
5. unit sign-flip 검정(panel c; `input/units.tsv`): unit별 log10(CPM + 1)의 변화를 쓴다. 2^n개 부호 pattern을 모두
   나열하며, `unit_exact_p`는 |mean|이 관측값 이상인 pattern의 비율이다. 짝지은 unit 셋으로는 2/8 = 0.25보다
   작은 값이 나오지 않는다(`unit_exact_p_min`).
6. share 점검(panel c, 둘째 table; `input/shares.tsv`): 유의한 각 방법의 효과 부호를 그 taxon이 table에서 차지하는
   share의 log2 변화와 견준다. 예제에서 ANCOM-BC2는 Bacterium D가 더 높다고 하지만 그 share는 줄었다.
7. 결론(panel c, 아래): `high_confidence`는 다음이 모두 맞을 때만이다. 적어도 2개 방법에서 q < alpha이고 방향이
   하나이며, 그 방법들에서 bootstrap과 realization의 방향 안정도 >= 0.9, 유의성 안정도 >= 0.8이고,
   assignment confidence가 low가 아니며, abundance stability가 unstable이 아니고, `replicate_consistency`가 참이며,
   `unique_zero_in_group`이 참이 아니고, `--struc-zero`가 있을 때 검정한 group에 ANCOM-BC2 structural zero(한
   group의 모든 sample에서 0인 경우)가 없다. 어느 방법도 q < alpha가 아니면 `not_significant`이고, 그 밖에는
   `exploratory`다. unit 검정과 share 점검은 이 규칙에 들어가지 않는다.

예제 table은 `unclassified_meta.robustness`와 대조했다: `concordance_table`(taxon 다섯 개의 n과 class가 같다),
`unit_exact_test_detail`(0.25, 최솟값 0.25), `replicate_rows`(안정도와 driver가 같다). script는 package를 import하지
않는다.

#### 코드 위치

- `src/unclassified_meta/robustness.py`: `prevalence_filter`, `classify_concordance`, `concordance_table`,
  `resample_stability`, `replicate_rows`, `zero_group_after_leaving_out`, `unit_exact_test_detail`, `unit_level`,
  `share_check`, `conclude`, `CONCLUSION_RULE`, `preferred_wording`, `add_arguments_robustness`
- `src/unclassified_meta/da.py`: `check_formula`
- `src/unclassified_meta/r/ancombc2.R`, `aldex2.R`, `linda.R`, `maaslin3.R`
- `docs/DESIGN_robustness.md`, 3절; README.md, "MaAsLin 3 (fourth method)"

#### 한계

- 이 slide를 위해 어떤 방법도 돌리지 않았다. 효과와 q 값은 class 다섯 개를 보이도록 고른 예제 입력이다.
- leave-one-out table은 ANCOM-BC2만 보인다. 실제 table에는 방법, taxon, 뺀 unit마다 한 행이 있으며, 0만 남는
  group의 특수한 경우(`loo_zero_group`), 검정할 수 없는 fit, 실패한 fit은 그리지 않았다.
- share 점검은 조건별 평균을 쓴다. `--unit`이 있고 unit이 짝지어져 있으면 code는 unit별 log2 변화의 중앙값을 쓴다.
- 그리지 않은 것: bootstrap과 realization fit 자체, `--rarefy-depth`, `--feature-subset`, `da-resolutions`,
  효과의 Spearman 순위 상관, `mde_80`, MaAsLin 3 prevalence model, `--maaslin3-in-conclusion`.
  MaAsLin 3 1.5.8은 핵심 세 방법과 같은 R 환경에 설치하며, `--methods`에 이름을 적을 때만 돈다.
- `--taxa-table`을 쓰고 bootstrap table이 없으면 아무것도 `high_confidence`에 이르지 못한다(bootstrap 안정도를
  평가하지 않음).
- 방법들 사이의 일치는 독립적인 검증이 아니다. 방법들은 read, sample, model을 함께 쓴다.

파일: [`figures/alg18_robustness/`](../figures/alg18_robustness) (입력 data, script, PNG, PDF, SVG).
