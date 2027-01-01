# imputation table에 걸친 differential abundance: ANCOM-BC2와 Rubin 규칙

**그림 설명.** 예제 fit(table 하나에 model을 맞춘 결과)에 `da --imputations`를 적용한다. `da`는 differential abundance(group 사이의 풍부도 차이 검정)를 하는 command다. (a) ANCOM-BC2를 EM(여러
후보에 맞는 read를 추정 비율로 나누는 반복 계산) 기대 table과 M개의 imputation(애매한 read를 한 후보에 넣어 만든
정수 table 하나) table 각각에 돌린다. pooling(여러 fit의 결과를 하나로 합치는 일)에는 imputation fit M개만 들어간다.
(b) taxon(분류군) 하나를 M = 3개 fit에 걸쳐 합친다: 평균 추정값, within 분산과 between 분산, 전체 분산,
lambda(`fmi`), Barnard-Rubin 자유도, 양측 p. plot은 각 fit과 합친 추정값을 표준오차와 함께 보인다. (c) taxon 다섯
개의 `mi_results.tsv`와 BH로 보정한 q, 그리고 `mi_structural_zeros.tsv`: structural zero(한 group의 모든 sample에서
0인 경우)는 taxon마다 fit에 걸쳐 세기만 하고 결코 합치지 않는다.

## 단계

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

## 코드 위치

- `src/unclassified_meta/da.py`: `check_formula`, `run_ancombc2`, `imputation_inputs`, `_fit_imputations`, `_untestable`,
  `combine_imputations`, `p_adjust`, `combine_structural_zeros`
- `src/unclassified_meta/em.py`: `rubin`, `df_from_p`, `two_sided_p`
- `src/unclassified_meta/r/ancombc2.R`: fit(`pseudo_sens = TRUE`, `struc_zero`, `neg_lb`), `structural_zeros.tsv`
- `src/unclassified_meta/cli.py`: `da`의 옵션과 기본값
- `docs/MI_POOLING_AUDIT.md`; README.md, "Reads that fit several taxa: EM and multiple imputation"

## 한계

- 이 slide를 위해 ANCOM-BC2 fit을 돌리지 않았다. fit별 LFC, SE, W, p는 예제 입력이다.
- 그리지 않은 것: `diff_robust_<term>`(합친 판정과, fit의 절반 이상에서 ANCOM-BC2 자신의 `diff_robust`),
  `n_fits`, `n_untestable`, status `untestable`과 `not_estimated`, `--rand-formula`, `--neg-lb`,
  `--reference-level`, batch R worker.
- M = 3은 손으로 따라 읽기 위한 것이다. README는 imputation 10개를, `fmi`가 0.3을 넘으면 20개 이상을 권한다.
