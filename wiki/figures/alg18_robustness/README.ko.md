# differential abundance 판정은 다른 방법과 다른 sample에서도 유지되는가?

**그림 설명.** 예제 결과에 `da-robustness`를 적용한다. differential abundance(group 사이의 풍부도 차이 검정) 판정이 얼마나 견고한지 보는 command다. (a) prevalence filter(일정 비율 이상의 sample에 있는 taxon만
남기는 일)를 한 번 건 뒤, 같은 sample, formula, 기준 level로 ANCOM-BC2, ALDEx2, LinDA(선택으로 MaAsLin 3)를 돌린다.
(b) taxon(분류군) 다섯 개의 primary fit(table 하나에 model을 맞춘 결과)을 dot matrix로 그린다. 효과의 부호는 위 또는
아래 방향 삼각형으로, q < 0.05이면 속을 채운다. 옆에는 유의한 방법의 수와 concordance(방법들 사이의 일치) class를
적는다. 세 방법이 모두 동의하는 판정은 "Robust across three complementary differential abundance frameworks"로
보고한다. (c) 따로 열로 보고하는 반복 점검: unit(같은 개체에서 나온 sample 묶음) 하나 빼기, unit에 걸친 exact
sign-flip 검정, share(table 합계에서 차지하는 비율) 점검, 그리고 `conclusion` 뒤의 규칙이다.

## 단계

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

## 코드 위치

- `src/unclassified_meta/robustness.py`: `prevalence_filter`, `classify_concordance`, `concordance_table`,
  `resample_stability`, `replicate_rows`, `zero_group_after_leaving_out`, `unit_exact_test_detail`, `unit_level`,
  `share_check`, `conclude`, `CONCLUSION_RULE`, `preferred_wording`, `add_arguments_robustness`
- `src/unclassified_meta/da.py`: `check_formula`
- `src/unclassified_meta/r/ancombc2.R`, `aldex2.R`, `linda.R`, `maaslin3.R`
- `docs/DESIGN_robustness.md`, 3절; README.md, "MaAsLin 3 (fourth method)"

## 한계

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
