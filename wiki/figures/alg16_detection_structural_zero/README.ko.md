# EM count에서의 0: 존재와 structural zero를 뒷받침하는 근거

**그림 설명.** healthy sample 셋과 diseased sample 셋에 있는 예제 taxon(분류군) 하나에 `detection`을 적용한다.
(a) sample별 근거: LCA(가장 낮은 공통 조상) read, unique read(후보가 이 taxon 하나뿐인 read), EM(여러 후보에 맞는
read를 추정 비율로 나누는 반복 계산) 기대 count, imputation(애매한 read를 한 후보에 넣어 만든 정수 table 하나) 네
개에 걸친 평균과 0이 아닌 비율, 그리고 bleed floor(다른 library에서 넘어온 read로 설명되는 상한)와 그 flag(판정
표시)다. plot은 세 가지 count 출처를 sample별로 보인다. healthy sample에는 unique read가 없지만 EM은 그 가운데 둘에
공유 read의 일부를 준다. (b) group별 요약: 출처마다 count != 0인 sample, read 수, 그리고 그 group의 모든 sample이
0인지를 보인다. (c) 뒤따르는 검정이 하는 일: structural zero(한 group의 모든 sample에서 0인 경우)는 ANCOM-BC2가
받은 table에 자기 규칙을 적용한 것이며, EM 값은 쓰인 그대로 남는다.

## 단계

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

## 코드 위치

- `src/unclassified_meta/detection.py`: `load_em`, `load_lca`, `load_bleed`, `_lca_unassessed_mask`(NA 행),
  `detection_tables`, `_classify`, `interpretation`, `run`
- `src/unclassified_meta/manifest.py`: `sealed_bytes`(봉인된 입력은 각각 한 번 읽어 sha256과 대조한다)
- `src/unclassified_meta/r/ancombc2.R`: `struc_zero`, `neg_lb`, `structural_zeros.tsv`(존재는 count != 0)
- `src/unclassified_meta/da.py`: `combine_structural_zeros`, `combine_imputations`
- `src/unclassified_meta/robustness.py`: `group_unique_support`, `conclude`(조건 6)
- Reference.md, "Zeros with EM counts: `detection`"

## 한계

- taxon 하나뿐이다. `detection_summary.tsv`(feature당 한 행, `struc_zero_levels_<source>`)는 table로 그리지 않았다.
- 예제의 bleed floor 값은 계산한 것이 아니라 입력으로 준 것이다(`alg15_bleed_floor` 참조).
- panel c는 code 경로에서 따라 나오는 바를 적은 것이다. 예제 taxon에 ANCOM-BC2 fit을 돌리지는 않았다. ANCOM-BC2가
  표시한 taxon이 그 fit의 결과 table에서 빠진다는 점은 `r/ancombc2.R`과 README에서 가져왔다.
- `--neg-lb`(ANCOM-BC2의 민감도 분석)와 `--feature`는 보이지 않았다.
- LCA나 unique read에서의 structural zero는 read 근거이지, 생물학적으로 없다는 증명이 아니다.
