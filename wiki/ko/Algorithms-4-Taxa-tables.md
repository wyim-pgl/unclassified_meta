[알고리즘](Algorithms.md) / Stage 4: taxa table, joint EM, effective abundance, panel taxonomy

classifier 쪽 read와 panel 쪽 read가 rank별 table 하나로 모이는 과정.

* [read별 classifier 줄과 panel feature로 만드는 count table 하나](#read별-classifier-줄과-panel-feature로-만드는-count-table-하나)
* [Joint EM: 한 taxon의 classifier read와 panel read를 한 번에 맞추기](#joint-em-한-taxon의-classifier-read와-panel-read를-한-번에-맞추기)
* [Effective abundance: read count를 read가 나올 수 있는 길이로 나누기](#effective-abundance-read-count를-read가-나올-수-있는-길이로-나누기)
* [한 생물, 한 feature: panel feature마다 taxID 하나](#한-생물-한-feature-panel-feature마다-taxid-하나)

## read별 classifier 줄과 panel feature로 만드는 count table 하나

![read별 classifier 줄과 panel feature로 만드는 count table 하나](../figures/alg11_taxa_table_merge/alg11_taxa_table_merge.png)

(a) index(classifier가 쓰는 reference 색인)의 taxonomy(분류 체계; 과 F, 속 G, 종 A와 B, 균주 A1)와 한 sample의 read 아홉 개다. read마다 받아들인 taxa(분류군)와 `--assign lca`, `--assign em`에서의 결과를 함께 적었다. (b) rank(종, 속 같은 분류 단계) S의 count table과 ledger(table의 행에 세지 않은 read를 결과별로 적는 장부)를 두 규칙으로 나란히 보인다. LCA(가장 낮은 공통 조상)는 A와 B에 모두 맞는 read 두 개를 rank보다 위인 속으로 보내고, EM(여러 후보에 맞는 read를 추정 비율로 나누는 반복 계산)은 0.75 : 0.25로 나눈다. (c) `--merge-panel`과 `--panel-taxonomy`: classifier(read를 분류군에 배정하는 프로그램)가 남긴 read 세 개를 panel(정량 대상 서열과 decoy를 모은 reference)에서 셌다. feature(panel에서 한 생물로 세는 단위) P1(taxID(NCBI 분류군 번호) A1)은 A 행에 더해지고, P2는 제 행을 지키며, 맞는 자리가 없는 read는 `panel_rest`가 된다. reconciliation(양쪽 read 수를 맞춰 보는 확인)의 합은 read 아홉 개다.

#### 단계

1. sample마다 read별 파일을 읽는다(`taxa-table --per-read --nodes --names --taxonomy-name`). read ID가 같은 연속된
   줄은 read 하나다.
2. score >= `--min-score`이고 hit length(read에서 reference와 맞은 길이) >= `--min-hitlen`인 줄을 받아들인다(둘 다
   기본값 0, 예제는 49와 22). 받아들인 줄이 없는 read는 `below_threshold`(줄은 있었다) 또는 `unclassified`(줄이
   없었다)다. 같은 threshold(기준값)로 `extract`가 쓰는 read가 바로 이들이다(r7, r8, r9).
3. `--assign lca`(기본값): 받아들인 taxon이 하나면 그 taxon으로 세고, 여럿이면 그들의 가장 낮은 공통 조상으로 센다.
   그 taxon을 `--rank`(기본값 S)까지 따라 올라간다. 균주 A1은 종 A로 센다(r2, r6). rank보다 위인 조상은
   `unresolved_above_rank`이고 table에 들어가지 않는다(r4, r5: 속 G).
4. `--assign em`: 받아들인 taxon을 먼저 rank까지 따라 올라간다. 후보 집합이 같은 read가 class 하나를 이룬다
   ({A}: 3, {B}: 1, {A, B}: 2). 최대가능도 비율(0.75, 0.25)이 공유 class를 나눈다: A = 3 + 2 x 0.75 = 4.5,
   B = 1 + 2 x 0.25 = 1.5. 이때 table에는 기대 read 수가 들어간다(소수 여섯 자리).
5. ledger에는 read마다 결과가 하나 있다: `kept_at_rank`, `unresolved_above_rank`, `dropped_lineages`
   (`--drop-lineage`), `below_threshold`, `unclassified`(그리고 `rounding_residual`). 이들의 합은
   `input_fragments`다.
6. `--merge-panel QUANT/counts.tsv`(merge mode `posthoc`, 기본값)가 panel feature를 덧붙인다. `--panel-taxonomy`가
   있으면 taxID가 rank이거나 그 아래인 feature는 그 taxon의 행에 더해진다(P1은 A로). taxID가 없는 feature는 행으로
   남는다(P2). `merged/collapsed.tsv`에는 모든 feature와 그 상태가 적힌다.
7. `merged/reconciliation.tsv`: panel을 unclassified read(classifier가 배정하지 못한 read)에서 셌을 때는
   `classified_kept_at_rank` + `classified_dropped_lineages` + `classified_unresolved_above_rank`
   (+ `classified_rounding_residual`) + `panel_features` + `panel_rest`가 `total_input_reads`와 같아야 한다.
   같지 않으면 merge가 멈춘다.

#### 코드 위치

- `src/unclassified_meta/extract.py`: `centrifuge_reads`, `centrifuge_read_hits` (read 하나와 받아들인 줄의 정의)
- `src/unclassified_meta/taxa.py`: `build_table_from_per_read` (LCA, EM class, ledger), `Taxonomy.lca`,
  `collapse_plan`, `apply_collapse`, `merge_with_panel`, `check_merge_mode`, `LEDGER_COLS`
- `src/unclassified_meta/em.py`: `expected_counts`
- `src/unclassified_meta/cli.py`: `taxa-table` 옵션
- README: "Adding the classifier's taxa: `taxa-table`", "Reads that fit several taxa: EM and multiple imputation"

#### 한계

- 예제의 EM은 script 안의 단순한 EM 반복이다. pipeline(여러 단계를 이은 처리 흐름)은 laminar(class끼리 겹치지
  않거나 한쪽이 다른 쪽에 들어 있는) group은 닫힌 식으로 풀고, 나머지 group은 멈춤 조건을 보증하는 SQUAREM으로 푼다.
  둘 다 최대가능도 count를 준다. 예제 count(A 4.5, B 1.5)는 이 worktree의 `em.expected_counts`와 맞춰 확인했다.
- 그리지 않은 것: EM 후보로서의 `--drop-lineage`, rank보다 위인 taxa, taxonomy에 없는 taxID; `--imputations`;
  Kraken 형식 report 입력; 모든 read에서 센 panel(`--panel-lineage`, reconciliation 없음);
  `--merge-mode joint-em`(slide alg12); `collapsed.tsv`의 상태 `above_rank`, `dropped_lineage`,
  `not_in_taxonomy`.
- 예제의 panel 쪽은 기본값 `panel-quant --ambiguous ledger`(정수 read)를 쓴다.
- feature ID는 A, B로 보였다. 실제 ID는 `namespace|taxID|rank`다.

파일: [`figures/alg11_taxa_table_merge/`](../figures/alg11_taxa_table_merge) (입력 data, script, PNG, PDF, SVG).

## Joint EM: 한 taxon의 classifier read와 panel read를 한 번에 맞추기

![Joint EM: 한 taxon의 classifier read와 panel read를 한 번에 맞추기](../figures/alg12_joint_em/alg12_joint_em.png)

(a) 봉인된 두 class table에서 온 한 sample의 read class다. classifier 쪽(`taxa-table --per-read --assign em`)과 panel 쪽 (`panel-quant --ambiguous em`)이 있고, 각 class가 joint fit(양쪽 class를 합쳐 한 번에 하는 EM 계산)에서 어떤 class가 되는지 적었다. `--panel-taxonomy`가 P1과 P2를 taxa A와 B에 놓았다. P3은 taxID가 없다. decoy(대상이 아닌 read를 받아 내는 서열)는 후보로 남는다. (b) taxon A를 세는 두 방법이다. `posthoc`은 양쪽을 따로 맞춘 뒤 행을 더하고(16 + 4 = 20), `joint-em`은 후보가 같은 class를 합쳐 한 번 맞춘다 (9 + 22 x 0.643 = 23.14). (c) 두 mode의 merge된 count와 그 막대 그림(P3은 두 mode에서 같다), 그리고 `collapsed.tsv`에 적히는 feature별 panel read 수다.

#### 단계

1. 코드가 확인하는 전제 조건: taxa table은 `--per-read --assign em`으로 만들었고, panel은 unclassified
   read에서 `panel-quant --ambiguous em`으로 셌으며(`reads_scope` =
   `unclassified`), 둘 다 같은 EM engine(EM을 계산하는
   구현(Python 또는 Rust))을 썼다. 아니면 `--merge-mode joint-em`은 거부된다. 기본값은 `--merge-mode posthoc`이다.
2. panel 후보를 모두 taxa의 token(EM에서 후보 하나를 가리키는 이름) 공간으로 옮긴다. collapse plan에서 상태가
   `collapsed`인 feature는 rank에서의 제 taxon이 된다
   (P1 -> A, P2 -> B). 그 밖의 feature는 `#panel|<feature>`가 된다. decoy는 `#panel_decoy|<decoy>`가 된다.
   맞는 자리가 없는 fragment(read pair 하나 또는 single read 하나)는 fit에 들어가지 않는다. classifier 쪽 token
   (`#dropped|`, `#unresolved|`, `#not_in_taxonomy|`)은 그대로 둔다.
3. 옮긴 뒤 후보가 같은 class를 양쪽에 걸쳐 합친다({A}: 8 + 1, {B}: 2 + 3, {A, B}: 10 + 12).
4. 합친 class에 EM 하나(`em.expected_counts`)를 맞춘다. 여기서는 A : B = 9 : 5이므로 A가 공유 read 22개 가운데
   0.643을 가져간다.
5. token을 행으로 바꾼다. taxa와 `#panel|` feature는 쓰인다. decoy와 classifier 쪽 `#` token은 read를 두고
   경쟁하지만 행을 받지 않는다.
6. `--imputations M`이 있으면 정수 table M개를 joint fit에서 뽑는다(자체 난수 흐름). 양쪽의 것을 가져오지 않는다.
7. `reconciliation.tsv`는 joint 비율에서 쪽마다 E-step을 한 번 해서 채운다. 그래서 classified + panel read의 합은
   여전히 sample의 read 수와 같다(여기서는 20 + 25).
8. `--panel-taxonomy`가 있으면 `collapsed.tsv`에는 모든 panel feature와, joint 비율로 나눈 그 feature의 panel read
   수가 적힌다. panel class 하나를 그 token들에 joint 비율로 나누고, 한 token을 함께 쓰는 feature끼리는
   `panel-quant` count로 나눈다(P1 = 1 + 12 x 0.643 = 8.71, P2 = 3 + 12 x 0.357 = 7.29, P3 = 4). `posthoc`에서는
   이 파일에 `panel-quant` count가 들어간다(P1 4, P2 12, P3 4).

#### 코드 위치

- `src/unclassified_meta/joint_em.py`: `panel_token_map`, `project_panel_candidate`, `build_joint_classes`,
  `fit_joint_sample`, `target_feature_id`, `joint_unique_counts`
- `src/unclassified_meta/taxa.py`: `merge_with_panel` (`is_joint` 갈래), `collapse_plan`, `_parse_taxa_class_df`,
  `_parse_panel_class_df`
- `src/unclassified_meta/cli.py`: `--merge-mode` (선택지 `posthoc`, `joint-em`)
- README: "Read partition, Joint Equivalence-Class EM (`--merge-mode joint-em`), and abundance branches"

#### 한계

- joint fit은 혼합 모형 하나다. 한 taxon은 classified read와 panel read에 대해 비율 하나를 가진다. panel read는
  classifier가 놓지 못한 read이므로 이것은 가정이다. slide는 이 가정을 적어 두었고, 어느 mode가 참값에 더 가까운지는
  말하지 않는다.
- 한쪽의 class만 가진 후보 group(P3)에서는 두 mode의 count가 같다. collapse된 feature가 없을 때도 같다
  (`--panel-taxonomy`가 없으면 공유되는 token이 없다). 공유 class가 양쪽에 read가 있는 후보와 만나는 곳에서 두 mode가
  달라진다.
- 예제의 fit은 단순한 EM 반복이다. 숫자(posthoc A 20, B 16; joint A 23.142857, B 12.857143, P3 4)는 이 worktree의
  `em.expected_counts`, `joint_em.fit_joint_sample`과 맞춰 확인했다. `collapsed.tsv` 값은 코드에서 읽은
  `merge_with_panel`을 따랐다. merge 자체를 봉인된 폴더로 돌려 보지는 않았다.
- Python engine은 모든 class의 read를 조건부 이항 추출로 뽑는다(`em._draw_assignments`). read가 16개 이하인 class를
  하나씩 뽑는 것은 native helper(Python이 불러 쓰는 별도 실행 파일)뿐이다. 그래서 같은 `--seed`라도 그 변경 전과는
  다른 imputation(애매한 read를 한 후보에 넣어 만든 정수 table 하나) table이 나온다. 분포는 같다.
- 그리지 않은 것: imputation 추출, merge된 행의
  `unique_counts.tsv`, 상태가 `above_rank`, `dropped_lineage`, `not_in_taxonomy`인 feature(`#panel|` token으로
  남는다), `--engine` 확인.

파일: [`figures/alg12_joint_em/`](../figures/alg12_joint_em) (입력 data, script, PNG, PDF, SVG).

## Effective abundance: read count를 read가 나올 수 있는 길이로 나누기

![Effective abundance: read count를 read가 나올 수 있는 길이로 나누기](../figures/alg13_effective_abundance/alg13_effective_abundance.png)

(a) 예제에서 각 행의 길이 L이 어디서 오는지 보인다. taxon 행 세 개는 `--size-table`과 `--seqid2taxid`에서 온다(서열은 assembly(한 genome을 이루는 서열 묶음)별로 더하고, 한 taxID의 assembly는 평균한다). panel feature 하나는 panel의 `features.tsv`에서 온다. 그 밖의 출처는 주석에 적었다. (b) 식 세 개와 계산 예 table이다. 한 sample의 네 행에 대해 effective length(read가 시작될 수 있는 길이), 1,000 bp당 read 수(RPK), genome copy의 비율을 보인다. (c) 각 행의 read 비율과 copy 비율의 막대 그림, 그리고 command가 쓰는 파일 세 개다. count table 자체는 읽기만 한다.

#### 단계

1. `effective-abundance --table DIR`은 `taxa-table`, `taxa-table/merged` 또는 `panel-quant` 폴더의 seal(출력 폴더를
   manifest로 봉인하는 일)을 확인하고, 거기서 `counts.tsv`, `features.tsv`, `collapsed.tsv`, `imputations/`를 읽는다.
2. taxon 행의 길이: `--size-table`(두 열: key, bp 단위 길이)에서 그 taxID의 항목이다. key가 같은 항목이 여럿이면
   `--taxid-agg`(`mean` 기본값, `median`, `max`, `sum`)로 합친다.
   `--seqid2taxid`가 있으면 key는 서열 ID다. 한 assembly의 서열을 더하고(세균: chromosome + plasmid), 그다음 한
   taxID의 assembly들을 `--taxid-agg`로 합친다(곰팡이: 두 genome의 평균). assembly는 파일의 셋째 열이고, 셋째 열이
   없으면 서열 ID 안의 `GCF_`/`GCA_` accession이다. 둘 다 없는 서열은 그 자체로 genome 하나로 센다(virus).
   `--nodes`가 있으면 항목이 없는 taxon은 그 아래 항목들의 `--taxid-agg`를 받는다.
3. panel feature의 길이: `total_length`(table의 `features.tsv` 또는 `--panel`의 것). 제 reference를 포함하는 class
   `same`의 feature는 reference 길이를 받는다.
4. collapse된 panel feature를 가진 taxon 행(`--panel`): reference 길이와 panel 길이 가운데 큰 쪽이다.
   `--panel`은 그 table을 만든 panel generation이어야 한다. 아니면 command가 멈춘다.
5. 주어진 파일로 정할 수 없는 길이(reference를 포함하지만 reference 길이가 없는 `same` feature; collapse된 feature가
   있는데 `--panel`이 없는 taxon 행)는 `length_source` `unassessed_undecomposable`과 함께 `NA`로 쓴다. 그 행의 RPK는
   `NA`이고, 그런 행에 read가 있는 sample은 abundance가 `NA`가 된다.
   길이가 전혀 없는 행이 있으면 command가 멈춘다. `--allow-fallback-median`이 있으면 그 행은 유한한 길이를 가진
   행들의 L 중앙값을 받는다(`length_source` = `fallback_median`).
6. `L_eff = max(L - l_frag + 1, 1)`, `--fragment-length`(기본값 250)를 쓴다. `--fragment-length 0`이면
   `max(L, 1)`이다.
7. `RPK = 1000 x c / L_eff`; relative abundance = `(c / L_eff) / sum over rows of (c / L_eff)`, sample별로 계산한다.
8. 출력, 마지막에 봉인한다: `effective_lengths.tsv`, `rpk_matrix.tsv`, `effective_abundance.tsv`. table에
   imputation이 있으면 `effective_abundance_uncertainty.tsv`
   (imputation table 전체의 평균, SD, 2.5 %와 97.5 % 분위수)도 쓴다.

#### 코드 위치

- `src/unclassified_meta/effective_abundance.py`: `run_effective_abundance`, `_load_reference_sizes`,
  `_parse_seqid2taxid`, `_aggregate_lengths`, `_load_panel_features`, `_verify_panel_matches_table`, `_compute_effective_lengths`,
  `_compute_rpk_and_abundance`, `_build_uncertainty_table`, `add_arguments`
- `src/unclassified_meta/manifest.py`: `sealed_bytes` (봉인된 입력을 모두 한 번 읽고, 기록된 sha256과 맞는지
  확인한다)
- README: "Read partition, Joint Equivalence-Class EM (`--merge-mode joint-em`), and abundance branches"

#### 한계

- 예제의 길이는 L_eff가 딱 떨어지도록 249로 끝난다. 실제 genome이 아니다.
- fragment보다 짧은 행은 L_eff = 1을 받으므로 RPK가 1000 x read 수가 된다.
  그런 행이 비율을 지배하기도 한다. slide는 규칙만 적고 그런 행을 보이지는 않는다.
- collapse된 panel feature를 가진 taxon 행의 규칙은 slide에서 줄여 적었다. 코드에서 panel 부분은, reference 길이를
  알 때는 collapse된 feature 가운데 class가 `same`이나 `reference`가 아닌 것들의 길이 합이다. 모를 때는 그 합,
  panel 안의 reference 서열, `same` feature(그 reference 길이를 `--taxid-agg`로 합친 값) 가운데 가장 큰 값이다.
- assembly 정보가 없으면 한 taxID의 서열 하나하나를 별개의 genome으로 다루고, 기본값 `mean`이 이들을 평균한다.
  chromosome과 그 plasmid는 같은 assembly에 있을 때만 더해진다.
- 그리지 않은 것: 길이가 `NA`인 행, uncertainty table, 기본값이 아닌 `--taxid-agg` 선택지, 숫자로 보인 `--nodes` roll-up.
- 예제의 길이(4,000,249 / 30,000,249 / 6,249)는 `input/`의 파일로 `_load_reference_sizes`와 맞춰 확인했다. 예제의
  값(L_eff, RPK 1.0 / 0.2 / 50 / 50, 비율 0.0099 / 0.0020 / 0.4941 / 0.4941)은 이 worktree의
  `_compute_effective_lengths`, `_compute_rpk_and_abundance`와 맞춰 확인했다.

파일: [`figures/alg13_effective_abundance/`](../figures/alg13_effective_abundance) (입력 data, script, PNG, PDF, SVG).

## 한 생물, 한 feature: panel feature마다 taxID 하나

![한 생물, 한 feature: panel feature마다 taxID 하나](../figures/alg14_panel_taxonomy/alg14_panel_taxonomy.png)

(a) command 세 개(또는 `--centrifuger-db`로 하나), index의 taxonomy(분류 체계), 그리고 panel feature 네 개의 target 서열 여덟 개다. 서열마다 받아들인 taxID, hit length, 그 결과인 taxon을 적었다. (b) feature마다 서열 길이로 적용하는 규칙 세 개, feature P2에서 각 taxon의 support(그 taxon이 차지하는 분류된 길이의 비율), 그 결과인 `panel_taxonomy.tsv` 행이다. `--min-cover 0.25`가 무엇을 바꾸는지는 주석에 보였다. (c) rank S에서 merge가 각 feature를 어떻게 다루는지 (`collapsed.tsv` 상태), 그리고 link가 없을 때와 있을 때 한 sample의 read 수다. P1은 A 행에 합쳐지고 (40 + 12 = 52) 나머지 feature는 제 행을 지킨다.

#### 단계

1. `panel-taxonomy --panel PANEL --write-fasta OUT.fa`가 target 서열을 쓴다(decoy
   제외). 서열 이름에는 panel generation이 붙는다.
2. read에 쓴 index와 `-k`로 그 서열을 분류한다(`centrifuger -x INDEX -k 5 -u OUT.fa`).
3. `panel-taxonomy --panel PANEL --classified FILE --nodes --names -o DIR`이 table을 만든다. command 하나로 셋을 다
   한다: `--centrifuger-db PREFIX`(`-k` 기본값 5, `--hitk-factor` 기본값 40).
4. 서열별: score >= `--min-score`이고 hit length >= `--min-hitlen`인 taxID를 받아들인다(둘 다 기본값 0).
   `--min-hitlen auto`와 `--control-summary`를 함께 주면 두 threshold를 뒤집은 control read(서열을 뒤집어 만든
   대조 read)에서 가져온다(`--auto-target-pct`, `--auto-target-fdr-pct`, 각각 기본값 1.0; 준 `--min-score`는
   그대로 둔다). `--min-cover` > 0(기본값 0)이면 taxID는 가장 긴 hit length / 서열 길이 >= `--min-cover`도 채워야
   한다. taxID가 하나면 그대로 쓴다. 여럿이면 그들의 가장 낮은 공통 조상을 쓴다(c2: A와 A1 -> A).
5. feature별: classified fraction = 분류된 서열의 길이 / 그 feature의 모든 서열의 길이. `--min-classified`
   (기본값 0.5)보다 작으면 feature는 taxID를 받지 못한다. 상태는 `insufficient`(P3, 0.38)이고, 분류된 것이 전혀
   없으면 `unclassified`다(P4).
6. 한 taxon의 support = 그 taxon이거나 그 아래인 분류된 서열의 길이 / 분류된 길이. feature는 support >=
   `--min-support`(기본값 0.8; 0.5보다 커야 한다)인 가장 깊은 taxon을 받는다. P1: A (1.00). P2: A 0.60과 B 0.40은
   못 미치고 속 G 1.00이 채운다.
7. `taxa-table --merge-panel --panel-taxonomy`(`--per-read`, `--nodes`, `--names`와 unclassified read(classifier가
   배정하지 못한 read)에서 센 panel이 필요하다): taxID가 `--rank`이거나 그 아래 -> `collapsed`, feature의 read가 그
   taxon의 행에 더해진다. rank보다 위 -> `above_rank`. 없음 -> `no_taxid`. 버린 계통 안 -> `dropped_lineage`.
   모르는 taxID -> `not_in_taxonomy`. `collapsed` feature만 제 행을 떠난다.

#### 코드 위치

- `src/unclassified_meta/panel_taxonomy.py`: `write_fasta`, `build` (서열별 taxon, `--min-cover`),
  `consensus` (규칙 세 개), `classify_and_build` (command 하나로 하는 mode)
- `src/unclassified_meta/taxa.py`: `read_panel_taxonomy`, `collapse_plan`, `apply_collapse`, `merge_with_panel`
- `src/unclassified_meta/extract.py`: `centrifuge_read_hits` (`longest_hit=True`)
- `src/unclassified_meta/cli.py`: `panel-taxonomy` 옵션; `src/unclassified_meta/control.py`:
  `resolve_cli_thresholds` (`--min-hitlen auto`)
- README: "One organism, one feature: `panel-taxonomy`"

#### 한계

- support는 서열 길이(feature의 contig(read를 이어 붙여 만든 서열)와 reference의 bp)로 잰다. read나 fragment(read
  pair 하나 또는 single read 하나) 수로 재지 않는다.
- `--min-hitlen auto`가 `--control-summary`에서 threshold를 어떻게 고르는지는 여기에 그리지 않았다.
- `--min-cover` > 0일 때 score와 hit-length 열이 없는 classifier 출력을 주면 모든
  서열이 unclassified로 남는다(비교할 hit length가 없다).
- 그리지 않은 것: 출력 열 `name`, `rank`, `mean_hit_cover`, `n_sequences`, `n_classified`; classifier 출력을 panel
  generation과 taxonomy 파일에 묶는 확인; merge에서의 상태 `dropped_lineage`와 `not_in_taxonomy`.
- (c)의 read 수는 예제를 위해 지어낸 것이다. consensus 결과는 이 worktree의 `panel_taxonomy.consensus`,
  `Taxonomy.lca`와 맞춰 확인했다.

파일: [`figures/alg14_panel_taxonomy/`](../figures/alg14_panel_taxonomy) (입력 data, script, PNG, PDF, SVG).
