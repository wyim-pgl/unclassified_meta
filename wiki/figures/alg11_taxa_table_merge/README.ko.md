# read별 classifier 줄과 panel feature로 만드는 count table 하나

**그림 설명.** (a) index(classifier가 쓰는 reference 색인)의 taxonomy(분류 체계; 과 F, 속 G, 종 A와 B, 균주 A1)와 한
sample의 read 아홉 개다. read마다 받아들인 taxa(분류군)와 `--assign lca`, `--assign em`에서의 결과를 함께 적었다.
(b) rank(종, 속 같은 분류 단계) S의 count table과 ledger(table의 행에 세지 않은 read를 결과별로 적는 장부)를 두 규칙으로 나란히 보인다.
LCA(가장 낮은 공통 조상)는 A와 B에 모두 맞는 read 두 개를 rank보다 위인 속으로 보내고, EM(여러 후보에 맞는 read를
추정 비율로 나누는 반복 계산)은 0.75 : 0.25로 나눈다. (c) `--merge-panel`과 `--panel-taxonomy`: classifier(read를
분류군에 배정하는 프로그램)가 남긴 read 세 개를 panel(정량 대상 서열과 decoy를 모은 reference)에서 셌다.
feature(panel에서 한 생물로 세는 단위) P1(taxID(NCBI 분류군 번호) A1)은 A 행에 더해지고, P2는 제 행을 지키며,
맞는 자리가 없는 read는 `panel_rest`가 된다. reconciliation(양쪽 read 수를 맞춰 보는 확인)의 합은 read 아홉 개다.

## 단계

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

## 코드 위치

- `src/unclassified_meta/extract.py`: `centrifuge_reads`, `centrifuge_read_hits` (read 하나와 받아들인 줄의 정의)
- `src/unclassified_meta/taxa.py`: `build_table_from_per_read` (LCA, EM class, ledger), `Taxonomy.lca`,
  `collapse_plan`, `apply_collapse`, `merge_with_panel`, `check_merge_mode`, `LEDGER_COLS`
- `src/unclassified_meta/em.py`: `expected_counts`
- `src/unclassified_meta/cli.py`: `taxa-table` 옵션
- README: "Adding the classifier's taxa: `taxa-table`", "Reads that fit several taxa: EM and multiple imputation"

## 한계

- 예제의 EM은 script 안의 단순한 EM 반복이다. pipeline(여러 단계를 이은 처리 흐름)은 laminar(class끼리 겹치지
  않거나 한쪽이 다른 쪽에 들어 있는) group은 닫힌 식으로 풀고, 나머지 group은 멈춤 조건을 보증하는 SQUAREM으로 푼다.
  둘 다 최대가능도 count를 준다. 예제 count(A 4.5, B 1.5)는 이 worktree의 `em.expected_counts`와 맞춰 확인했다.
- 그리지 않은 것: EM 후보로서의 `--drop-lineage`, rank보다 위인 taxa, taxonomy에 없는 taxID; `--imputations`;
  Kraken 형식 report 입력; 모든 read에서 센 panel(`--panel-lineage`, reconciliation 없음);
  `--merge-mode joint-em`(slide alg12); `collapsed.tsv`의 상태 `above_rank`, `dropped_lineage`,
  `not_in_taxonomy`.
- 예제의 panel 쪽은 기본값 `panel-quant --ambiguous ledger`(정수 read)를 쓴다.
- feature ID는 A, B로 보였다. 실제 ID는 `namespace|taxID|rank`다.
