# 한 생물, 한 feature: panel feature마다 taxID 하나

**그림 설명.** (a) command 세 개(또는 `--centrifuger-db`로 하나), index(classifier가 쓰는 reference 색인)의
taxonomy(분류 체계), 그리고 panel(정량 대상 서열과 decoy를 모은 reference) feature(panel에서 한 생물로 세는 단위)
네 개의 target 서열 여덟 개다. 서열마다 받아들인 taxID(NCBI 분류군 번호), hit length(read에서 reference와 맞은 길이),
그 결과인 taxon(분류군)을 적었다. (b) feature마다 서열 길이로 적용하는 규칙 세 개, feature P2에서 각 taxon의
support(그 taxon이 차지하는 분류된 길이의 비율), 그 결과인 `panel_taxonomy.tsv` 행이다. `--min-cover 0.25`가 무엇을
바꾸는지는 주석에 보였다. (c) rank(종, 속 같은 분류 단계) S에서 merge가 각 feature를 어떻게 다루는지
(`collapsed.tsv` 상태), 그리고 link가 없을 때와 있을 때 한 sample의 read 수다. P1은 A 행에 합쳐지고
(40 + 12 = 52) 나머지 feature는 제 행을 지킨다.

## 단계

1. `panel-taxonomy --panel PANEL --write-fasta OUT.fa`가 target 서열을 쓴다(decoy(대상이 아닌 read를 받아 내는 서열)
   제외). 서열 이름에는 panel generation이 붙는다.
2. read에 쓴 index와 `-k`로 그 서열을 분류한다(`centrifuger -x INDEX -k 5 -u OUT.fa`).
3. `panel-taxonomy --panel PANEL --classified FILE --nodes --names -o DIR`이 table을 만든다. command 하나로 셋을 다
   한다: `--centrifuger-db PREFIX`(`-k` 기본값 5, `--hitk-factor` 기본값 40).
4. 서열별: score >= `--min-score`이고 hit length >= `--min-hitlen`인 taxID를 받아들인다(둘 다 기본값 0).
   `--min-hitlen auto`와 `--control-summary`를 함께 주면 두 threshold(기준값)를 뒤집은 control read(서열을 뒤집어 만든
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

## 코드 위치

- `src/unclassified_meta/panel_taxonomy.py`: `write_fasta`, `build` (서열별 taxon, `--min-cover`),
  `consensus` (규칙 세 개), `classify_and_build` (command 하나로 하는 mode)
- `src/unclassified_meta/taxa.py`: `read_panel_taxonomy`, `collapse_plan`, `apply_collapse`, `merge_with_panel`
- `src/unclassified_meta/extract.py`: `centrifuge_read_hits` (`longest_hit=True`)
- `src/unclassified_meta/cli.py`: `panel-taxonomy` 옵션; `src/unclassified_meta/control.py`:
  `resolve_cli_thresholds` (`--min-hitlen auto`)
- README: "One organism, one feature: `panel-taxonomy`"

## 한계

- support는 서열 길이(feature의 contig(read를 이어 붙여 만든 서열)와 reference의 bp)로 잰다. read나 fragment(read
  pair 하나 또는 single read 하나) 수로 재지 않는다.
- `--min-hitlen auto`가 `--control-summary`에서 threshold를 어떻게 고르는지는 여기에 그리지 않았다.
- `--min-cover` > 0일 때 score와 hit-length 열이 없는 classifier(read를 분류군에 배정하는 프로그램) 출력을 주면 모든
  서열이 unclassified로 남는다(비교할 hit length가 없다).
- 그리지 않은 것: 출력 열 `name`, `rank`, `mean_hit_cover`, `n_sequences`, `n_classified`; classifier 출력을 panel
  generation과 taxonomy 파일에 묶는 확인; merge에서의 상태 `dropped_lineage`와 `not_in_taxonomy`.
- (c)의 read 수는 예제를 위해 지어낸 것이다. consensus 결과는 이 worktree의 `panel_taxonomy.consensus`,
  `Taxonomy.lca`와 맞춰 확인했다.
