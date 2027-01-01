# 알 수 없는 한 생물의 contig를 하나의 bin으로 묶기

**그림 설명.** toy contig(read를 이어 붙여 만든 서열) 6개에 대한 `contig-bin`. (a) 입력: 길이, GC, reference hit,
sample 6개의 read 수. plot은 coverage(contig를 덮은 read의 양)를 log(1 + reads per kb)로 보여 준다. (b) contig 쌍의 증거:
GC 차이, tetranucleotide(TNF, 4-mer 빈도) cosine similarity, coverage의 Pearson 상관과 cosine similarity,
paired-end mate bridge(두 contig의 끝을 잇는 read pair). 연결 규칙과 complete-linkage(두 묶음의 모든 쌍이 조건을 만족해야
합치는 방식) 병합 단계도 함께 보여 준다. (c) 결과: c1, c2, c3이 `bin_0001`이 된다. c4와 c5는 서로 맞지만 c5에
reference hit이 있어, 이 쌍은 `split_diagnosis.tsv`에만 적힌다. c6은 sample에 걸쳐 c1과 같이 움직이지만 GC가 달라
혼자 남는다. 학습되는 model은 없다. 모든 threshold(기준값)는 고정된 옵션이다.

## 단계

1. `unclassified-meta contig-bin --run RUN -o OUT [--bam FILE]`은 seal(출력 폴더를 manifest로 봉인하는 일)된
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

## 코드 위치

- `src/unclassified_meta/contig_bins.py`: `_composition_features`, `_PairMetrics`, `_candidate_evidence_pairs`, `_pair_edge_evidence`,
  `_complete_linkage_bins`, `_extract_mate_bridges`, `_diagnose_splits`, `add_arguments`, `run_contig_bin`,
  `read_contig_bins`.
- `src/unclassified_meta/panel.py`: `define_features`(`contig_bins` 인자), `run`(`--contig-bins`).
- `src/unclassified_meta/cli.py`: `contig-bin`, `panel-build --contig-bins`.

## 한계

- TNF similarity와 mate-bridge 수는 `input/pairs.tsv`에 준 toy 값이다. slide는 이 값을 서열이나 alignment(read를
  서열에 맞춘 자리)에서 계산하지 않는다. coverage 통계, 연결, 병합, split 쌍은 script가 `input/`에서 계산한다.
- toy bin과 split 행은 이 worktree의 `contig_bins._PairMetrics`,
  `_complete_linkage_bins`, `_diagnose_splits`와 대조했다(같은 bin c1, c2, c3. 같은
  `anchored_vs_unmatched` 쌍 c4, c5).
- 쌍 점수(0.5 TNF + 0.5 r, mate bridge 하나당 0.05씩 20개까지 더함)는 숫자로만 보여 준다.
- 이전 제안은 학습 기반 binner(VAMB, SemiBin2 종류)를 이름으로 들었다. 구현된 command는 학습 model을 쓰지 않는다.
- `lumped_incompatible`과 `multi_reference_hit` 행은 예시에 없다.
