# panel-build: contig는 feature가 되고, 나머지는 모두 decoy가 된다

**그림 설명.** `panel-build`가 끝난 `run`의 contig(read를 이어 붙여 만든 서열)로 정량용 panel(정량 대상 서열과
decoy를 모은 reference)을 만드는 과정이다. **a**, 예시 contig 일곱 개와 각 contig의 category, 분류한 method, 가장
가까운 reference, 그 hit의 identity(서열 일치율), 합친 read-back fragment(read pair 하나 또는 single read 하나) 수.
**b**, feature(panel에서 한 생물로 세는 단위): 가장 가까운 reference가 같은 contig가 bin(같은 생물에서 온 것으로 묶은
contig 집합) 하나를 이룬다. fragment로 가중한 nucleotide identity가 class `same`과 `like`를 가른다. protein에만
hit가 있으면 `protein_like`가 된다. hit가 없는 contig는 cluster(서열이 비슷한 contig 묶음)로 묶는다. `like` bin의
reference genome은 따로 feature 하나가 된다. **c**, `panel.fa`의 모든 서열과, `seq2feature.tsv`가 그 서열에 대해
기록하는 feature 또는 decoy(대상이 아닌 read를 받아 내는 서열) class.

## 단계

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

## 코드 위치

- `src/unclassified_meta/panel.py`: `define_features`, `_bin_row` (bin, 가중 identity, class, label)
- `src/unclassified_meta/panel.py`: `cluster_unmatched`, `single_linkage` (hit가 없는 contig)
- `src/unclassified_meta/panel.py`: `build_panel` (reference genome, decoy, `seq2feature.tsv`, provenance)
- `src/unclassified_meta/panel.py`: `refs_namespaces` (namespace 문자열), `verify_panel` (seal(출력 폴더를
  manifest로 봉인하는 일) 확인)
- `src/unclassified_meta/cli.py`: `panel-build`의 옵션과 기본값

## 한계

- contig, accession, namespace 문자열(`refseq_viral_r230`, `refseq_viral_protein_r230`)은 예시용으로 지어낸
  것이다. 실제 namespace에는 run이 기록한 release가 들어간다.
- 그리지 않은 것: `--strain-clusters`(strain cluster마다 feature 하나, `parent_feature`), `--contig-bins`,
  `--extra-targets`, Kraken2/Centrifuger contig bin, `mixed_identity`, `short_contigs_only`,
  `circular_candidate` 열, 그리고 reference를 `references.used.json`과 대조하는 확인.
- script는 package를 import하지 않고 예시 table에서 `define_features`를 따라 계산한다. feature id, label, 가중
  identity를 `panel.define_features`와 한 번 비교했고 일치한다.

실행: `~/miniconda3/bin/python alg07_panel_build.py`
