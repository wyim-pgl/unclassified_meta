# unclassified read를 assemble한 뒤, contig마다 category 하나를 준다

**그림 설명.** pipeline(여러 단계를 이은 처리 흐름)의 Stage 3(`run`)이다. (a) classifier(read를 분류군에 배정하는 프로그램)의
배정이 받아들여지지 않은 read를 sample마다 추출하고, subsample(일부만 무작위로 뽑는 일)하고, 모든 sample의 것을 pool(한데
합치는 일)해 한 번에 assemble(read를 이어 붙여 contig를 만드는 일)한다. 300 bp 이상인 contig(read를 이어 붙여 만든 서열)만
남기고 이름을 새로 붙인다. (b) 그다음 모든 contig가 evidence layer(근거를 하나씩 확인하는 단계)를 왼쪽에서 오른쪽으로
지난다. 열 머리에는 layer마다 쓰는 프로그램과 기본 규칙이 있다. toy(설명용으로 만든) contig 7개로 결과를 보인다. box 안의
값은 그 layer를 통과해 category를 정한 hit(reference에서 찾은 맞는 자리)이다. box 없는 값은 규칙에 못 미친 hit이다. 빈 칸은
앞 layer가 이미 그 contig를 가져가서 검사하지 않았다는 뜻이다.

## 단계

1. **Extract.** 상태가 low score이거나 unclassified인 read(slide 4; `--min-score`, `--min-hitlen`)를 sample마다
   `unclassified_reads/`에 쓴다. 전부 쓴다. FASTQ에는 classifier가 본 read가 정확히 들어 있어야 한다.
   record 수와 read ID의 checksum을 비교하고, 추출할 read가 모두 있는지 확인한다.
2. **Subsample.** `seqtk sample -s 11`로 sample마다 `--subsample`개의 read 또는 pair를 뽑는다(기본 1,000,000.
   `all`은 모든 read를 둔다). `--seed 11`. 같은 subsample을 assembly와 read-back(read를 contig에 다시 맞추는 단계)에 쓴다.
3. **Pool.** 모든 sample의 subsample을 이어 붙인다. run 하나에 assembly 하나이다(paired read와 single-end read는
   pool file을 따로 둔다).
4. **Assemble.** `--assembler auto`(기본)는 `--mode rna`(기본 mode)에서 rnaSPAdes를, `--mode dna`에서 PenguiN
   (`penguin guided_nuclassemble`)을 쓴다. DNA pool이 read pair 5천만 개(`--large-pool-reads`)를 넘으면
   MEGAHIT를 쓴다. 다른 선택: `megahit`, `metaspades`, `rnaviralspades`, `rnaspades+rnaviralspades`.
5. **거르고 이름 붙이기.** `--min-contig-len`(300)보다 짧은 contig는 버린다. 나머지는 길이순으로
   정렬해 `contigs/contigs.fa`에 `contig_000001`, ... 로 이름 붙인다.
6. **정해진 순서로 분류 (panel b).** 순서: rRNA, organelle, host(숙주), virus, Centrifuger, Kraken2, 진균·원생생물
   organelle, ITS, 진핵생물 marker, protein (config의 `priority`). reference가 없는 layer는 건너뛴다(예에서는 2번과 6~9번). layer 하나가 끝나면 배정된
   contig를 query에서 뺀다.
   - rRNA: BLASTN. identity >= 85 %이고 E <= 1e-20인 alignment(서열을 reference에 맞춘 자리)를 모아, 합친
     cover(contig에서 덮인 비율)가 >= 0.5. contig_000002에는 rRNA와 닮은 구간이 있지만(cover 0.21) 다음으로 넘어간다.
   - organelle(선택): E <= 1e-10으로 같은 방법.
   - host: `minimap2 -x asm20`, 준 순서대로 host genome마다. 합친 cover >= 0.5 (slide 6).
   - virus: virus genome에 BLASTN, alignment >= 100 bp이고 E <= 1e-10 (contig_000001). 그런 hit이 없는 contig는
     virus protein에 DIAMOND blastx를 한다(E <= 1e-10). 그 hit의 bit score가 contig의 가장 좋은 plant-protein
     bit score보다 높을 때만 남긴다(contig_000006: 212 대 96, 남김.
     contig_000005: 88 대 240, 버림).
   - Centrifuger(선택): `-k 5`, hit length(서열에서 reference와 맞은 길이) >= 60, score >= 0. taxon(분류군)의 lineage(계통)가
     category를 정한다(contig_000004: bacteria. contig_000005는 hit length 41로 탈락).
   - Kraken2(선택): 먼저 low-complexity(같은 염기가 반복되는 단순한) 구간을 `sdust`나 `dustmasker`로 가리고,
     `--minimum-hit-groups 3`으로 돌린다. lineage에서 category를 정한다.
   - 진균·원생생물 organelle, ITS(rRNA 유전자 사이 구간), 진핵생물 marker(선택, 예에는 없음): header에
     `OX=<taxid>`가 붙은 FASTA에 BLASTN을 돌린다. 가장 높은 bit score의 95 % 안에 드는 hit들이 투표하고, 그
     taxID들의 LCA(lowest common ancestor, 가장 가까운 공통 조상)가 category(`fungi`, `protozoa`, ...)를 정한다.
     ITS나 marker를 주면 `marker_cross_check.tsv`가 contig의 category와 marker의 판단을 비교한다.
   - protein: DIAMOND blastx `--sensitive`, E <= 1e-10 (contig_000005). `--extra-protein`은 함께 경쟁할
     단백질 set을 더하고, `--protein-ox-taxonomy`는 같은 95 % LCA로 생물 이름을 붙인다.
   - BLASTN은 `-task dc-megablast`를 쓴다. reference가 2 GB 이상이거나, contig가 150 MB 이상이거나, 두 크기의 곱이
     크면 `megablast`를 쓴다(`--blast-task auto`. viroid에는 언제나 `blastn`).
   - 통과한 layer가 없으면 `unclassified` (contig_000007).
7. **출력.** `tables/contig_category.tsv`. 열은 `category`, `layer`, `method`, `best_hit`, `identity`,
   `cover`, `reliability_note`(`short<1kb`, `protein_only`, `circular_overlap`)이다.

## 코드 위치

- `src/unclassified_meta/pipeline.py`: `run`, `extract_all`, `extract_sample`, `subsample`
- `src/unclassified_meta/extract.py`: `filter_fastq`, `filter_fastq_pair`, `_check_counts`
- `src/unclassified_meta/assemble.py`: `choose_assembler`, `assemble`, `_run_penguin`, `_run_spades`,
  `filter_and_rename`
- `src/unclassified_meta/classify.py`: `Classifier.run`, `Classifier.layer`, `Classifier._centrifuger`,
  `Classifier._drop_cellular_homologs`, `parse_blast`, `parse_paf_cover`, `kraken_category`
- `src/unclassified_meta/config.py`: `DEFAULTS` (`priority`, `thresholds`, `subsample`, `min_contig_len`), `LAYERS`
- README 1절과 8절

## 입력과 재현

`input/`의 toy data: `contigs.tsv`(contig 7개), `hits.tsv`(layer별 원래 hit), `thresholds.tsv`
(`config.DEFAULTS`의 기본값 가운데 그림에 쓴 것), `layers.tsv`와 `steps.tsv`(순서와 문구).
script가 layer 규칙을 `hits.tsv`에 직접 적용한다. 실행:
`~/miniconda3/bin/python alg05_assemble_classify_contigs.py`.

script는 package를 import하지 않는다. toy 결과를 package로 돌려 보지도 않았다. layer가 실제 서열에
BLAST, DIAMOND, minimap2, Centrifuger를 부르기 때문이다. 규칙은 위 함수를 읽고 옮겼다.

## 한계

- layer 7~9는 열 하나로 묶었다. 기본값은 alignment >= 150 bp, E <= 1e-10, identity >= 80 %(marker는 70 %)이고,
  organelle은 cover >= 0.4도 필요하다.
- contig를 6개가 아니라 7개 보였다. `unclassified`를 포함한 모든 결과가 한 번씩 나오게 하려는 것이다.
- protein layer의 category는 `protein`이다(Swiss-Prot Viridiplantae, 주면 host proteome도).
  `--protein-ox-taxonomy`를 쓰면 UniProt의 `OX=` taxon이 category를 정한다. 그리지 않았다.
- virus layer에서 그리지 않은 것: 추가 virus FASTA(`--extra-virus-fasta`), viroid FASTA(`--viroid`,
  BLASTN `-task blastn`, alignment >= 80 bp), TBLASTX(`--tblastx`). plant protein과의 비교는
  protein reference가 설정되어 있고 DIAMOND로만 찾은 hit일 때만 한다.
- Centrifuger layer: 가장 높은 score의 taxon이 여럿이면 LCA(가장 낮은 공통 조상)를 쓴다. 그리지 않았다.
- 그리지 않은 것: assembly 전의 메모리 추정, MEGAHIT 옵션, circular-overlap 검사, 단계의
  caching, 출력의 seal(출력 폴더를 manifest로 봉인하는 일).
