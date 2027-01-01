[알고리즘](Algorithms.md) / Stage 2와 3: 분류, threshold, assembly

read가 classified 또는 unclassified가 되는 과정, threshold를 확인하는 방법, unclassified read의 처리.

* [read를 하나씩 분류한 뒤, 두 threshold를 넘는 배정만 남긴다](#read를-하나씩-분류한-뒤-두-threshold를-넘는-배정만-남긴다)
* [unclassified read를 assemble한 뒤, contig마다 category 하나를 준다](#unclassified-read를-assemble한-뒤-contig마다-category-하나를-준다)
* [contig가 얼마나 덮였는지, 그리고 contig에서 read를 어떻게 세는지](#contig가-얼마나-덮였는지-그리고-contig에서-read를-어떻게-세는지)

## read를 하나씩 분류한 뒤, 두 threshold를 넘는 배정만 남긴다

![read를 하나씩 분류한 뒤, 두 threshold를 넘는 배정만 남긴다](../figures/alg04_classify_thresholds/alg04_classify_thresholds.png)

pipeline(여러 단계를 이은 처리 흐름)의 Stage 2이다. (a) `classify-reads`는 sample마다 Centrifuger를 돌리고 read별 출력을 그대로 둔다. 출력은 배정 하나에 한 줄이다. read 8개의 toy(설명용으로 만든) 줄 10개로 규칙을 보인다. 한 줄은 서열과 taxon(분류군)을 가리키고 score와 hit length(read에서 reference와 맞은 길이)가 `--min-score`와 `--min-hitlen`에 이를 때 받아들인다. read 하나는 classified, low score, unclassified 중 하나가 된다. (b) 뒤집은 control read(서열을 뒤집어 만든 대조 read)는 어느 genome과도 맞지 않는다. 그래서 어떤 threshold(기준값)에서 여전히 분류되는 control read의 비율이 chance-hit rate(chance hit, 곧 우연히 생긴 배정의 비율)이다. plot은 toy control read 200개와 toy real read 200개로 구한 이 비율과, 거기서 나온 FDR(거짓 발견 비율) 상한, 그리고 `--min-hitlen auto`가 고르는 cell(threshold 조합 하나)을 보인다. (c) `classify-audit`는 고른 threshold를 넘는 read의 비율과, 그 가운데 우연을 넘는 몫(beyond chance)을 보고한다.

#### 단계

1. **분류 (panel a, box).** `classify-reads --centrifuger-db PREFIX`는 sample마다
   `centrifuger -x PREFIX -k 5 --hitk-factor 40 -t 8 -1 R1 -2 R2`(single-end는 `-u R1`)를 돌리고
   `reports/<sample>.cfr.tsv`를 쓴다. 옵션: `-k/--max-assignments`(기본 5), `--hitk-factor`(40), `-t`(8).
2. **배정 하나에 한 줄 (panel a, 표).** 열은 8개이다: `readID seqID taxID score 2ndBestScore
   hitLength queryLength numMatches`. 배정이 여러 개인 read는 줄이 여러 개 이어진다(r2, r6).
3. **줄마다 받아들일지 정한다.** `seqID`가 `unclassified`가 아니고, `taxID`가 0이 아니고,
   `score >= --min-score`(기본 0)이고 `hitLength >= --min-hitlen`(`classify-reads`의 기본 25)이면 그 줄을 받아들인다. r4는
   hit length가 28이라 받아들인다. r5(22)와 r6(20)은 받아들이지 않는다.
4. **read마다 상태 하나.** Classified: 받아들인 줄이 하나 이상 있다. Low score: 배정은 있지만 받아들인 줄이 없다.
   Unclassified: 배정이 없다. classified read는 taxon별로 센다(`taxa-table --per-read`). low-score read와 unclassified read는
   `run`이 추출해 assemble(read를 이어 붙여 contig를 만드는 일)한다. 그래서 모든 read는 정확히 한쪽에만 속한다.
5. **요약.** `classify_summary.tsv`에는 `total_reads`, `classified_reads`, `low_score_reads`,
   `no_hit_reads`, `unclassified_reads`(= low score + no hit)가 있다. 예에서는 8, 4, 2, 2, 4이다.
6. **Control read (panel b, box).** `control-reads`는 뽑은 read를 뒤집은 사본을 쓴다. reverse-complement가 아니라 순서만
   뒤집는다(`--n-reads 100000`, `--seed 11`, read ID 앞에 `CTRL_`). 사용자가 같은 index와 같은 옵션으로 이를 분류한다.
   `control-summary`는 `--min-score-grid` x `--min-hitlen-grid`의 모든 cell에서
   (`--min-hitlen-grid auto` = 0, 18, 20, 22, 24, 25-30, 32, 35, 40) 배정이 하나라도 남는 control read를 센다. 이것이
   chance-hit rate C이다. real read도 함께 주면(같은 file, `--real-per-read` 또는 `--real-reports`) 분류된 real read의
   비율 R, 우연을 넘는 몫 (R - C) / (100 - C), 그리고 상한 FDR upper = 100 x C / R을 더한다.
7. **Cell 고르기 (panel b, plot과 글).** `--min-hitlen auto --control-summary DIR_OR_TSV`는 seal(출력 폴더를 manifest로
   봉인하는 일)된 `control_summary.tsv`를 읽는다. 그 안에 real read가 있으면 C <= `--auto-target-pct`(1.0), R > 0,
   FDR upper <= `--auto-target-fdr-pct`(1.0)인 cell이 후보이다. 후보 가운데 우연을 넘는 real read의 몫이 가장 큰 cell을
   고른다. 같으면 C가 낮은 쪽, 그다음 score가 낮은 쪽, 그다음 hit length가 짧은 쪽이다. real read가 없으면
   C <= target인 cell 가운데 가장 덜 엄격한 것을 고른다(score가 가장 낮은 것, 그다음 hit length가 가장 짧은 것).
   `--min-score N`을 주면 그 score의 cell만 본다. toy data: hit length 25에서 C는 1.0 %이지만 FDR
   upper는 1.33 %이다. 27에서는 C가 0.5 %, FDR upper가 0.68 %이다. 그래서 `auto`는 27을 준다(control read만으로는 25가
   된다). `control-summary`는 자기 옵션 `--target-pct` / `--target-fdr-pct`로 같은 cell에 `recommended`를 표시한다.
   선택은 table의 count에서 다시 계산한 정확한 분수로 한다. 정확한 분수 열이 있는 table에서
   저장된 반올림 값이 다시 계산한 값과 1e-3 넘게 다르면
   거부한다. `control-summary`를 다시 돌려야 한다.
8. **`auto`를 받는 command.** `run`, `extract`, `taxa-table --per-read`, `panel-taxonomy`, `classify-audit`,
   `full-pipeline`이다. `classify-reads`는 숫자만 받는다(기본 25). `full-pipeline`은 보정된 값으로
   `classify_summary.tsv`를 다시 쓴다.
9. **Audit (panel c).** `classify-audit --reports reports.tsv --min-hitlen auto --control-summary DIR`은
   `classification_audit_by_sample.tsv`를 쓴다. 인용할 숫자는 `classified_reads`와 `beyond_chance_classified_pct` =
   (classified % - chance %) / (100 - chance %)이다. `unfiltered_any_hit_reads`는 threshold 아래의 read도
   세므로 인용하지 않는다. 예: threshold 27, read 8개 중 4개가
   classified, chance 0.5 %, beyond chance 49.7 %.

#### 코드 위치

- `src/unclassified_meta/classify_reads.py`: `classify_reads` (Centrifuger 명령, `classify_summary.tsv`)
- `src/unclassified_meta/extract.py`: `_iter_centrifuge`, `centrifuge_reads` (줄과 read의 규칙),
  `parse_centrifuge`, `parse_kraken2`, `parse_classifier`
- `src/unclassified_meta/control.py`: `reverse_fastq`, `make_controls`, `_read_hits`, `_Grid`, `_file_grids`, `summarise`,
  `parse_min_hitlen_arg`, `resolve_auto_thresholds`, `resolve_cli_thresholds`, `HITLEN_AUTO_GRID`
- `src/unclassified_meta/classify_audit.py`: `_audit_one_sample`, `_attach_control_columns`
- `src/unclassified_meta/cli.py`: `_threshold_args`, `classify-reads`, `control-reads`, `control-summary`의 기본값
- `tests/test_auto_min_hitlen.py`
- README 11절

#### 입력과 재현

숫자는 모두 `input/`의 toy data이다: `per_read.tsv`(read 8개, 10줄), `control_per_read.tsv`(control
read 200개. 80개는 가장 긴 hit length가 16-31이고 120개는 배정이 없다), `real_per_read.tsv`(보정에 쓰는 real read 200개.
180개에 배정이 있다), `options.tsv`(그림에 쓴 옵션 값). toy file의 score는
(hitLength - 15)^2이다. 그럴듯해 보이게 한 값일 뿐이고 pipeline 코드에서 가져온 것이 아니다. 실행:
`~/miniconda3/bin/python alg04_classify_thresholds.py`.

script는 package를 import하지 않는다. toy 결과는 이 worktree의 코드와 맞춰 보았다(native
helper(Python이 불러 쓰는 별도 실행 파일)를 build하지 않아 Python 코드가 돌았다). `extract.parse_centrifuge(per_read.tsv, 0, 25)`는 read 8개, classified 4개,
low score 2개를 준다. control file과 real file에 `HITLEN_AUTO_GRID`로 돌린 `control.summarise`는 cell마다 같은 C, R,
FDR upper를 주고 hit length 27을 추천한다. `control.resolve_auto_thresholds`는 27을 돌려준다(real read가 없는 summary에서는
25). `classify_audit.run_classify_audit(min_hitlen="auto")`는 classified 4개, chance 0.5 %, beyond chance
49.7487 %를 준다.

#### 한계

- plot은 score 0에서 hit length 18-30만 보인다. grid의 cell 0, 32, 35, 40은 뺐다(C가 0에서 40 %이고
  32부터 0 %인데, log 축으로는 그릴 수 없다). `control-summary`는 기본으로 score만 훑는다
  (`--min-score-grid 0,16,...,300`, `--min-hitlen-grid 0`). hit-length grid는 따로 지정해야 한다.
- `--min-hitlen`의 기본값은 `classify-reads`, `classify-audit`, `full-pipeline`에서 25이고, `run`,
  `extract`, `taxa-table --per-read`, `panel-taxonomy`에서 0이다. 한 분석의 모든 단계에 같은 값을 준다.
- 그리지 않은 것: 둘째 추정값 `empirical_fdr_pct`(FDR upper에 분류되지 않은 real read의 비율을 곱한 것),
  control file과 real file 여러 개가 sample 이름으로 일대일로 짝지어질 때 read 수로 가중한 chance-hit rate
  (짝이 맞지 않는 file은 합쳐서 구한 비율을 쓴다), seed를 고정한 real read subsample
  (`--max-real-reads-per-file N`, `--seed 11`), file을 병렬로 읽기(`-t`), `classify-audit`의 cohort별
  control summary.
- Kraken2 출력에는 score와 hit length가 없다. `C`는 classified, `U`는 unclassified이고 threshold는
  거부된다. Kraken2의 control summary에는 cell이 하나뿐이다.
- 그리지 않은 것: `classify-audit`의 hit-length 구간과 fallback taxID(NCBI 분류군 번호), threshold로 거른 `centrifuger-quant`
  report, native helper `um-fragments`(read별 출력 parsing과 `control-grid` 계수), 출력 폴더마다
  하는 seal.

파일: [`figures/alg04_classify_thresholds/`](../figures/alg04_classify_thresholds) (입력 data, script, PNG, PDF, SVG).

## unclassified read를 assemble한 뒤, contig마다 category 하나를 준다

![unclassified read를 assemble한 뒤, contig마다 category 하나를 준다](../figures/alg05_assemble_classify_contigs/alg05_assemble_classify_contigs.png)

pipeline의 Stage 3(`run`)이다. (a) classifier(read를 분류군에 배정하는 프로그램)의 배정이 받아들여지지 않은 read를 sample마다 추출하고, subsample(일부만 무작위로 뽑는 일)하고, 모든 sample의 것을 pool(한데 합치는 일)해 한 번에 assemble한다. 300 bp 이상인 contig(read를 이어 붙여 만든 서열)만 남기고 이름을 새로 붙인다. (b) 그다음 모든 contig가 evidence layer(근거를 하나씩 확인하는 단계)를 왼쪽에서 오른쪽으로 지난다. 열 머리에는 layer마다 쓰는 프로그램과 기본 규칙이 있다. toy contig 7개로 결과를 보인다. box 안의 값은 그 layer를 통과해 category를 정한 hit(reference에서 찾은 맞는 자리)이다. box 없는 값은 규칙에 못 미친 hit이다. 빈 칸은 앞 layer가 이미 그 contig를 가져가서 검사하지 않았다는 뜻이다.

#### 단계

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
   - Centrifuger: `-k 5`, hit length(서열에서 reference와 맞은 길이) >= 60, score >= 0. taxon의 lineage(계통)가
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

#### 코드 위치

- `src/unclassified_meta/pipeline.py`: `run`, `extract_all`, `extract_sample`, `subsample`
- `src/unclassified_meta/extract.py`: `filter_fastq`, `filter_fastq_pair`, `_check_counts`
- `src/unclassified_meta/assemble.py`: `choose_assembler`, `assemble`, `_run_penguin`, `_run_spades`,
  `filter_and_rename`
- `src/unclassified_meta/classify.py`: `Classifier.run`, `Classifier.layer`, `Classifier._centrifuger`,
  `Classifier._drop_cellular_homologs`, `parse_blast`, `parse_paf_cover`, `kraken_category`
- `src/unclassified_meta/config.py`: `DEFAULTS` (`priority`, `thresholds`, `subsample`, `min_contig_len`), `LAYERS`
- README 1절과 8절

#### 입력과 재현

`input/`의 toy data: `contigs.tsv`(contig 7개), `hits.tsv`(layer별 원래 hit), `thresholds.tsv`
(`config.DEFAULTS`의 기본값 가운데 그림에 쓴 것), `layers.tsv`와 `steps.tsv`(순서와 문구).
script가 layer 규칙을 `hits.tsv`에 직접 적용한다. 실행:
`~/miniconda3/bin/python alg05_assemble_classify_contigs.py`.

script는 package를 import하지 않는다. toy 결과를 package로 돌려 보지도 않았다. layer가 실제 서열에
BLAST, DIAMOND, minimap2, Centrifuger를 부르기 때문이다. 규칙은 위 함수를 읽고 옮겼다.

#### 한계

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

파일: [`figures/alg05_assemble_classify_contigs/`](../figures/alg05_assemble_classify_contigs) (입력 data, script, PNG, PDF, SVG).

## contig가 얼마나 덮였는지, 그리고 contig에서 read를 어떻게 세는지

![contig가 얼마나 덮였는지, 그리고 contig에서 read를 어떻게 세는지](../figures/alg06_readback_paf_cover/alg06_readback_paf_cover.png)

Stage 3(`run`)의 작은 계산 두 가지이다. (a) Host layer: minimap2는 contig의 alignment 하나에 PAF 한 줄을 쓴다. 표와 interval(구간) 그림은 2,400 bp contig 하나의 toy 줄 4개를 보인다. 겹치는 interval을 합치고(파란색), 합친 길이를 contig 길이로 나눈 것이 cover이다. match가 가장 많은 줄이 best hit(가장 좋은 맞는 자리)과 identity(서열 일치율)를 준다. (b) Read-back: Bowtie 2가 sample마다 read를 contig에 align한다. 표는 toy read pair 5개의 SAM record와, pair마다 어느 contig로 세는지를 보인다. 막대는 그 결과인 category별 fragment(read pair 하나 또는 single read 하나) 수이다.

#### 단계

1. **Contig를 host에 align한다 (panel a).** `minimap2 -x asm20 --secondary=no -c <host.fa> <contigs>`. host genome마다
   PAF file 하나이다. 쓰는 열: 1 query, 2 query 길이, 3 start(0-based), 4 end, 6 target,
   10 matches, 11 alignment block 길이.
2. **Interval.** 한 줄은 contig 위의 1-based interval start+1 .. end가 된다(표의
   "interval" 열).
3. **합치기.** interval을 정렬한다. 지금 block과 겹치거나 맞닿는 interval은 그 block을 늘이고,
   아니면 새 block을 시작한다. 줄 1과 2는 1-1,300(1,300 bp)으로, 줄 3과 4는 1,589-2,400
   (812 bp)으로 합쳐진다. target 서열이 무엇이든 그 contig의 모든 줄을 합친다.
4. **Cover.** (1,300 + 812) / 2,400 = 0.88.
5. **Best hit과 identity.** match가 가장 많은 줄(줄 1, chr3, 860 matches)이 hit이 된다.
   identity = 100 x matches / block = 100 x 860 / 905 = 95.03 %. identity는 보고만 하고 threshold는 두지 않는다.
6. **판정.** Cover >= 0.5 (`thresholds.host.min_cover`)이면 category는 `host:<name>`이다.
7. **Read-back (panel b).** `bowtie2 --very-fast --no-hd -x contigs -1 R1 -2 R2` (`readback_preset`). sample마다
   subsample한 read를 모든 contig에 맞춘다. SAM stream은 read 이름으로 묶는다. read pair 하나
   (또는 single-end read 하나)가 fragment 하나이다.
8. **Fragment 하나에 contig 하나.** unmapped(0x4), secondary(0x100), supplementary(0x800)인 record와
   RNAME이 `*`인 record는 건너뛴다. fragment는 mate 1의 contig로 간다. mate 1이 align되지 않았으면 mate 2의
   contig로 간다(p3). 두 contig에 걸친 pair는 mate 1의 contig로 한 번만 센다(p2). alignment가 없는 pair는
   세지 않는다(p4).
9. **Category별.** 수는 contig의 category별로 더한다. `not_assembled` = 쓴 read - align된
   fragment = 5 - 4 = 1. 본 fragment 수는 Bowtie 2가 보고한 read 수와 같아야 한다.
   Bowtie 2 log에 그 read 수 요약이 없으면 단계가 멈춘다.

#### 코드 위치

- `src/unclassified_meta/classify.py`: `merged_cover`, `parse_paf_cover`, `parse_paf_cover_python`,
  `Classifier.layer` (`host` 분기)
- `src/unclassified_meta/fragments.py`: `sam_fragments`, `primary_target`, `count_primary`, `run_bowtie2`
- `src/unclassified_meta/readback.py`: `build_index`, `count_sample`, `read_counts`, `category_counts`
- `src/unclassified_meta/pipeline.py`: `run` (read-back 부분)

#### 입력과 재현

`input/`의 toy data: `host_cactus.paf`(PAF 4줄), `readback.sam`(header 없는 SAM record 10개),
`contig_category.tsv`, `options.tsv`. 실행: `~/miniconda3/bin/python alg06_readback_paf_cover.py`.

script는 package를 import하지 않는다. toy 결과는 이 worktree의 코드와 맞춰 보았다(native
helper를 build하지 않아 Python 코드가 돌았다). `classify.parse_paf_cover_python`은 cover 0.88, hit chr3, identity 95.03을
준다. `fragments.count_primary`는 5개 가운데 2개와 2개의 fragment를 준다. `readback.category_counts`는 virus 2,
host:cactus 2, not_assembled 1을 준다.

#### 한계

- cover는 그 host genome의 어느 target에 align된 구간이든 센다. identity는 한 줄에서만 온다. 그래서
  contig는 서로 다른 chromosome에 그저 그런 alignment 여러 개만으로도 통과한다.
- `merged_cover`는 BLASTN layer(rRNA, organelle)에서도 identity와
  E-value를 통과한 alignment에 쓴다. 그 쓰임은 slide 5에 있다.
- read-back은 mate마다 alignment 하나만 둔다(`-k` 없음). 여러 contig에 맞는 read는 Bowtie 2가 보고한
  contig로 센다. equivalence class(같은 후보 집합을 가진 read 묶음)와 EM(여러 후보에 맞는 read를 추정 비율로 나누는 반복
  계산)을 쓰는 경쟁 계수는 `panel-quant`(`count_classes`, `count_features`)의 일이고 이 slide에는 없다.
- 그리지 않은 것: 선택 사항인 native helper `um-paf`와 `um-fragments`. 같은 숫자를 돌려준다.

파일: [`figures/alg06_readback_paf_cover/`](../figures/alg06_readback_paf_cover) (입력 data, script, PNG, PDF, SVG).
