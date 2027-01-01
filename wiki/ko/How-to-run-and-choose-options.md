# 실행 방법과 옵션 선택

[도구별 용도](Tools.md) · [자동 다운로드](How-to-get-references.md) · [LCA와 EM](Read-assignment.md) · [결과 파일](Outputs-explained.md)

## 기본 명령

```console
micromamba activate unclassified_meta
unclassified-meta run --input-dir reads --refs refs --host myhost=host_genome.fa \
    --mode rna --threads 16 --memory 64 -o results
```

* `--input-dir reads` 또는 `--samples samples.tsv`: 입력이다. [입력 준비 방법](How-to-prepare-input.md)을 본다.
* `--refs refs`: `download-refs`가 만든 folder다. [reference 받는 방법](How-to-get-references.md)을 본다.
* `--host NAME=FASTA`: host(숙주) genome과 그 짧은 이름이다. 반드시 준다. 다만 `--domain environment`(토양, 물, mock community(조성을 아는 균주를 섞어 만든 표준 시료)처럼 host가 없는 sample)에서는 주지 않아도 된다.
* `--mode rna`는 RNA-seq용, `--mode dna`는 DNA shotgun read용이다.

시간 제한이나 정전으로 멈춘 run은 같은 명령으로 다시 시작한다. 끝난 단계는 건너뛴다. 단계별 완료 표시 파일은 `results/work/.done/`에 있다. 어떤 단계를 다시 돌리려면 그 표시 파일을 지운다. 입력이나 설정이 바뀐 단계(예: `--subsample`을 바꾼 경우)는 그 단계에 기대는 모든 단계와 함께 저절로 다시 돈다.

모든 command는 도는 동안 자기 출력 folder를 잠근다. 같은 folder에 두 번째 command를 실행하면 `another run is using this folder`를 내고 바로 멈춘다. 자기 입력이 들어 있는 folder에 쓰는 command는 없다.

## 다른 command

* `unclassified-meta extract --input-dir reads -o results`<br>
  각 sample의 unclassified read(classifier가 배정하지 못한 read)만 `results/unclassified_reads/`에 쓴다
* `unclassified-meta detect --input-dir reads -o results`<br>
  찾아낸 sample을 보여 주고 sample sheet를 쓴다
* `unclassified-meta download-refs --outdir refs`<br>
  reference를 내려받아 준비한다
* `unclassified-meta seal-refs refs`<br>
  손으로 준비했거나 다른 컴퓨터에서 복사한 reference folder를 등록한다
* `unclassified-meta config > my_config.yaml`<br>
  `run`의 모든 설정을 기본값과 함께 써 준다. 이 파일을 고쳐서 쓴다
* `unclassified-meta control-reads --input-dir reads -o control`<br>
  chance hit(우연히 생긴 배정) 시험에 쓸, 서열을 뒤집은 control read(서열을 뒤집어 만든 대조 read)를 쓴다(아래 threshold(기준값) 절을 본다)
* `unclassified-meta control-summary control/S1_ctrl.cfr.tsv -o control_summary`<br>
  여러 threshold 조합에서 control read의 chance-hit 비율을 낸다
* `unclassified-meta full-pipeline -c full_pipeline.yaml --samples raw_samples.tsv -o full_out`<br>
  raw read(아직 처리하지 않은 read)에서 시작해 다섯 stage를 모두 돌린다(끝에서 두 번째 절을 본다)

panel(정량 대상 서열과 decoy를 모은 reference)을 만들고, count table을 만들고, 차이를 검정하는 command(`panel-build`, `panel-quant`, `taxa-table`, `da`, `detection`, `bleed-floor`, `taxa-uncertainty`, `da-robustness`, `effective-abundance` 등)는 [Differential abundance](Differential-abundance.md) 페이지에 있다. `unclassified-meta COMMAND --help`는 어느 command든 그 옵션을 보여 준다.

## `run`의 모든 옵션

* `--input-dir DIR`<br>
  파일 이름에서 sample을 찾아낸다<br>
  예시 `--input-dir reads`
* `--samples TSV`<br>
  sample sheet를 쓴다. 이것과 `--input-dir` 중 하나를 준다<br>
  예시 `--samples samples.tsv`
* `-o, --outdir DIR`<br>
  출력 folder<br>
  기본값 `results` · 예시 `-o results_run1`
* `-c, --config YAML`<br>
  설정 파일. 명령줄에 준 옵션이 우선한다<br>
  예시 `-c my_config.yaml`
* `--mode rna|dna`<br>
  RNA-seq(assembler(read를 이어 붙여 contig를 만드는 프로그램)는 rnaSPAdes) 또는 DNA shotgun(assembler는 PenguiN)<br>
  기본값 `rna` · 예시 `--mode dna`
* `--domain NAME`<br>
  `plant`, `human`, `animal`, `environment` 중 하나. `environment`에서는 host genome이 없어도 된다<br>
  기본값 `plant` · 예시 `--domain environment`
* `--refs DIR`<br>
  `download-refs`가 만든 folder<br>
  예시 `--refs refs`
* `--host NAME=FASTA`<br>
  host genome. host가 여럿이면 반복해서 주며, 준 순서대로 검사한다<br>
  기본값 필수 · 예시 `--host cactus=A.fa --host relative=B.fa`
* `--rrna FASTA`<br>
  식물 rRNA<br>
  기본값 `--refs`에서 · 예시 `--rrna my_rrna.fa`
* `--virus FASTA`<br>
  virus genome (BLASTN)<br>
  기본값 `--refs`에서 · 예시 `--virus refseq_viral.fna`
* `--virus-protein DMND|FASTA`<br>
  virus 단백질 (DIAMOND blastx)<br>
  기본값 `--refs`에서 · 예시 `--virus-protein viral.dmnd`
* `--protein DMND|FASTA`<br>
  세포 생물의 단백질 (DIAMOND blastx)<br>
  기본값 `--refs`에서 · 예시 `--protein sprot_plants.dmnd`
* `--extra-protein DMND|FASTA`<br>
  protein 검사에서 함께 경쟁할 단백질 set, 예: 진균 proteome(한 생물의 전체 단백질); 여러 번 줄 수 있다<br>
  기본값 없음 · 예시 `--extra-protein fungi.dmnd`
* `--protein-min-cover F`<br>
  protein hit 하나가 덮어야 하는 contig의 최소 비율(0-1)<br>
  기본값 `0.0` · 예시 `--protein-min-cover 0.3`
* `--host-proteome FASTA`<br>
  사용자 host의 단백질. 단백질 검사에 더해진다<br>
  기본값 없음 · 예시 `--host-proteome host.pep.fa`
* `--organelle FASTA`<br>
  host나 먹이에서 온 plastid와 mitochondria genome (BLASTN); 여러 번 줄 수 있다<br>
  기본값 없음 · 예시 `--organelle cp_mt.fa`
* `--organelle-species KEYS`<br>
  `--refs`에 있는 model species(실험용 표준 생물)의 organelle ([reference 받기](How-to-get-references.md))<br>
  기본값 없음 · 예시 `--organelle-species human,yeast`
* `--microbial-organelle FASTA`<br>
  `OX=<taxid>`가 붙은 진균·원생생물 organelle. 맞으면 contig는 host가 아니라 `fungi` 또는 `protozoa`가 된다<br>
  기본값 없음 · 예시 `--microbial-organelle refs/organelle/microbial_organelle_ox.fna`
* `--its-fasta FASTA`<br>
  `OX=<taxid>`가 붙은 UNITE 전체 진핵생물 ITS(rRNA 유전자 사이 구간). `marker_cross_check.tsv`도 쓴다<br>
  기본값 없음 · 예시 `--its-fasta unite_euk.fa`
* `--euk-markers FASTA`<br>
  `OX=<taxid>`가 붙은 EukDetect2 single-copy marker(genome마다 한 개씩 있는 진핵생물 유전자). `marker_cross_check.tsv`도 쓴다<br>
  기본값 없음 · 예시 `--euk-markers eukdetect.fa`
* `--extra-virus-fasta FASTA`<br>
  믿을 만한 소수의 virus genome (BLASTN)<br>
  기본값 없음 · 예시 `--extra-virus-fasta my_viruses.fa`
* `--viroid FASTA`<br>
  골라 모은 viroid와 작은 원형 RNA 서열 (BLASTN, `-task blastn`)<br>
  기본값 없음 · 예시 `--viroid viroids.fa`
* `--tblastx`<br>
  `--extra-virus-fasta`에 TBLASTX도 돌린다. 느리므로 그 파일은 작게 둔다<br>
  기본값 꺼짐 · 예시 `--tblastx`
* `--kraken2-db DIR`<br>
  contig(read를 이어 붙여 만든 서열)를 Kraken2로도 분류한다 (세균, 곰팡이, 사람 ...)<br>
  기본값 없음 · 예시 `--kraken2-db k2_standard_08`
* `--no-kraken2-dust`<br>
  Kraken2 전에 contig의 low-complexity(같은 염기가 반복되는 단순한) 구간을 `sdust`나 `dustmasker`로 가리지 않는다<br>
  기본값 masking 켬
* `--kraken2-min-hit-groups N`<br>
  contig용 Kraken2 `--minimum-hit-groups`<br>
  기본값 `3` · 예시 `--kraken2-min-hit-groups 2`
* `--kraken2-confidence F`<br>
  contig용 Kraken2 `--confidence` (0-1)<br>
  기본값 `0.0` · 예시 `--kraken2-confidence 0.1`
* `--centrifuger-db PREFIX`<br>
  contig를 Centrifuger index로도 분류한다. Kraken2보다 먼저 검사하며 반복해서 줄 수 있다<br>
  기본값 없음 · 예시 `--centrifuger-db cfr_core_nt`
* `--centrifuger-taxonomy DIR`<br>
  그 index의 `nodes.dmp`와 `names.dmp`가 든 folder<br>
  기본값 없음 · 예시 `--centrifuger-taxonomy tax`
* `--centrifuger-min-hitlen N`<br>
  contig를 분류하는 Centrifuger hit의 최소 길이<br>
  기본값 `60` · 예시 `--centrifuger-min-hitlen 80`
* `--centrifuger-min-score N`<br>
  contig를 분류하는 Centrifuger score의 최솟값<br>
  기본값 `0` · 예시 `--centrifuger-min-score 100`
* `--centrifuger-hitk-factor N`<br>
  contig에 쓰는 `centrifuger --hitk-factor`. `0`은 제한 없음<br>
  기본값 `40` · 예시 `--centrifuger-hitk-factor 0`
* `--protein-ox-taxonomy`<br>
  단백질 검사에 걸린 contig에 `protein` 대신 그 단백질이 속한 생물(UniProt `OX=` taxID)의 category를 준다<br>
  기본값 꺼짐 · 예시 `--protein-ox-taxonomy`
* `--protein-taxonomy DIR`<br>
  `--protein-ox-taxonomy`에 쓰는 taxonomy folder(`nodes.dmp`). 기본값은 Centrifuger 또는 Kraken2의 taxonomy<br>
  기본값 없음 · 예시 `--protein-taxonomy tax`
* `--subsample N|all`<br>
  assembly(read를 이어 붙여 contig를 만드는 일)와 counting에 쓰는 sample당 read(pair) 수<br>
  기본값 `1000000` · 예시 `--subsample 500000`
* `--seed N`<br>
  subsampling(일부 read만 무작위로 뽑는 일)의 난수 seed<br>
  기본값 `11` · 예시 `--seed 42`
* `--memory GB`<br>
  assembler에 줄 메모리. 경고 판단에도 쓴다<br>
  기본값 `32` · 예시 `--memory 120`
* `-t, --threads N`<br>
  CPU thread 수<br>
  기본값 `8` · 예시 `-t 32`
* `--assembler NAME`<br>
  `auto`(RNA: `rnaspades`; DNA: `penguin`, `--large-pool-reads`를 넘으면 `megahit`), `penguin`, `rnaspades`, `rnaviralspades`, `rnaspades+rnaviralspades`, `megahit`, `metaspades` 중 하나<br>
  기본값 `auto` · 예시 `--assembler megahit`
* `--megahit-preset NAME`<br>
  MEGAHIT `--presets`: `meta-large` 또는 `meta-sensitive`. `--megahit-k-list`와 함께 쓸 수 없다<br>
  기본값 없음 · 예시 `--megahit-preset meta-large`
* `--megahit-k-list K1,K2,...`<br>
  MEGAHIT `--k-list`<br>
  기본값 없음 · 예시 `--megahit-k-list 21,29,39,59`
* `--megahit-min-count N`<br>
  MEGAHIT `--min-count`<br>
  기본값 없음 · 예시 `--megahit-min-count 3`
* `--large-pool-reads N`<br>
  DNA mode에서 `--assembler auto`일 때 pool의 read pair가 N보다 많으면 MEGAHIT로 조립한다. `0`이면 PenguiN을 유지한다<br>
  기본값 `50000000` · 예시 `--large-pool-reads 0`
* `--blast-task NAME`<br>
  BLASTN `-task`. `auto`는 database가 2 GB 이상이거나 contig가 150 MB 이상이면 `megablast`, 아니면 `dc-megablast`를 쓴다. `megablast`, `dc-megablast`, `blastn`도 고를 수 있다<br>
  기본값 `auto` · 예시 `--blast-task megablast`
* `--min-contig-len N`<br>
  남기는 contig의 최소 길이<br>
  기본값 `300` · 예시 `--min-contig-len 500`
* `--keep-work`<br>
  pooled read(모든 sample의 read를 합친 것)를 `work/`에 남겨 둔다<br>
  기본값 꺼짐
* `--min-score N`<br>
  Centrifuge와 Centrifuger 전용: score가 이보다 낮은 배정은 unclassified로 센다<br>
  기본값 `0` · 예시 `--min-score 49`
* `--min-hitlen N|auto`<br>
  Centrifuge와 Centrifuger 전용: hit가 이보다 짧은 배정은 unclassified로 센다. `auto`에는 `--control-summary`가 필요하다<br>
  기본값 `0` · 예시 `--min-hitlen 22`
* `--control-summary DIR_OR_TSV`<br>
  `--min-hitlen auto`에 쓰는 `control-summary` folder 또는 그 안의 `control_summary.tsv`<br>
  기본값 없음 · 예시 `--control-summary control_summary`
* `--auto-target-pct PCT`<br>
  `--min-hitlen auto`가 받아들이는 chance-hit 비율(%)<br>
  기본값 `1.0` · 예시 `--auto-target-pct 0.5`
* `--auto-target-fdr-pct PCT`<br>
  `--min-hitlen auto`가 받아들이는 read 단위 FDR(거짓 발견 비율)의 상한(%)<br>
  기본값 `1.0` · 예시 `--auto-target-fdr-pct 0.5`

`extract`는 입력 옵션, `-t`(sample을 나누어 맡는 worker process 수, 기본값 1), 그리고 표의 마지막 다섯 옵션을 받는다.

## Subsampling: read pair 100만 개 또는 전체 read

기본값으로는 sample당 read pair 1,000,000개(single-end 자료는 read 1,000,000개)를 assembly와 counting에 쓴다. 이렇게 하면 메모리와 시간이 적당히 들고, 주요 group의 백분율도 안정적으로 나온다. bar chart의 panel B와 Sankey diagram(흐름의 크기를 띠 너비로 나타낸 그림)에서는 이 백분율을 그 sample의 unclassified read 전체에 적용한다.

```console
unclassified-meta run ... --subsample all        # every read, for example to find rare organisms
unclassified-meta run ... --subsample 300000     # fewer reads, when memory is short
```

subsample 크기와 관계없이 unclassified read 전체는 항상 `unclassified_reads/`에 저장된다.

## Classifier threshold: `--min-score`와 `--min-hitlen`

Centrifuge와 Centrifuger는 배정마다 score와 hit length(read에서 reference와 맞은 길이)를 적는다. 짧고 score가 낮은 배정은 chance hit인 경우가 많다. `--min-score N --min-hitlen M`을 주면, 배정이 모두 두 숫자에 못 미치는 read를 unclassified로 다루어 hit가 전혀 없던 read와 함께 `unclassified_reads/`에 쓴다. 줄이 여러 개인 read(Centrifuger `-k`가 1보다 클 때)는 한 줄이라도 통과하면 classified로 남는다. Kraken2 출력에는 score 열이 없으므로, Kraken2 sample에 두 옵션을 주면 오류를 내고 멈춘다.

한 분석의 모든 단계(`run` 또는 `extract`, `taxa-table --per-read`, `panel-taxonomy`, `classify-reads`, `classify-audit`)에 **같은 두 숫자**를 준다. 그래야 classified 쪽과 unclassified 쪽 사이에서 read가 빠지지 않는다. `--min-score` 기본값은 0이다. `--min-hitlen` 기본값은 `run`, `extract`, `taxa-table --per-read`, `panel-taxonomy`에서 0이고 `classify-reads`, `classify-audit`, `full-pipeline`에서 25다.

**숫자를 고르는 방법.** 실제 read의 서열을 뒤집는다(reverse complement가 아니라 순서만 뒤집는다). 이런 control read는 어느 genome에서도 오지 않았으므로, control read가 분류되면 모두 chance hit다.

```console
# 1. make control reads (100,000 per sample by default; read IDs get the prefix CTRL_)
unclassified-meta control-reads --input-dir reads -o control --n-reads 100000

# 2. classify them yourself, with the SAME index and options as the real reads, without thresholds
centrifuger -x db/core -1 control/control_reads/S1_ctrl_R1.fastq.gz -2 control/control_reads/S1_ctrl_R2.fastq.gz \
    -t 32 -k 1 > control/S1_ctrl.cfr.tsv

# 3. chance-hit rate for a grid of thresholds
unclassified-meta control-summary control/S1_ctrl.cfr.tsv -o control_summary \
    --min-score-grid 0,16,25,36,49,64,81,100 --min-hitlen-grid 0,18,22,25 --target-pct 1
```

`control_summary/control_summary.tsv`에는 threshold 조합마다 한 행이 있다. 여전히 분류되는 control read의 비율(`control_classified_pct`, 곧 chance-hit 비율)과 `recommended` 행이 들어 있다. `recommended`는 chance-hit 비율을 `--target-pct`(기본값 1 %) 이하로 두는 조합 가운데 가장 덜 엄격한 것이다. `control_summary/control_summary.png`는 같은 내용을 곡선으로 보여 준다. 실제 read도 같은 실행에서 셀 수 있다(`--real-per-read FILE`, 반복 가능, 또는 `--real-reports SHEET.tsv`). 그러면 table에 `real_classified_pct`, `real_beyond_chance_pct`, read 단위 FDR의 상한이 더해지고, 이 상한에는 `--target-fdr-pct`(기본값 1 %)가 적용된다. `-t N`은 read별 파일 N개를 동시에 읽으며, Rust helper(Python이 불러 쓰는 별도 실행 파일) `um-fragments`가 build되어 있으면 read를 그 helper가 센다.

**프로그램이 고르게 하기.** `run`, `extract`, `taxa-table --per-read`, `panel-taxonomy`, `classify-audit`, `full-pipeline`은 `--min-hitlen auto --control-summary DIR_OR_TSV`를 받는다. `classify-reads`는 숫자만 받는다. 고를 hit length 칸이 있도록 summary를 `--min-hitlen-grid auto`(0, 18, 20, 22, 24, 25-30, 32, 35, 40)로 만든다.

```console
unclassified-meta control-summary control/S1_ctrl.cfr.tsv --real-per-read cfr/S1.cfr.tsv \
    --min-hitlen-grid auto -t 4 -o control_summary
unclassified-meta run --input-dir reads --refs refs --host myhost=host_genome.fa \
    --min-hitlen auto --control-summary control_summary -o results
```

* summary에 실제 read도 들어 있으면, chance-hit 비율이 `--auto-target-pct`(기본값 1.0 %) 이하이고 read 단위 FDR의 상한(100 x chance-hit 비율 / 분류된 실제 read의 비율)이 `--auto-target-fdr-pct`(기본값 1.0 %) 이하인 칸이 후보가 된다. 그 가운데 우연을 넘어 분류된 실제 read의 비율이 가장 큰 칸을 고른다(같으면 chance-hit 비율이 낮은 쪽, 그다음 score가 낮은 쪽, 그다음 hit length가 짧은 쪽).
* 실제 read가 없으면 `--auto-target-pct`를 만족하는 칸 가운데 가장 덜 엄격한 것을 고른다.
* `auto`와 함께 준 `--min-score N`은 그대로 두고, 그 score의 칸만 본다.

threshold는 index마다, 자료 종류마다 따로 고른다. nucleotide index와 protein index는 score의 척도가 다르다. 이 단계의 slide는 [분류와 assembly](Algorithms-2-Classification-and-assembly.md)에 있다.

## 메모리와 assembly 전 경고

메모리는 assembler가 가장 많이 쓴다. pipeline(여러 단계를 이은 처리 흐름)은 assembler를 시작하기 전에 pooled read 수로 peak 메모리를 추정한다. 추정값이 `--memory`보다 크거나 컴퓨터에 남은 메모리보다 크면, 메모리에 들어맞는 subsample 크기와 함께 **WARNING**을 출력한다.

식물 virus가 대부분인 선인장 RNA-seq read pair로 16 thread에서 잰 peak 메모리와 시간이다:

**rnaSPAdes**

| Read 쌍 | 메모리 | 시간 |
|---:|---:|---:|
| 250,000 | 5.3 GB | 0:31 |
| 500,000 | 5.6 GB | 0:48 |
| 1,000,000 | 6.2 GB | 1:29 |
| 2,000,000 | 10.8 GB | 2:52 |
| 4,000,000 | 10.8 GB | 3:24 |

**MEGAHIT**

| Read 쌍 | 메모리 | 시간 |
|---:|---:|---:|
| 250,000 | 0.29 GB | 0:18 |
| 500,000 | 0.32 GB | 0:33 |
| 1,000,000 | 0.36 GB | 0:48 |
| 2,000,000 | 0.48 GB | 1:25 |
| 4,000,000 | 0.56 GB | 1:48 |

메모리는 read 수만이 아니라 *서로 다른* 서열의 수에 따라 늘어난다. 그래서 다양성이 큰 토양이나 장내 metagenome은 read 수가 같아도 이보다 많이 든다. 이 때문에 경고는 넉넉한 규칙을 쓴다:

| Assembler | 추정 peak 메모리 |
|---|---|
| rnaSPAdes (`--mode rna`의 기본) | 5 GB + pooled read pair 100만 개당 3 GB |
| PenguiN (`--mode dna`의 기본) | 1.0 GB + pooled read pair 100만 개당 0.6 GB |
| MEGAHIT | 0.5 GB + pooled read pair 100만 개당 0.5 GB |
| metaSPAdes | 8 GB + pooled read pair 100만 개당 5 GB (측정하지 않음) |

예: 기본 subsample로 sample 20개를 돌리면 pooled pair가 2,000만 개이므로 rnaSPAdes는 약 65 GB로 추정된다. 각 run의 실제 peak는 `tables/resources.tsv`에 기록되므로 자기 자료에 맞게 보정할 수 있다.

classifier 출력을 읽는 데에도 메모리가 든다. read별 파일의 read 1,000만 개당 약 2 GB다.

## DNA: PenguiN, MEGAHIT 또는 metaSPAdes

DNA mode는 기본으로 PenguiN(`penguin guided_nuclassemble`)을 쓴다. MEGAHIT이나 metaSPAdes를 쓰려면 `--assembler megahit` 또는 `--assembler metaspades`를 더한다. `--assembler auto`에서 pool이 read pair 5천만 개(`--large-pool-reads`)를 넘으면 MEGAHIT로 조립한다.  `--large-pool-reads 0`이면 PenguiN을 유지한다.

* PenguiN (`--mode dna`의 기본)<br>
  Contig 단백질 정보를 길잡이로 만든 nucleotide contig. 많이 달라진 virus와 미생물의 coding 영역을 잘 살린다 · 메모리 적다 · 속도 빠르다 · 입력 paired-end, single-end, 또는 둘 다
* MEGAHIT<br>
  Contig coding DNA와 non-coding DNA를 가리지 않는다. 다소 더 조각나 있다 · 메모리 매우 적다 · 속도 빠르다 · 입력 paired-end, single-end, 또는 둘 다
* metaSPAdes<br>
  Contig 대개 더 길다. 가까운 strain(계통)이 섞인 자료를 더 잘 다룬다 · 메모리 많다 · 속도 몇 배 느리다 · 입력 paired-end library(sequencing 한 번에 올린 sample 하나) 하나만

contig가 길수록 정체를 알아내기 쉬우므로, metaSPAdes를 쓰면 `unclassified`와 `not assembled`의 비율이 줄 수 있다. 다만 여기서 목표는 완성된 genome이 아니라 group별 read 비율이므로 대개 PenguiN이나 MEGAHIT으로 충분하다. metaSPAdes에서는 메모리가 주된 제약이며, `--subsample all`일 때 특히 그렇다.

## 설정 파일

각 검사의 threshold를 포함한 `run`의 모든 설정을 YAML 파일에 담아 둘 수 있다:

```console
unclassified-meta config > my_config.yaml
# edit my_config.yaml
unclassified-meta run -c my_config.yaml --input-dir reads -o results
```

아래 검사의 threshold는 이 파일(`thresholds:` 절)에서만 바꿀 수 있다. 기본값은 다음과 같다:

| 검사 | 규칙 |
|---|---|
| rRNA, organelle | contig의 50 % 이상에 걸쳐 identity(서열 일치율) 85 % 이상 |
| host | contig의 50 % 이상이 align됨 (`minimap2 -x asm20`) |
| virus, genome | 100 bp 이상의 BLASTN alignment(서열끼리 맞춘 구간), E-value(우연히 그만한 match가 나올 기대 횟수) 1e-10 이하 |
| virus 단백질, 식물 단백질 | DIAMOND blastx, E-value 1e-10 이하 |
| Centrifuger index (선택) | hit length 60 이상, contig당 배정 최대 5개 (`-k 5`) |

`priority:`는 검사 순서를 정한다. 기본값은 `rrna, organelle, host, virus, centrifuger, kraken2, microbial_organelle, its, euk_markers, protein`이다. reference가 없는 검사는 건너뛴다. `--its-fasta`나 `--euk-markers`를 주면 `marker_cross_check.tsv`가 contig마다 받은 category와 ITS·marker hit의 판단을 나란히 적는다(`concordant`, `discordant`, `marker_only`, `no_marker_hit`).

## 5-stage pipeline: `full-pipeline`

`run`은 다섯 stage 가운데 세 번째다. `full-pipeline`은 raw FASTQ 파일부터 통계까지 다섯 stage를 모두 이어서 돌리며, 각 stage는 따로 쓰는 command이기도 하다:

**1 `preprocess`**

- Command — `preprocess`
- 하는 일 — read trimming(fastp). RNA: rRNA 제거(BBDuk, SortMeRNA)와 host 제거(STAR). DNA: host 제거(Bowtie 2 `--local`)
- `full-pipeline`의 출력 folder — `01_preprocess/`

**2 `classify`**

- Command — `classify-reads`
- 하는 일 — Centrifuger가 core index로 모든 read를 분류한다
- `full-pipeline`의 출력 folder — `02_classify/`

**3 `assemble`**

- Command — `run`
- 하는 일 — unclassified read, assembly, contig category, contig별 read count
- `full-pipeline`의 출력 folder — `03_run/`

**4 `panel`**

- Command — `panel-build`, `panel-quant`, `panel-taxonomy`, `taxa-table` (선택으로 `contig-bin`)
- 하는 일 — 찾은 contig로 만든 panel, 모든 sample의 count, rank(종, 속 같은 분류 단계)마다 classifier의 taxa(분류군)와 합친 table
- `full-pipeline`의 출력 folder — `04_panel/`, `04_quant_em/`, `04_ptx/`, `04_taxa_{G,S}_{lca,em}/`

**5 `stats`**

- Command — `taxa-uncertainty`, `bleed-floor`, `detection`, `da`, `da-robustness`
- 하는 일 — read bootstrap(read를 복원 추출해 다시 계산하는 일), 누출 floor, detection 근거, ANCOM-BC2, robustness
- `full-pipeline`의 출력 folder — `05_taxa_{G,S}_unc/`, `05_bleed_{G,S}*/`, `05_detection_{G,S}/`, `05_da_{G,S}_em_sz/`, `05_rob_{G,S}/`

첫 열은 `--from-stage`와 `--to-stage`에 쓰는 이름이다. 자기 sample 종류에 맞는 설정 template을 쓰고, reference, Centrifuger index와 그 `nodes.dmp`, `names.dmp`, metadata를 채운 다음 실행한다:

```console
# 1. a template for the domain: plant, human, animal or environment
unclassified-meta config --full --domain human > full_pipeline_human.yaml

# 2. all five stages from raw reads
unclassified-meta full-pipeline -c full_pipeline_human.yaml --samples raw_samples.tsv -o full_out

# 3. samples without a host (soil, water, mock community): no host genome is needed
unclassified-meta config --full --domain environment > full_pipeline_env.yaml
unclassified-meta full-pipeline -c full_pipeline_env.yaml --domain environment --mode dna \
  --samples env_samples.tsv -o env_out

# 4. start from reads that are already cleaned
unclassified-meta full-pipeline -c full_pipeline_human.yaml --samples clean_samples.tsv \
  --from-stage classify --to-stage stats -o full_out
```

**`plant` (기본)**

* Host — 필요하다
* 제외하는 lineage — `Viridiplantae,Metazoa`
* 사용 예 — 식물 metagenome과 metatranscriptome

**`human`**

* Host — 필요하다
* 제외하는 lineage — `Metazoa`
* 사용 예 — 사람의 장, 조직, 임상 sample

**`animal`**

* Host — 필요하다
* 제외하는 lineage — `Metazoa`
* 사용 예 — 동물과 가축의 microbiome

**`environment`**

* Host — 필요 없다
* 제외하는 lineage — 없음
* 사용 예 — 토양, 물, 하수, mock community

`full-pipeline`은 `classify.min_hitlen: auto`(또는 `--min-hitlen auto`)일 때에만 `control-reads`와 `control-summary`를 스스로 돌리고, `panel.run_contig_bin: true`일 때에만 `contig-bin`을 돌린다. `classify-audit`와 `effective-abundance`는 `full-pipeline`의 출력 folder에 따로 실행하는 command다. Stage 5에는 `--metadata`와 `--group`(또는 파일의 `stats.metadata`와 `stats.group`), 그리고 R 환경이 필요하다. `--skip-robustness`는 `da-robustness`를 뺀다. Stage 1과 2에는 `environment.yml`에 없는 프로그램이 필요하다. [설치하기](How-to-install.md#선택-사항-stage-1과-2에-쓰는-프로그램)를 본다.

처음 두 stage만 따로 돌리는 명령은 다음과 같다:

```console
unclassified-meta preprocess --mode dna --samples raw.tsv --host-index host_bt2_prefix -t 16 -o 01_preprocess
unclassified-meta classify-reads --samples 01_preprocess/samplesheet.clean.tsv \
  --centrifuger-db cfr_core_nt -k 5 --min-hitlen 28 -t 16 -o 02_classify
```

`preprocess`는 `clean_reads/`, `samplesheet.clean.tsv`, `preprocess_summary.tsv`를 쓴다. `classify-reads`는 `reports/*.cfr.tsv`, `samplesheet.classified.tsv`(`run`의 입력), `reports.tsv`(`taxa-table --reports`의 입력), `classify_summary.tsv`를 쓴다. 다섯 stage의 slide는 [그림으로 보는 알고리즘](Algorithms.md)에서 시작한다.

## cluster(Slurm)에서 실행

```console
#!/bin/bash
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=2-00:00:00
eval "$(micromamba shell hook --shell bash)"
micromamba activate unclassified_meta
unclassified-meta run --samples samples.tsv --refs /path/refs --host myhost=/path/host_genome.fa \
    --mode rna -t 16 --memory 60 -o results
```

`--memory`는 Slurm에 요청한 메모리보다 조금 낮게 잡고, cluster에 필요한 partition과 account 줄을 더한다. 규모를 가늠하자면, read pair 200,000개짜리 sample 3개를 전체 reference와 1 Gb host genome으로 돌렸을 때 3분이 걸렸고 peak는 6.0 GB였다.

다음: [출력 설명](Outputs-explained.md).
