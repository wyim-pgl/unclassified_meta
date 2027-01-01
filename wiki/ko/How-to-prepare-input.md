# 입력 준비하기

sample마다 다음이 필요하다.

* **read**: paired-end(양쪽 끝을 읽은 read 쌍)의 `R1`, `R2` FASTQ 파일, 또는 single-end(한쪽만 읽은 read) FASTQ 파일 하나. gzip으로 압축했든 아니든 된다.
* **선택 사항으로 classifier(read를 분류군에 배정하는 프로그램)의 read별 출력**. 요약 report가 아니라 read 하나에 한 줄씩 적힌 파일이다.

* **Kraken2** `kraken2 --output sample.kraken2 ...`<br>
  줄이 `C`(classified) 또는 `U`(unclassified)로 시작한다
* **Centrifuge** `centrifuge -S sample.centrifuge ...`<br>
  열은 `readID seqID taxID score ...`
* **Centrifuger** `centrifuger ... > sample.cfr`<br>
  Centrifuge와 같은 열

classifier에 넣었던 바로 그 FASTQ 파일을 쓴다. classifier를 trimming한 read로 돌렸다면 trimming한 read를 준다. FASTQ 파일에는 classifier 출력에 있는 read가 빠짐없이, 그것만 들어 있어야 한다. 실행할 때 이것을 확인하고, 다르면 멈춘다.

**classifier 출력이 없는가?** 이미 unclassified인 read를 준다. 예를 들면 Kraken2 `--unclassified-out`으로 나온 파일이나 host(숙주) genome에 맞지 않은 read다. 이때는 모든 read를 unclassified로 다룬다.

## 방법 A. 폴더 하나 (sample sheet 없이)

모든 파일을 이름을 맞춰 한 폴더에 넣는다.

```
reads/
  leaf1_R1.fastq.gz   leaf1_R2.fastq.gz   leaf1.kraken2        paired + Kraken2 output
  leaf2_1.fq.gz       leaf2_2.fq.gz       leaf2.centrifuge     paired + Centrifuge output
  root1.fastq.gz                          root1.cfr            single-end + Centrifuger output
  soil1_R1.fastq.gz   soil1_R2.fastq.gz                        no classifier output: all reads are used
```

인식되는 이름은 다음과 같다.

| 파일 | 인식되는 끝부분 |
|---|---|
| Read | `NAME_R1` / `NAME_R2`, `NAME_1` / `NAME_2`, `NAME.R1` / `NAME.R2`, `NAME_R1_001` (Illumina), 확장자는 `.fastq`, `.fq`, `.fastq.gz`, `.fq.gz` |
| Kraken2 출력 | `NAME.kraken`, `NAME.kraken2`, `NAME.kraken.out`, `NAME.kraken2.out`, `NAME.k2` |
| Centrifuge 출력 | `NAME.centrifuge`, `NAME.centrifuge.out` |
| Centrifuger 출력 | `NAME.cfr`, `NAME.centrifuger`, `NAME.centrifuger.out` |

report 파일(백분율 요약)은 알아보고 무시한다.

오래 걸리는 실행을 시작하기 전에 무엇이 인식되었는지 꼭 확인한다.

```console
unclassified-meta detect --input-dir reads -o results
```

sample마다 한 줄을 출력하고 `results/samplesheet.detected.tsv`를 쓴다. 그다음 같은 폴더로 실행한다.

```console
unclassified-meta run --input-dir reads --refs refs --host myhost=host_genome.fa -o results
```

## 방법 B. sample sheet

파일이 여러 폴더에 흩어져 있거나 이름이 위 규칙을 따르지 않으면 sample sheet(sample별 파일 경로를 적은 표)를 쓴다. header가 있고 tab으로 구분한 파일이다.

```
sample	r1	r2	classifier_output	classifier
leaf1	reads/leaf1_R1.fastq.gz	reads/leaf1_R2.fastq.gz	reads/leaf1.kraken2	kraken2
leaf2	reads/leaf2_1.fq.gz	reads/leaf2_2.fq.gz	reads/leaf2.centrifuge	centrifuge
root1	reads/root1.fastq.gz	.	reads/root1.cfr	centrifuger
soil1	reads/soil1_R1.fastq.gz	reads/soil1_R2.fastq.gz	.	none
```

* `r2`, `classifier_output`, `classifier`는 `.`이거나 비워 둘 수 있다.
* `classifier`는 `kraken2`, `centrifuge`, `centrifuger`, `none` 가운데 하나다.
* 상대 경로는 sheet가 있는 폴더를 기준으로 한다.
* sample 이름에는 영문자, 숫자, `.`, `_`, `-`를 쓸 수 있다. 점으로만 된 이름은 받지 않는다.

```console
unclassified-meta run --samples samples.tsv --refs refs --host myhost=host_genome.fa -o results
```

`detect`가 쓰는 파일이 바로 이 형식이다. 그래서 sheet를 만드는 가장 쉬운 방법은 `detect`를 실행하고 그 출력을 고치는 것이다.

## 흔한 실수

* **read별 출력이 아니라 report를 주었다.** 실행은 `not Kraken2 per-read output ... pass the --output file, not the --report file`을 내고 멈춘다. Kraken2를 `--output sample.kraken2`로 다시 돌린다. `--report`는 함께 붙여도 된다.
* **FASTQ 파일과 classifier 출력에 든 read가 같지 않다.** 실행은 `N FASTQ records, but the classifier output has M reads` 또는 `the FASTQ read IDs are not the reads of the classifier output`을 내고 멈춘다. classifier에 넣었던 FASTQ 파일을 쓴다.
* **R1과 R2의 순서가 같지 않다.** 실행은 `mate files out of sync at record N` 또는 `hold different numbers of records: the mate files are not in sync`를 내고 멈춘다.
* **Kraken2에 score threshold(기준값)를 주었다.** `--min-score`와 `--min-hitlen`은 Centrifuge와 Centrifuger 출력에만 쓴다. Kraken2 sample이 있으면 실행이 멈춘다. 대신 분류할 때 `kraken2 --confidence`를 쓴다.

classifier 출력 없이 raw read(아직 처리하지 않은 read)에서 시작하려면 [5-stage pipeline](How-to-run-and-choose-options.md#5-stage-pipeline-full-pipeline)을 본다. `preprocess`와 `classify-reads`가 정리한 read와 Centrifuger의 read별 파일을 만들고, 각각 위 형식의 sample sheet도 함께 쓴다.

다음: [실행과 옵션 선택](How-to-run-and-choose-options.md).
