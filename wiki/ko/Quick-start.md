## 목차
* [소개](#소개)
* [설치](#설치)
* [따라 하기 예제](#따라-하기-예제)
   - [1단계. 예제 자료 만들기](#1단계-예제-자료-만들기)
   - [2단계. 어떤 sample이 인식되는지 확인하기](#2단계-어떤-sample이-인식되는지-확인하기)
   - [3단계. pipeline 실행하기](#3단계-pipeline-실행하기)
   - [4단계. report 열기](#4단계-report-열기)
   - [5단계. 내 자료 돌리기](#5단계-내-자료-돌리기)
* [결과 설명](#결과-설명)
* [심화 주제](#심화-주제)
* [실제 사례](#실제-사례)

## 소개

Kraken2, Centrifuge, Centrifuger 같은 classifier(read를 분류군에 배정하는 프로그램)는 read 하나하나를 reference database와 비교한다. database에 없는 생물이나 database의 서열과 너무 다른 생물에서 온 read는 *unclassified*로 남는다. 식물 RNA-seq나 metagenome 자료에서는 이렇게 정체를 모르는 부분이 read의 대부분일 수도 있다.

`unclassified-meta`는 이 read를 받아 무엇인지 밝힌다.

* 모든 sample의 unclassified read를 **뽑아** FASTQ 파일로 저장한다.
* 모든 sample의 read를 **이어 붙여** 더 긴 서열(contig)을 만든다.
* contig마다 정체를 **확인한다**. 순서는 정해져 있다: 식물 rRNA, organelle(엽록체와 미토콘드리아), host(숙주) genome, virus, 그 밖의 생물(Centrifuger와 Kraken2, 둘 다 선택 사항), 식물 단백질.
* sample마다 각 정체에 속하는 read가 몇 개인지 **센다**.
* table, 막대 그래프, Sankey diagram(흐름의 크기를 띠 너비로 나타낸 그림), HTML report 하나를 쓴다.

RNA-seq(`--mode rna`, rnaSPAdes로 assembly(read를 이어 붙여 contig를 만드는 일))와 DNA shotgun read(`--mode dna`, PenguiN으로 assembly)를 받고, paired-end(양쪽 끝을 읽은 read 쌍)와 single-end(한쪽만 읽은 read)를 모두 받는다.

이 페이지는 그 첫 부분인 `run` command를 다룬다. 다른 command는 찾은 생물을 sample마다 세고 sample group 사이의 차이를 검정한다([Differential abundance](Differential-abundance.md)). `full-pipeline`은 raw read(아직 처리하지 않은 read)부터 전체를 이어서 돌린다([실행과 옵션 선택](How-to-run-and-choose-options.md#5-stage-pipeline-full-pipeline)).

### 인용

아직 논문은 없다. 저장소 <https://github.com/wyim-pgl/unclassified_meta>와 pipeline(여러 단계를 이은 처리 흐름)이 실행하는 도구들을 인용해 주기 바란다. 도구 목록은 [Reference](../Reference.md) 끝에 있다.

## 설치

Linux, [micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html), 빈 디스크 약 10 GB, 메모리 16 GB가 필요하다.

```console
git clone https://github.com/wyim-pgl/unclassified_meta.git
cd unclassified_meta
git rev-parse --short HEAD
eval "$(micromamba shell hook -s bash)"
micromamba create -y -f environment.yml
micromamba activate unclassified_meta
python -m pip install -e .
unclassified-meta --version
```

마지막 명령은 버전 `0.1.0`을 출력한다. 어느 단계든 실패하면 [설치하기](How-to-install.md)를 본다.

## 따라 하기 예제

저장소에 작은 인공 자료가 들어 있어서, reference를 내려받지 않고도 몇 분 안에 전체를 시험해 볼 수 있다. 이 자료에는 "host" genome 하나, "virus" 둘, "세균" 하나, 식물 유전자 하나, rRNA 하나가 있고 sample은 셋이다.

| Sample | Read | Classifier 출력 |
|---|---|---|
| S1 | paired-end | Kraken2 |
| S2 | paired-end | Centrifuge |
| S3 | single-end | 없음(모든 read를 unclassified로 다룬다) |

환경을 활성화한 상태로 `unclassified_meta` 폴더에서 명령을 실행한다.

#### 1단계. 예제 자료 만들기

```console
python tests/make_synthetic.py example
```

그러면 `example/` 폴더가 생긴다.

```console
$ ls example example/reads
example:
host.fa  reads  refs

example/reads:
S1.kraken2  S1_R1.fastq.gz  S1_R2.fastq.gz  S2.centrifuge  S2_R1.fastq.gz  S2_R2.fastq.gz  S3.fastq.gz
```

`example/refs`는 실제 자료용으로 `download-refs`가 만드는 폴더와 구조가 같고, 크기만 아주 작다.

#### 2단계. 어떤 sample이 인식되는지 확인하기

```console
$ unclassified-meta detect --input-dir example/reads -o example_out
sample  R1              R2              classifier output  classifier
S1      S1_R1.fastq.gz  S1_R2.fastq.gz  S1.kraken2         kraken2
S2      S2_R1.fastq.gz  S2_R2.fastq.gz  S2.centrifuge      centrifuge
S3      S3.fastq.gz     -               -                  none
wrote example_out/samplesheet.detected.tsv
```

한 줄이 sample 하나다. 차례로 sample 이름, read 파일(`R2` 열의 `-`는 single-end라는 뜻이다), classifier 파일, 인식된 classifier다. sample이 빠졌거나 짝이 잘못 지어졌으면 파일 이름을 고친다. 이름 규칙은 [입력 준비하기](How-to-prepare-input.md)에 있다.

#### 3단계. pipeline 실행하기

```console
unclassified-meta run --input-dir example/reads --refs example/refs \
    --host testhost=example/host.fa --mode rna -t 4 --memory 8 --subsample all -o example_out
```

1분이 채 걸리지 않는다. log(`example_out/logs/pipeline.log`)에는 모든 단계와 실행한 모든 프로그램이 나온다. 시각 표시와 프로그램의 `RUN` 줄을 빼면 다음과 같다.

```console
INFO extract unclassified reads: S1 (kraken2)
INFO extract unclassified reads: S2 (centrifuge)
INFO extract unclassified reads: S3 (none)
INFO assembler rnaspades, 17506 pooled reads (pairs counted once), estimated peak memory 5.1 GB
INFO contigs >= 300 bp: example_out/contigs/contigs.fa
INFO layer rrna      rRNA                        1 contigs
INFO layer host      host:testhost               1 contigs
INFO layer virus     virus                       2 contigs
INFO layer protein   protein                     1 contigs
INFO done: example_out/report.html
```

`--host NAME=FASTA`는 host genome과 그 짧은 이름을 준다. `--subsample all`은 모든 read를 쓴다. 실제 자료에서는 기본값이 sample당 read pair 1,000,000개다.

#### 4단계. report 열기

`example_out/report.html`을 브라우저로 연다. 주 table은 `example_out/tables/read_category_by_sample.tsv`다. 아래 값은 각 sample의 unclassified read에서 차지하는 백분율이다.

| Category (%) | S1 | S2 | S3 |
|---|---:|---:|---:|
| Host | 16.6 | 11.4 | 21.3 |
| Viral | 74.6 | 82.1 | 65.7 |
| Protein | 5.0 | 3.4 | 3.6 |
| rRNA | 3.3 | 2.6 | 1.8 |
| Unclassified contig | 0.5 | 0.5 | 3.0 |
| Not assembled | 0.0 | 0.0 | 4.7 |

실행하면 같은 숫자를 그림으로도 그린다.

![예제의 막대 그래프](../figures/example_read_categories/example_read_categories.png)

보고서의 [DAG와 Sankey 읽기](Outputs-explained.md#sankey)를 따라 S1의 74.6%가 미분류 6,030쌍 중 4,500쌍임을 확인한다. [도구별 역할](Tools.md)과 [Reference 자동 다운로드](How-to-get-references.md)는 내 시료로 넘어갈 때 참고한다.

![예제의 Sankey diagram](../figures/example_sankey/example_sankey.png)

Virus A는 genome이 reference에 있어서 BLASTN으로 찾는다. Virus B는 비슷한 genome이 reference에 없고 비슷한 단백질만 있어서 DIAMOND blastx로 찾는다. S3에는 classifier 출력이 없으므로 "세균" read가 unclassified로 남는다. 세균 reference를 주지 않았기 때문에 이 read는 unclassified contig가 되거나 not assembled로 끝난다.

#### 5단계. 내 자료 돌리기

실제 reference를 한 번 내려받는다(내려받는 양 약 0.5 GB, 디스크에서 1.3 GB, 5-20분).

```console
unclassified-meta download-refs --outdir refs --threads 8
```

FASTQ 파일과 classifier의 read별 출력 파일을 한 폴더에 넣고 다음을 실행한다.

```console
unclassified-meta detect --input-dir reads -o results
unclassified-meta run --input-dir reads --refs refs --host myhost=host_genome.fa \
    --mode rna --threads 16 --memory 64 -o results
```

DNA shotgun read에는 `--mode dna`를 쓴다. assembly 없이 unclassified read만 FASTQ 파일로 받고 싶으면 다음을 실행한다.

```console
unclassified-meta extract --input-dir reads -o results
```

파일은 `results/unclassified_reads/`에 쓰인다.

## 결과 설명

* `report.html`: table, 막대 그래프, Sankey diagram으로 가는 링크를 담은 한 페이지.
* `unclassified_reads/`: 모든 sample의 unclassified read, FASTQ 형식. 분석에 subsample(read 일부만 뽑은 것)을 썼더라도 여기에는 전부 들어 있다.
* `tables/read_category_by_sample.tsv`: 각 sample의 unclassified read가 category별로 차지하는 비율. 이것이 주 결과다.
* `tables/reference_by_sample.tsv`: contig와 가장 가까운 reference(예: virus 이름)와 방법별 평균 identity(서열 일치율). 염기 서열 identity가 70-85 %이면 그 virus 자체가 아니라 그 virus의 근연종이라는 뜻이다.
* `tables/contig_category.tsv`: contig 하나에 한 행. 그 contig를 확인한 검사도 적혀 있다.
* `figures/`: 막대 그래프(PNG와 PDF)와 Sankey diagram(HTML).
* `contigs/contigs.fa`: assembly로 만든 contig.

모든 파일의 설명은 [출력 설명](Outputs-explained.md)에 있다.

## 심화 주제

* [설치하기](How-to-install.md)
* [Reference 받기](How-to-get-references.md)
* [입력 준비하기](How-to-prepare-input.md)
* [실행과 옵션 선택](How-to-run-and-choose-options.md)
* [Method](Method.md)
* [Differential abundance](Differential-abundance.md)
* [그림으로 보는 알고리즘](Algorithms.md)
* [문제 해결과 FAQ](Troubleshooting-FAQ.md)

## 실제 사례

선인장(*Opuntia cochenillifera*) RNA-seq, sample 셋: 선인장 genome에 맞지 않은 read pair 가운데 Kraken2가 분류한 것은 0.5-1.3 %였고, `unclassified-meta`는 나머지의 93.7-96.7 %를 식물 virus로 배정했다. [실제 사례](Real-world-examples.md)를 본다.
