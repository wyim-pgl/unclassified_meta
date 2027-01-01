# 방법

## 쉬운 말로 본 원리

각 sample을 jigsaw puzzle 조각(read)이 든 상자라고 생각한다. classifier(read를 분류군에 배정하는 프로그램)는 자기 그림책(database)에 맞는 조각을 이미 제자리에 놓았다. `unclassified-meta`는 남은 조각을 이어 더 큰 조각판(contig, read를 이어 붙여 만든 서열)으로 만든다. 큰 조각판은 조각 하나보다 훨씬 알아보기 쉽기 때문이다. 그다음 각 조각판을 정해진 순서대로 알려진 그림과 비교한다: ribosomal RNA, host(숙주) genome, virus, 다른 생물, 식물 단백질. 마지막으로 남은 조각 하나하나가 어느 조각판에 속하는지 되짚는다. 그러면 각 sample의 정체 모를 read 가운데 virus, host, 세균 등이 차지하는 비율이 나온다.

## 단계

```mermaid
flowchart TB
    A["Your reads (FASTQ)<br/>+ Kraken2 / Centrifuge per-read output"] --> B["1 Extract unclassified reads"]
    B --> C["2 Subsample<br/>1,000,000 read pairs per sample (default) or all"]
    C --> D["3 Pool all samples"]
    D --> E["4 Assemble into contigs<br/>RNA: rnaSPAdes / DNA: PenguiN"]
    E --> F["5 Keep contigs of 300 bp or more"]
    F --> G{"6 Identify each contig<br/>(first match wins)"}
    G -->|"a BLASTN"| G1["rRNA"]
    G -->|"b BLASTN (optional)"| G2["organelle genomes"]
    G -->|"c minimap2"| G3["host genome(s)"]
    G -->|"d BLASTN + DIAMOND blastx"| G4["virus"]
    G -->|"e Centrifuger, then Kraken2 (both optional)"| G5["bacteria / fungi / human / ..."]
    G -->|"f DIAMOND blastx"| G6["plant protein"]
    G -->|"no match"| G7["unclassified contig"]
    G1 & G2 & G3 & G4 & G5 & G6 & G7 --> H["7 Align each sample's reads back to the contigs (Bowtie 2)"]
    H --> I["8 Tables, bar chart, Sankey diagrams, report"]
```

**1. Extract(추출).** classifier가 unclassified로 표시한 read를 `unclassified_reads/`에 쓴다. Kraken2에서는 `U` 줄이고, Centrifuge와 Centrifuger에서는 taxon(분류군)이 없는 read, 그리고 `--min-score`나 `--min-hitlen`을 주었을 때 배정이 모두 그 threshold(기준값)에 못 미치는 read다.

**2. Subsample(일부만 뽑기).** 기본값으로 sample당 read pair 1,000,000개를 무작위로 뽑는다. seed를 고정하므로 다시 돌려도 같은 read가 뽑힌다.

**3. Pool(합치기).** 모든 sample의 read를 한데 모은다. 그러면 모든 sample이 같은 contig를 공유하므로 sample끼리 비교할 수 있다.

**4. Assemble(이어 붙이기).** 겹치는 read를 이어 contig로 만든다. RNA-seq에는 rnaSPAdes, DNA에는 PenguiN을 쓴다(`--assembler`로 MEGAHIT이나 metaSPAdes를 고를 수 있다).

**5. Filter(걸러 내기).** 300 bp보다 짧은 contig는 버린다. 너무 짧아서 정체를 믿을 만하게 가릴 수 없다.

**6. Identify(정체 확인).** 각 contig를 정해진 순서대로 검사하고, **처음** 통과한 검사의 label을 붙인다. host genome을 virus보다 먼저 검사하므로 host 유전자가 virus로 세어지는 일은 없다.

**7. Count(세기).** 각 sample의 read를 contig에 다시 align한다. read는 자기 contig의 label을 받고, 어느 contig에도 align되지 않는 read는 `not_assembled`가 된다. read pair 하나는 한 번만 센다. mate(pair의 한쪽 read) 1이 맞은 contig에 세고, mate 2만 맞았으면 mate 2의 contig에 센다. contig가 아니라 read를 세는 것이 중요하다. 양이 많은 virus는 read는 아주 많이 내지만 contig는 몇 개밖에 내지 않는다.

**8. Report(보고).**

## BLAST와 DIAMOND를 쓰는 단계

| 검사 | 프로그램 | 비교 대상 |
|---|---|---|
| rRNA | BLASTN (`dc-megablast`) | 식물 rRNA: SILVA 138.2와 Rfam 5.8S |
| organelle (선택) | BLASTN (`dc-megablast`) | 사용자의 plastid와 mitochondria genome |
| host | minimap2 (`-x asm20`) | 사용자의 host genome |
| virus | BLASTN (`dc-megablast`)과 DIAMOND blastx | RefSeq virus genome; RefSeq virus 단백질 |
| virus, 사용자 자체 set (선택) | BLASTN, `--tblastx`를 주면 TBLASTX도 | `--extra-virus-fasta`로 준 FASTA |
| viroid와 작은 원형 RNA (선택) | BLASTN (`-task blastn`, 80 bp 이상) | `--viroid`로 준 FASTA |
| 다른 생물 (선택) | Centrifuger (hit length 60 이상), 그다음 Kraken2 | Centrifuger index (`--centrifuger-db`); Kraken2 database (`--kraken2-db`) |
| 식물 단백질 | DIAMOND blastx (`--sensitive`) | Swiss-Prot Viridiplantae, 주어졌다면 host proteome(단백질 전체)도 |

BLAST+와 DIAMOND는 환경과 함께 설치된다. 공개 BLAST database는 필요 없다. database는 reference 파일로 local에서 만든다.

TBLASTX는 RefSeq virus genome 전체에는 돌리지 않는다. contig 수천 개에 쓰기에는 너무 느리기 때문이다. 먼 친척 virus는 virus 단백질에 대한 DIAMOND blastx가 대신 찾는다.

## 알아 둘 두 가지

**단백질로만 찾은 virus.** virus 단백질과는 맞지만 virus genome과는 맞지 않는 contig는, 더 잘 맞는 식물 단백질이 없을 때만 `virus`로 부른다. giant virus가 비슷한 유전자를 가졌다는 이유로 host 유전자를 virus로 부르는 일을 막기 위해서다.

**rRNA reference는 식물 전용이다.** 녹색식물의 핵, plastid, mitochondria rRNA와 Rfam 5.8S 서열 전부가 들어 있다. 세균, 곰팡이, 동물 rRNA는 일부러 뺐다. 그래서 그런 contig는 virus, Centrifuger, Kraken2, 단백질 검사를 그대로 받을 수 있다.

## 백분율이 말하는 것과 말하지 않는 것

* 백분율은 **read**의 비율이며, 따로 밝히지 않으면 unclassified read 중의 비율이다(bar chart의 panel B와 Sankey diagram은 전체 read도 보여 준다).
* label은 **가장 가까운 알려진 reference**의 이름이다. identity(서열 일치율)가 낮으면 그 reference의 친척이다.
* RNA-seq에서 비율은 그 group에서 나온 RNA의 양이다. 이 양은 생물이 얼마나 많은지와 얼마나 활발한지에 함께 달려 있다. DNA shotgun read에서는 genome의 풍부도에 더 가깝다.
* `unclassified`와 `not_assembled`는 이 분석 뒤에도 여전히 모르는 부분이다.

## `run`의 앞과 뒤: 다섯 stage

`run`은 다섯 stage 가운데 세 번째다. Stage 1(`preprocess`)은 read를 trimming하고 rRNA read와 host read를 없애며, stage 2(`classify-reads`)는 Centrifuger로 모든 read를 분류한다. Stage 4는 `run`이 정체를 밝힌 contig로 panel(정량 대상 서열과 decoy를 모은 reference)을 만들고, 각 시료의 미분류 read 전체를 panel에 맞춰 센다. 이 수를 [분류기 결과와 합친다](Read-assignment.md). 여러 후보에 맞는 read는 EM(여러 후보에 맞는 read를 추정 비율로 나누는 반복 계산)으로 나눈다. Stage 5는 sample group 사이의 차이를 검정한다(ANCOM-BC2, 그리고 robustness 확인용으로 ALDEx2와 LinDA). `full-pipeline`은 다섯 stage를 이어서 돌린다. [실행 방법과 옵션 선택](How-to-run-and-choose-options.md#5-stage-pipeline-full-pipeline)과 [Differential abundance](Differential-abundance.md)를 본다. 알고리즘마다 작은 예제로 그린 slide는 [그림으로 보는 알고리즘](Algorithms.md)에 있다.

## 프로그램

[도구마다 입력, 출력과 필요한 상황을 확인한다](Tools.md).

rnaSPAdes와 metaSPAdes(SPAdes), PenguiN, MEGAHIT, BLAST+, DIAMOND, minimap2, Bowtie 2, SAMtools, seqtk, seqkit, Kraken2, Centrifuger. Stage 1에는 fastp, BBDuk, SortMeRNA, STAR, stage 5에는 ANCOM-BC2, ALDEx2, LinDA(MicrobiomeStat), MaAsLin 3. 인용할 문헌은 [tool references](../Reference.md#14-tools-and-citations) 끝에 있다.
