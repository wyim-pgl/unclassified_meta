[홈](Home.md) · [English](../Tools.md) · [설치](How-to-install.md) · [Reference 자동 다운로드](How-to-get-references.md)

## 어떤 도구를 설치할까?

**[시료 3개 예제](Quick-start.md)는 3단계부터 시작한다.** 예제에서는 read(시퀀싱으로 읽은 서열)별 분류 결과와 작은 reference(비교 기준 서열)를 직접 만든다. 기본 환경만 있으면 되고 전처리 도구나 R을 추가로 설치할 필요가 없다.

| 가진 자료 | 시작점 |
|---|---|
| 원본 FASTQ | 1단계에서 먼저 품질을 확인하고 숙주 서열을 걸러 낸다. |
| 전처리를 마친 FASTQ | `--from-stage classify`로 2단계부터 실행한다. |
| FASTQ와 read별 분류 결과 | `run` 또는 `--from-stage assemble`로 3단계부터 실행한다. |
| read ID가 없는 요약표 | `taxa-table`로 집계한다. 미분류 read를 꺼내려면 개별 ID가 필요하다. |

`command -v fastp bbduk.sh sortmerna STAR centrifuger penguin`은 실행 파일이 어디 있는지 확인한다. 경로가 나오면 현재 환경에서 그 명령을 찾을 수 있다는 뜻이다. 분석을 시작하거나 DB까지 검사하는 명령은 아니다.

## 1단계. 원본 read에서 무엇을 걸러 내나?

숙주와 rRNA reference가 있는 RNA 시료는 **fastp → BBDuk → SortMeRNA → STAR**, 숙주가 있는 DNA 시료는 **fastp → Bowtie 2** 순서다. 숙주가 없는 `environment` 시료는 숙주 제거를 생략할 수 있다.

| 도구 | 입력에서 무엇을 골라 다음으로 넘기나? |
|---|---|
| `fastp` | 품질이 낮은 끝부분을 자르고 품질이나 복잡도가 낮은 read를 걸러 낸다. 남은 FASTQ를 다음 단계로 보낸다. |
| BBDuk (`bbmap`의 `bbduk.sh`) | RNA read에서 rRNA(리보솜 RNA)와 일치하는 짧은 서열을 먼저 찾는다. 통과한 read만 SortMeRNA에 넘긴다. |
| `sortmerna` | 남은 read를 rRNA reference에 정렬해 한 번 더 검사한다. 일치하지 않은 read를 남긴다. |
| `STAR` | RNA read가 숙주 유전체의 여러 exon(전사 뒤 이어지는 구간)에 걸쳐 있어도 정렬한다. 숙주에 정렬되지 않은 read를 남긴다. |
| `bowtie2`와 `samtools` | DNA를 숙주에 정렬하고 남은 read를 FASTQ로 꺼낸다. 선택한 경우 Bowtie 2로 세포소기관 서열도 제거한다. |

RNA에서 rRNA reference를 지정하면 BBDuk과 SortMeRNA가 차례로 작동한다. `preprocess.skip_bbduk`과 `preprocess.skip_sortmerna`로 각각 생략할 수 있다. `01_preprocess/preprocess_summary.tsv`에서 몇 개가 남았는지, `samplesheet.clean.tsv`에서 어느 파일이 다음 단계로 넘어가는지 확인한다.

## 2단계. 각 read를 어디에 배정하나?

`centrifuger`는 전처리한 read를 core index(분류용 검색 DB)와 비교한다. `02_classify/reports/*.cfr.tsv`에는 read별 후보가, `reports.tsv`에는 분류 파일 목록이, `samplesheet.classified.tsv`에는 FASTQ와 분류 파일의 짝이 기록된다. 분류 기준을 통과하지 못한 read는 조립으로 넘어간다.

Kraken2, Centrifuge 또는 Centrifuger로 이미 분류했다면 [FASTQ와 짝을 맞추고](How-to-prepare-input.md) `run`을 쓴다. Kraken2로 조립 서열을 추가 검사할 수도 있다. Bracken과 `centrifuger-quant`는 [비교 대상](Benchmarks.md#zymo)이다. 정량에는 프로그램 자체의 EM을 쓴다.

## 3단계. 미분류 read로 무엇을 찾나?

| 도구 | 역할과 결과 |
|---|---|
| `seqtk` | 일부만 조립할 때 쓸 read를 뽑는다. 미분류 원본 전체는 `unclassified_reads/`에 남는다. |
| `penguin` (`plass`에 포함된 PenguiN) | 짧은 DNA read를 이어 contig(조립 서열)를 만든다. 자동 선택 시 합친 입력이 5천만 read 또는 read 쌍 이하일 때 쓴다. |
| MEGAHIT, metaSPAdes | DNA 입력이 5천만 개를 넘으면 MEGAHIT을 자동 선택한다. 둘 다 직접 지정할 수 있다. |
| rnaSPAdes | RNA에서 자동으로 쓰는 조립 도구다. 결과 서열은 `contigs/contigs.fa`에 모인다. |
| `minimap2` | 조립된 contig와 숙주 유전체를 대조해 조립 단계까지 남은 숙주 서열을 찾는다. |
| BLAST+ | `makeblastdb`로 검색 DB를 만들고 `blastn`으로 rRNA, 세포소기관, 바이러스 등과 대조한다. `tblastx`는 선택한 경우 번역 서열을 비교한다. |
| DIAMOND | contig를 번역한 뒤 단백질 DB와 비교한다. 단백질이 일치해도 종 이름은 불확실할 수 있다. |
| Bowtie 2 | 조립에 쓴 read를 contig에 다시 정렬한다. 시료별 집계가 [Sankey 그림](Outputs-explained.md#sankey)에 들어간다. |

## 4단계. 두 번 세지 않고 합치려면?

`panel-build`는 선택한 서열을 feature(정량 단위)로 묶고 잘못 배정될 수 있는 서열을 decoy(경쟁 서열)로 넣는다. `seqkit` 또는 `samtools faidx`로 서열을 꺼내고 Bowtie 2로 미분류 read를 panel(정량용 서열 모음)에 정렬한다. 필요하면 Centrifuger로 feature에 분류군을 연결한다. `taxa-table`이 두 결과를 합치는 과정은 [fragment 30개 계산 예제](Read-assignment.md)에서 볼 수 있다.

## 5단계. 그룹 간 차이가 있는가?

수만 필요하면 `--to-stage panel`에서 멈춘다. 반복 시료와 그룹 정보가 있으면 R에서 [ANCOM-BC2, ALDEx2와 LinDA](Differential-abundance.md#세-방법을-쓰는-이유)를 실행한다. Python은 표와 보고서를 만들고 Plotly는 HTML 그림을 그린다. Kaleido를 설치하면 Sankey 그림의 PNG도 저장된다.

선택형 Rust 도구는 fragment 집계(`um-fragments`), 정렬 요약(`um-paf`), EM 계산(`--engine native`를 쓸 때 `um-em`)을 맡는다. [실행 시간 비교](Benchmarks.md#실행-시간)와 [출력 파일 찾기](Outputs-explained.md)를 참고한다.
