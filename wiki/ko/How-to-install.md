# 설치하기

**예제는 기본 환경만 있으면 된다.** 원본 RNA는 fastp → BBDuk → SortMeRNA → STAR로 전처리한다. 숙주가 있는 DNA에는 fastp와 Bowtie 2를 쓴다. `centrifuger`는 2단계의 read 분류, `penguin`은 3단계의 DNA 조립 도구다. [도구별 입력과 생략 조건](Tools.md) · [Reference 자동 다운로드](How-to-get-references.md)

SIF가 있으면 [Singularity 실행 안내](Singularity.md)에서 바로 시작한다.

인터넷이 되는 Linux 컴퓨터나 cluster(여러 대의 계산 서버) 로그인 계정, 소프트웨어와 reference를 둘 빈 디스크 약 10 GB, 메모리 16 GB 이상이 필요하다. 모든 것은 micromamba로 환경(프로그램을 모아 설치한 독립 공간) 하나에 설치한다. 시스템 전체에 설치하는 것은 없다. differential abundance(group 사이의 풍부도 차이 검정)에는 따로 둔 두 번째 R 환경이 필요하다(아래).

## 1단계. micromamba 설치

`micromamba --version`이 이미 버전을 출력하면 이 단계는 건너뛴다.

[설치 절차](../Reference.md#2-install-step-by-step)에 따라 Linux 또는 WSL2에 Git과 micromamba를 설치한다.

```console
micromamba --version
```

## 2단계. 코드 받기

```console
git clone https://github.com/wyim-pgl/unclassified_meta.git
cd unclassified_meta
git rev-parse --short HEAD
```

## 3단계. 환경 만들기

```console
eval "$(micromamba shell hook -s bash)"
micromamba create -y -f environment.yml
micromamba activate unclassified_meta
```

5-20분 걸린다. `environment.yml`은 기본 도구를 설치한다. Centrifuger와 전처리 프로그램 설치 방법은 아래에 있다.

* SPAdes 4.0.0 (rnaSPAdes, metaSPAdes), PenguiN (package `plass`), MEGAHIT 1.2.9<br>
  assembly(read를 이어 붙여 contig를 만드는 일)
* BLAST+ 2.16.0<br>
  rRNA, organelle(엽록체와 미토콘드리아), virus genome, viroid 검사
* DIAMOND 2.1.10<br>
  virus 단백질과 식물 단백질 검사
* minimap2 2.28<br>
  host(숙주) genome 검사
* Bowtie 2 2.5.4, samtools 1.21<br>
  read를 contig(read를 이어 붙여 만든 서열)와 panel에 다시 맞추기
* seqtk 1.4, seqkit 2.9.0<br>
  조립용 read 일부를 뽑는 일과 panel에 쓸 서열 추출
* Kraken2 2.1.3<br>
  contig의 선택 검사
* Python 3.11과 pandas, numpy, matplotlib, plotly, pyyaml, pytest<br>
  table, 그림, report, 시험

Linux x86-64에서 PenguiN이 `Kmer matching step died`로 멈춘다면 [공식 실행 파일 사용법](Troubleshooting-FAQ.md#penguin)을 확인한다.

## 4단계. 명령 설치

```console
python -m pip install -e .
unclassified-meta --version
```

마지막 명령은 `0.1.0`을 출력한다.

## 5단계. 설치 시험

```console
python -m pytest -q -rs tests/test_e2e.py
```

이 시험은 작은 인공 자료를 만들고 그 자료로 `run` 전체를 RNA mode와 DNA mode에서 돌린다. 내려받을 것은 없고 1분쯤 걸린다. 시험 6개가 모두 통과해야 한다. 파일 이름 없이 `pytest -q`만 주면 시험 전체를 돌리며 35-40분쯤 걸린다. R 환경, Rust helper(Python이 불러 쓰는 별도 실행 파일), 선택 프로그램이 필요한 시험은 그 부분이 설치되어 있지 않으면 건너뛴다.

## cluster job에서 환경 쓰기

job script 안에서 환경을 활성화한다.

```console
eval "$(micromamba shell hook --shell bash)"
micromamba activate unclassified_meta
```

또는 환경의 `bin` 폴더를 `PATH` 맨 앞에 둔다.

```console
export PATH=/path/to/envs/unclassified_meta/bin:$PATH
```

## 선택 사항: differential abundance용 R 환경

`da`와 `da-robustness`는 R package를 실행한다. 이 package들은 별도 환경 `unclassified_meta_r`에 둔다.

```console
micromamba create -y -f environment-r.yml
```

`environment-r.yml`은 R 4.5, ANCOM-BC2(`ANCOMBC` 2.14.0), ALDEx2 1.42.0, MicrobiomeStat 1.4(LinDA)를 설치한다. 두 command는 `--rscript` 옵션이나 변수 `UNCLASSIFIED_META_RSCRIPT`로 이 환경의 `Rscript`를 찾는다.

```console
export UNCLASSIFIED_META_RSCRIPT=$(micromamba run -n unclassified_meta_r which Rscript)
```

`da-robustness`의 선택적인 네 번째 방법인 MaAsLin 3도 같은 환경에 넣는다. `environment-r.yml`은 그 의존 package만 설치하고 MaAsLin 3 1.5.8 자체는 고정한 upstream commit에서 설치한다. 저장소 폴더에서 다음을 실행한다.

```console
m3_src=$(mktemp -d)
curl -fL -o "$m3_src/maaslin3.tar.gz" \
  https://codeload.github.com/biobakery/maaslin3/tar.gz/d5f36fbc0a6a77001f0736ae389618fba07b1e1f
(cd "$m3_src" && echo '9bc2a8fe4964ef4e5cf834045f1c1784c8f6c53e5db09a279b882b21632b2b0f  maaslin3.tar.gz' | sha256sum -c -) && \
  micromamba run -n unclassified_meta_r R CMD INSTALL "$m3_src/maaslin3.tar.gz"
micromamba run -n unclassified_meta_r Rscript -e 'cat(as.character(packageVersion("maaslin3")), "\n")'   # 1.5.8
```

micromamba가 이름으로 환경을 찾지 못하면 경로를 준다: `micromamba run -p <env path> ...`. `environment-r.yml`로 `unclassified_meta_r`을 다시 만들면 MaAsLin 3이 지워지므로 위 명령을 다시 실행한다.

## 선택 사항: stage 1과 2에 쓰는 프로그램

`preprocess`, `classify-reads`, `panel-taxonomy --centrifuger-db`, `full-pipeline`은 `environment.yml`에 주석으로만 적힌 프로그램을 부른다: fastp, BBDuk(package `bbmap`), SortMeRNA, STAR, Centrifuger. 이 프로그램들은 위 command 가운데 하나를 실행할 때에만 찾는다. 필요한 것을 환경에 설치한다. 예를 들면 다음과 같다.

```console
micromamba install -n unclassified_meta -c conda-forge -c bioconda fastp bbmap \
  bioconda::sortmerna=4.3.6=h9ee0642_0 star=2.7.11b centrifuger=1.2.0
command -v fastp bbduk.sh sortmerna STAR centrifuger penguin
```

`command -v`는 설치 경로만 확인한다. `bbduk.sh`는 RNA에서 rRNA 후보를 먼저 거르고 `sortmerna`가 남은 read를 rRNA에 다시 대조한다. `STAR`는 숙주에 정렬된 RNA를 걸러 낸다. `centrifuger`는 전처리 후 분류에 쓴다. `penguin`은 기본 환경의 `plass`에 이미 포함돼 있다.

## 선택 사항: Rust helper

`native/`에 있는 작은 프로그램 셋(`um-fragments`, `um-paf`, `um-em`; Rust 1.86)이 가장 느린 반복 계산을 맡는다. EM의 기본 실행 방식은 Python이다. 난수 추출 방식이 달라 한 분석에서는 같은 방식을 유지한다.

```console
cargo build --release --locked --manifest-path native/Cargo.toml
cargo test --release --locked --manifest-path native/Cargo.toml
```

helper는 `$UNCLASSIFIED_META_NATIVE_DIR`, `native/target/release`, `PATH` 순서로 찾는다. `UNCLASSIFIED_META_NATIVE=0`은 helper를 끈다. `um-em`은 `--engine native`를 줄 때에만 쓴다. [Rust helper와 benchmark](Algorithms-7-Native-helpers-and-benchmarks.md)를 본다.

## 선택 사항: 정적인 Sankey 그림

Sankey diagram(흐름의 크기를 띠 너비로 나타낸 그림)은 interactive HTML로 쓰인다. HTML 파일마다 PNG도 함께 받으려면 환경에 package를 하나 더 설치한다.

```console
python -m pip install kaleido==0.2.1
```

이 package가 없으면 실행할 때 안내문을 출력하고 HTML만 쓴다.

## 실패했을 때

* **`micromamba create`가 환경을 풀지 못한다.** `environment.yml`의 버전은 고정되어 있고, 오래된 cluster(glibc 2.17, CentOS 7)에서도 돌도록 골랐다. 쓰는 시스템에서 solver(서로 맞는 package 버전을 찾는 프로그램)가 실패하면, solver가 지목한 package의 버전 고정을 지우고 다시 시도한다.
* **`required tool(s) not on PATH`.** 환경이 활성화되지 않았거나, 메시지가 위의 선택 프로그램 가운데 하나를 가리킨다. `micromamba activate unclassified_meta`를 실행하거나 그 프로그램을 설치한다.
* **`unclassified-meta: command not found`.** 4단계를 건너뛰었거나 다른 환경에서 실행했다.

다음: [Reference 받기](How-to-get-references.md).
