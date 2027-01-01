[English](Home.md) · [전체 명령 27개](Run-guide.md) · [통계 분석](Differential-abundance.md)

# unclassified-meta 설치와 첫 실행

이미 분류를 마친 read(시퀀싱으로 읽은 서열)에서 미분류 read만 꺼내려면 `extract`를 쓴다. 어떤 서열로 조립되고 시료마다 몇 개씩 관찰되는지 보려면 `run`을 쓴다. 아래 예제는 실험 데이터나 외부 데이터베이스 없이 실행할 수 있다.

[도구별 역할](ko/Tools.md) · [자동 다운로드](ko/How-to-get-references.md) · [출력 파일과 DAG](ko/Outputs-explained.md) · [도구별 성능](ko/Benchmarks.md)

## 1. Linux 또는 WSL2에서 설치

Bash에서 `git --version`과 `micromamba --version`을 확인한다. 둘 중 하나가 없으면 [설치 명령](Reference.md#2-install-step-by-step)을 먼저 실행한다. WSL2에서는 환경과 package cache(내려받은 설치 파일을 보관하는 곳)를 Linux 쪽에 둔다.

```bash
git clone https://github.com/wyim-pgl/unclassified_meta.git
cd unclassified_meta
eval "$(micromamba shell hook -s bash)"
micromamba create -y -f environment.yml
micromamba activate unclassified_meta
python -m pip install -e .
git rev-parse --short HEAD
unclassified-meta --help
```

`environment.yml`에는 Python과 분석 도구가 들어 있다. 마지막 설치 명령은 이 폴더의 소스에 연결되므로 폴더를 유지한다. 새 터미널에서는 shell hook(현재 셸에서 환경 전환 기능을 불러오는 명령)과 `micromamba activate unclassified_meta`를 다시 실행한다. 환경 이름을 못 찾으면 `micromamba env list`로 위치를 확인한다.

## 2. 예제 시료 세 개 분석

```bash
python tests/make_synthetic.py example
unclassified-meta detect --input-dir example/reads -o example_detect
unclassified-meta run --input-dir example/reads --refs example/refs --host testhost=example/host.fa \
  --mode rna -t 4 --memory 8 --subsample all -o example_out
cat example_out/tables/input_summary.tsv
```

`unclassified_reads` 열에서 S1은 6,030쌍, S2는 5,846쌍, S3는 5,630개다. S3에는 분류 파일이 없어 모든 read가 미분류로 들어간다. 브라우저로 `example_out/report.html`을 연다. [DNA 예제](Quick-start.md#try-the-dna-workflow)도 같은 입력을 쓴다.

## 3. 내 시료로 실행

`reads/`에 FASTQ와 같은 시료 이름의 read별 분류 파일을 넣는다. 예를 들어 `leaf_R1.fastq.gz`, `leaf_R2.fastq.gz`와 `leaf.kraken2`를 짝짓는다. Centrifuger 출력은 `leaf.cfr`로 둔다. 요약 보고서는 `taxa-table`에서 쓴다. `detect`에서 예상한 시료와 분류기가 맞는지 확인한다.

```bash
unclassified-meta detect --input-dir reads -o check
unclassified-meta extract --samples check/samplesheet.detected.tsv -o extracted
```

추출만 필요하면 여기서 끝난다. 조립과 보고서까지 필요하면 숙주 genome FASTA를 `genome.fa`로 준비하고 아래 명령을 실행한다. `download-refs`는 공통 reference(비교 기준 서열)를 준비한다. DNA 시료는 `--mode dna`로 바꾸고 출력 폴더를 따로 지정한다.

```bash
unclassified-meta download-refs --outdir refs --threads 8
unclassified-meta run --input-dir reads --refs refs --host plant=genome.fa \
  --mode rna -t 8 --memory 32 -o results
```

## 4. 그룹별 차이 검정

R 환경은 통계 분석을 할 때 한 번 만든다. Python 환경을 유지하고, 새 터미널에서는 `export`를 다시 실행한다.

```bash
micromamba create -y -f environment-r.yml
export UNCLASSIFIED_META_RSCRIPT="$(micromamba run -n unclassified_meta_r which Rscript)"
python -m pytest -q -rs tests/test_da_mixed.py
```

[시료 24개 예제](Differential-abundance.md#walk-through-example)로 반복측정 분석을 확인한다. 실제 데이터에서는 시료 이름과 그룹을 기록한 `metadata.tsv`가 필요하다. [추가 패키지와 오류 해결](How-to-install.md) 및 [Slurm 실행 방법](Workflows.md#slurm)도 참고한다.
