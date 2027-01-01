[홈](Home.md) · [English](../Singularity.md) · [이미지 빌드 방법](../../containers/README.md)

## 소개

SIF(Singularity 실행 이미지) 한 파일에 명령 27개, 전처리 도구, Python·R 환경과 Rust 실행 파일 3개를 담았다. Linux x86-64 CPU에서 실행할 수 있다. 실제 분석에 쓸 reference(비교 기준 서열)와 분류용 index는 따로 준비한다.

[도구별 역할](Tools.md) · [자동으로 받는 자료와 별도 DB](How-to-get-references.md) · [결과와 Sankey](Outputs-explained.md#sankey)

## 준비

SIF와 같은 이름의 `.sha256` 파일을 한 폴더에 둔다. 직접 빌드했다면 파일 이름을 해당 버전에 맞춘다. 입력 파일과 작업 공간은 Linux 파일 시스템을 사용한다.

## 실행 예제

#### 1단계. 파일 확인

```bash
image="$PWD/unclassified-meta-d68bc27-linux-x86_64.sif"
sha256sum -c "$image.sha256"
singularity run --cleanenv "$image" --version
```

#### 2단계. 작업 폴더와 예제 생성

Bash에서 다음 명령을 실행한다. bind mount(호스트 폴더를 컨테이너에 연결하는 기능)로 결과와 임시 파일을 저장한다. 격리된 `/tmp`의 공간이 작으면 조립 중 멈출 수 있어 별도 폴더를 연결한다.

```bash
work=$(mktemp -d "$PWD/um-example.XXXXXXXX")
mkdir "$work/tmp"
opts=(--cleanenv --containall --bind "$work:/work,$work/tmp:/tmp" --pwd /work)
singularity exec "${opts[@]}" "$image" python /opt/unclassified-meta/tests/make_synthetic.py example
```

#### 3단계. RNA 예제 실행

```bash
singularity run "${opts[@]}" "$image" run --input-dir example/reads --refs example/refs --host testhost=example/host.fa --mode rna --subsample all -t 4 --memory 8 -o results
cat "$work/results/tables/input_summary.tsv"
printf '%s\n' "$work/results/report.html"
```

## 결과 확인

`unclassified_reads`는 S1 6,030쌍, S2 5,846쌍, S3 5,630개다. 마지막 명령이 표시한 파일을 브라우저에서 연다. [출력 설명](Outputs-explained.md)에서 각 표의 의미를 확인할 수 있다.

## 내 자료에 적용

[실제 입력 연결 예제](../Singularity.md#advanced-topics)를 따라 FASTQ와 reference 폴더를 읽기 전용으로 연결한다. 시료표와 YAML에는 컨테이너 안에서 보이는 경로를 쓴다. [5단계 분석](../Run-guide.md)에서 사용할 설정 예시는 이미지 안의 `/opt/unclassified-meta/configs/domains`에 있다.

## 실제 사례

[성능 비교](Benchmarks.md)와 [논문 그림](Paper-figures.md)에서 적용 범위를 확인한다. 위의 세 시료는 설치 확인용 합성 자료다.
