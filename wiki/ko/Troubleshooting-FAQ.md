# 문제 해결과 FAQ

## PenguiN

기본 환경의 PenguiN이 `Kmer matching step died`로 멈추면 실행 로그와 메모리 사용량을 먼저 확인한다. Linux x86-64라면 [공식 5-cf8933 배포판](https://github.com/soedinglab/plass/releases/tag/5-cf8933)의 SSE2 실행 파일로 같은 입력을 다시 검사할 수 있다. GitHub Actions도 이 파일을 쓴다. Python 환경을 활성화한 뒤 저장소 최상위에서 실행한다.

```bash
penguin_dir=$(mktemp -d) &&
curl -fsSL --retry 3 https://github.com/soedinglab/plass/releases/download/5-cf8933/plass-linux-sse2.tar.gz -o "$penguin_dir/plass.tar.gz" &&
echo "51f48201e536d66e7622cfc719514c6f269547403ec7dacf68ac7034790c6fe2  $penguin_dir/plass.tar.gz" | sha256sum -c - &&
tar -xzf "$penguin_dir/plass.tar.gz" -C "$penguin_dir" plass/bin/penguin &&
export PATH="$penguin_dir/plass/bin:$PATH" &&
penguin version &&
python -m pytest -q -rs tests/test_e2e.py
```

SHA-256 검증이 성공한 경우에만 실행한다. 변경은 현재 셸에만 적용되고 기존 환경은 그대로 유지된다. 다음 실행에서도 이 파일을 쓰려면 환경 활성화 뒤 위의 `export`를 실행 파일이 있는 경로에 맞춰 다시 지정한다.

## 오류 메시지

<details open>
<summary><b>ERROR: missing references ... Run unclassified-meta download-refs first</b></summary>

<br/>

`run`에는 reference set 세 개와 host(숙주) genome이 필요하다. `download-refs`가 만든 folder를 `--refs refs`로 주거나 파일을 하나씩 주고, host genome은 `--host NAME=genome.fa`로 준다. host가 없는 sample에는 `--domain environment`를 더한다. [reference 받는 방법](How-to-get-references.md)을 본다.
</details>

<details>
<summary><b>required tool(s) not on PATH</b></summary>

<br/>

환경이 활성화되지 않았다:

```console
micromamba activate unclassified_meta
```

메시지가 `fastp`, `bbduk.sh`, `sortmerna`, `STAR`, `centrifuger`를 가리키면 그 프로그램은 `environment.yml`에 들어 있지 않다. [설치하기](How-to-install.md#선택-사항-stage-1과-2에-쓰는-프로그램)를 본다.
</details>

<details>
<summary><b>not Kraken2 per-read output ... pass the --output file, not the --report file</b></summary>

<br/>

요약 report를 준 것이다. Kraken2를 `--output sample.kraken2`와 함께 다시 돌린다. `--report`를 같이 줘도 된다. [입력 준비 방법](How-to-prepare-input.md)을 본다.
</details>

<details>
<summary><b>N FASTQ records, but the classifier output has M reads</b></summary>

<br/>

FASTQ 파일에 든 read가 classifier(read를 분류군에 배정하는 프로그램) 출력의 read와 정확히 같지 않다. classifier를 다른 파일(예: trimming한 파일)로 돌린 것이다. `the FASTQ read IDs are not the reads of the classifier output`은 read 수는 같지만 같은 경우다. classifier에 넣었던 것과 같은 FASTQ 파일을 쓴다.
</details>

<details>
<summary><b>mate files out of sync at record N</b></summary>

<br/>

R1 파일과 R2 파일의 read 순서가 서로 다르거나, 한쪽에 read가 더 많다(`hold different numbers of records: the mate files are not in sync`).
</details>

<details>
<summary><b>assembler가 강제 종료됐다, std::bad_alloc, 또는 out of memory</b></summary>

<br/>

`--subsample`을 낮추거나, 메모리를 더 요청하고 `--memory`를 올린다. MEGAHIT은 rnaSPAdes보다 메모리가 훨씬 적게 들며, `--assembler megahit`은 RNA-seq에도 쓸 수 있다. DNA mode는 기본으로 PenguiN을 쓰며, PenguiN도 메모리가 적게 든다. [실행 방법과 옵션 선택](How-to-run-and-choose-options.md#메모리와-assembly-전-경고)의 메모리 표를 본다.
</details>

<details>
<summary><b>--input-dir로 sample이 하나도 잡히지 않는다</b></summary>

<br/>

파일 이름을 [입력 준비 방법](How-to-prepare-input.md)의 목록과 맞춰 보고 다음을 실행한다:

```console
unclassified-meta detect --input-dir DIR
```
</details>

<details>
<summary><b>compute node에서 download가 실패한다</b></summary>

<br/>

많은 cluster가 compute node에서 밖으로 나가는 연결을 막는다. `download-refs`는 login node에서 돌리고, `--refs`로 그 folder를 가리킨다.
</details>

<details>
<summary><b>reference folder에서 MANIFEST.json not found (no manifest)</b></summary>

<br/>

reference folder를 손으로 준비했거나 다른 컴퓨터에서 복사한 것이다. 한 번 등록한다:

```console
unclassified-meta seal-refs refs
```

[reference 받는 방법](How-to-get-references.md#손으로-내려받기)을 본다.
</details>

<details>
<summary><b>another run is using this folder</b></summary>

<br/>

모든 command는 자기 출력 folder를 잠근다. 다른 command가 끝나기를 기다리거나 `-o`로 다른 출력 folder를 준다.
</details>

<details>
<summary><b>--min-score / --min-hitlen apply to Centrifuge and Centrifuger per-read output only</b></summary>

<br/>

Kraken2 출력에는 score 열이 없다. Kraken2 sample에는 두 옵션을 빼고, 분류할 때 `kraken2 --confidence`를 쓴다. [실행 방법과 옵션 선택](How-to-run-and-choose-options.md#classifier-threshold---min-score와---min-hitlen)을 본다.
</details>

## 질문

<details>
<summary><b>nt나 nr 같은 BLAST database가 필요한가?</b></summary>

<br/>

필요 없다. database는 reference set 세 개로 local에서 만들며, disk에서 약 1.3 GB를 차지한다.
</details>

<details>
<summary><b>Kraken2나 Centrifuge 출력 없이 쓸 수 있는가?</b></summary>

<br/>

쓸 수 있다. 이미 unclassified인 read나 host에 map되지 않은 read를 준다. 그러면 table의 classifier 열은 0이 된다.
</details>

<details>
<summary><b>내 virus 서열을 더할 수 있는가?</b></summary>

<br/>

더할 수 있다: `--extra-virus-fasta my_viruses.fa`. 파일이 작다면 `--tblastx`를 더해 먼 친척까지 찾는다.
</details>

<details>
<summary><b>백분율을 왜 read 100만 개로 계산하는가?</b></summary>

<br/>

assembly(read를 이어 붙여 contig를 만드는 일)에 드는 메모리는 read 수에 따라 늘어난다. sample당 100만 pair면 주요 group의 백분율이 안정적으로 나오고, unclassified read(classifier가 배정하지 못한 read) 전체도 그대로 저장된다. 드문 group이 필요하면 `--subsample all`을 쓴다.
</details>

<details>
<summary><b>unclassified read만 얻으려면?</b></summary>

<br/>

```console
unclassified-meta extract --input-dir reads -o results
```

FASTQ 파일은 `results/unclassified_reads/`에 있다.
</details>

<details>
<summary><b>table과 figure만 다시 만들려면?</b></summary>

<br/>

같은 명령을 다시 실행한다. 끝난 단계는 건너뛰고, table, figure, report는 다시 쓴다.
</details>

<details>
<summary><b>virus가 identity 80 %로 보고됐다. 그 virus가 맞는가?</b></summary>

<br/>

그 virus의 친척이다. 이름은 RefSeq에서 가장 가까운 reference일 뿐, 종을 동정한 것이 아니다. 종 이름을 붙이기 전에 `tables/reference_by_sample.tsv`의 `blastn_identity`와 contig(read를 이어 붙여 만든 서열) 자체를 살펴본다.
</details>

<details>
<summary><b>run 뒤에도 read 대부분이 "unclassified"나 "not assembled"다. 왜 그런가?</b></summary>

<br/>

`not_assembled` read는 300 bp 이상의 contig에 들어가지 못했다. coverage(한 위치를 덮은 read 수)가 낮은 서열에서 왔거나 품질이 낮은 read다. `unclassified` contig는 어느 reference와도 맞지 않는다. contig용 Kraken2 database나 Centrifuger index(`--kraken2-db`, `--centrifuger-db`), 자체 virus set(`--extra-virus-fasta`), organelle genome(`--organelle`), 또는 더 많은 read(`--subsample all`)를 쓰면 둘 다 줄일 수 있다.
</details>

<details>
<summary><b>sample group끼리 비교할 수 있는가?</b></summary>

<br/>

할 수 있다. 끝난 run에서 panel(정량 대상 서열과 decoy를 모은 reference)을 만들고, 모든 sample의 read 전체를 세고, ANCOM-BC2로 검정한다. [Differential abundance](Differential-abundance.md)를 본다.
</details>

그래도 풀리지 않으면 실행한 명령과 `results/logs/pipeline.log`의 마지막 몇 줄을 붙여 <https://github.com/wyim-pgl/unclassified_meta/issues>에 issue를 연다.
