# Stage 1: 품질이 낮은 read, rRNA read, host read를 제거한다 (preprocess)

**그림 설명.** (a) `preprocess`의 filter. 모든 sample이 fastp를 거친다. 그다음 RNA 실행은 BBDuk와 SortMeRNA로
rRNA read를, STAR로 host(숙주) read를 제거하고, DNA 실행은 Bowtie 2와 samtools로 host read를 제거한다. 점선 상자는
선택 단계로, 두 mode 모두에서 Bowtie 2로 host organelle genome에 맞는 read를 제거한다. 화살표
위의 이름은 `preprocess_summary.tsv`의 열이고, 예시 sample 두 개의 수를 함께 적었다. (b) DNA mode의 read pair
여섯 개. 두 mate(pair의 한쪽 read)가 모두 unmapped(맞는 자리가 없음)일 때만 pair가 남는다. (c) 이 stage가 쓰는
파일과 두 예시의 summary 행. (d) 두 예시에서 각 단계 뒤에 남은 read pair, 그리고 mode를 정하지 않았을 때
`full-pipeline`이 domain마다 쓰는 mode.

## 단계

1. `count_fastq`가 R1의 record를 센다: `raw_reads`.
2. fastp가 adapter와 품질이 낮은 염기를 잘라 낸다(추가 flag: `--fastp-args`; 건너뛰기: `--skip-fastp`). 기본으로
   NovaSeq·NextSeq read 3' 끝의 poly-G 꼬리(신호가 없을 때 G로 읽히는 구간)도 자르고(`-g`; `--no-trim-poly-g`),
   low-complexity read(같은 염기가 반복되는 단순한 read)를 지운다(`-y -Y 30`; `--complexity-threshold N`,
   `--no-low-complexity-filter`). 남은 R1 record 수가 `after_fastp`다.
3. `--rrna <FASTA>`를 준 RNA mode: BBDuk(`k=31`, `ref=<FASTA>`; `--skip-bbduk`), 이어서 SortMeRNA
   (`--fastx --other`, pair에는 `--paired_in --out2`; `--skip-sortmerna`). SortMeRNA가 "other"로 쓴 read가
   다음으로 넘어간다. 그 수가 `after_rrna`다. `--rrna`가 없을 때와 DNA mode에서는 언제나 `after_rrna`가
   `after_fastp`와 같다.
4. DNA mode: host index에 대해 `bowtie2 --local`(`--bowtie2-mode`), 이어서 `samtools view -f 12 -F 256`,
   `samtools sort -n`, `samtools fastq`. flag 12는 read와 그 mate가 모두 unmapped일 때만 read를 남긴다.
   single-end sample은 `-f 4`를 쓴다.
5. RNA mode: host genome에 대해 STAR를 `--outReadsUnmapped Fastx --outSAMtype None`으로 돌린다.
   `Unmapped.out.mate1/2` 파일을 gzip으로 압축해 `clean_reads/`에 넣는다.
6. `--host-index`는 이미 있는 index(Bowtie 2 prefix, STAR genome 폴더)이거나 FASTA다. FASTA면 index를 `work/`
   아래에 한 번 만든다. `--domain environment`가 아니면 꼭 주어야 한다. 주지 않으면 2단계나 3단계 뒤의 read를
   그대로 복사한다.
7. host organelle(선택): `--organelle-index`(Bowtie 2 prefix 또는 FASTA)나 `--organelle-species human,mouse
   --refs refs`를 주면, host 단계 뒤에 남은 read를 Bowtie 2로 그 organelle genome에 맞추고 두 mate가 모두
   unmapped인 pair만 남긴다. 이 단계 전의 수가 `after_host`다. `full-pipeline --domain human`은 따로 준 것이
   없으면 `refs/organelle/human_mitochondrion.fna`가 있을 때 그것을 쓴다. 진균·원생생물 organelle은 여기서
   지우지 않고 Stage 3에서 분류한다.
8. clean 파일을 센다: `clean_reads`, 그리고 `clean_pct = round(100 * clean_reads / raw_reads, 4)`.
9. `samplesheet.clean.tsv`(열 `sample`, `r1`, `r2`, `classifier_output`, `classifier`; 뒤의 둘은 `.`과
   `none`)와 `preprocess_summary.tsv`를 쓰고, 그다음 폴더를 `MANIFEST.json`으로 seal(출력 폴더를 manifest로
   봉인하는 일)한다.
10. mode: `preprocess`에는 `--mode dna|rna`가 필요하다. `full-pipeline`은 YAML의 `mode`나 `--mode`를 쓴다. 둘
   다 없으면 `DOMAIN_DEFAULT_MODE`(plant: rna; human, animal, environment: dna)를 쓰고, 그 값이 rna가 아니면
   경고한다.

## 코드 위치

- `src/unclassified_meta/preprocess.py`: `preprocess_samples`, `_run_fastp`, `_run_bbduk`, `_run_sortmerna`,
  `_run_bowtie2_deplete`, `_run_star_deplete`, `_resolve_bowtie2_index`, `_resolve_star_index`,
  `_clean_read_paths`
- `src/unclassified_meta/full_pipeline.py`: `DOMAIN_DEFAULT_MODE`, `default_full_config`, `load_full_config`,
  `_run_stage1_preprocess`
- `src/unclassified_meta/config.py`: `write_samplesheet`, `validate_samples`, `DOMAINS`
- `src/unclassified_meta/cli.py`: `preprocess` parser (옵션과 기본값)
- `configs/domains/{plant,human,animal,environment}.yaml`

## 한계

- 수는 예시로 지어낸 값이다(`input/summary.tsv`, `input/pairs.tsv`). organelle 단계는 DNA 예시에만 있다. 실행 하나에는 mode가 하나이므로 panel c의
  두 열은 서로 다른 실행 두 개에서 나온 것이다.
- BBDuk와 SortMeRNA는 함께 센다. BBDuk만 거친 뒤에 남은 read를 적는 열은 없다.
- `low_complexity_reads`는 fastp report의 값이고 read를 센다. 다른 열은 R1 record를 센다.
- STAR가 pair를 unmapped로 판단하는 방식은 STAR 자체의 규칙이고 그리지 않았다. panel b는 DNA 규칙만 보인다.
- 그리지 않은 것: `work/` 아래의 sample별 단계 cache(입력이나 옵션이 바뀔 때만 sample을 다시 한다),
  `--keep-work`, `--star-args`, `--bbduk-args`, seal 전의 stale 파일 정리.
- `preprocess.rrna`를 정하지 않으면 `full-pipeline`은 `assemble.references.rrna`를 `--rrna`로 넘긴다.
- 그리지 않은 것: 처음 쓰기 전에 하는 sample sheet 확인(`validate_samples`). sample 이름에는 글자, 숫자, `.`, `_`,
  `-`만 쓰고, 점으로만 된 이름은 거부한다.
