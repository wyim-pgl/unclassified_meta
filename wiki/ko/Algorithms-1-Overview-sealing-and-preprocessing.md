[알고리즘](Algorithms.md) / 전체 흐름, 봉인된 폴더, Stage 1

workflow 전체를 한 장에 담은 그림, 단계를 잇는 seal, 그리고 read 정리.

* [raw read에서 differential abundance까지 다섯 stage](#raw-read에서-differential-abundance까지-다섯-stage)
* [출력 폴더는 마지막에 seal하고, 읽기 전에 확인한다](#출력-폴더는-마지막에-seal하고-읽기-전에-확인한다)
* [Stage 1: 품질이 낮은 read, rRNA read, host read를 제거한다 (preprocess)](#stage-1-품질이-낮은-read-rrna-read-host-read를-제거한다-preprocess)

## raw read에서 differential abundance까지 다섯 stage

![raw read에서 differential abundance까지 다섯 stage](../figures/alg01_overview/alg01_overview.png)

(a) `full-pipeline`의 다섯 stage. Stage 1에서 3까지는 각각 command 하나(`preprocess`, `classify-reads`, `run`)이고 상자는 그 안의 단계다. Stage 4와 5에서는 상자 하나가 command 하나이고, 오른쪽에 그 command가 쓰는 폴더를 적었다. 점선 상자는 선택 사항이다. 각 stage 아래의 종이 모양은 seal(출력 폴더를 manifest로 봉인하는 일)된 출력이고, 다음 stage가 이것을 읽는다. (b) RNA mode인 예시 sample 하나의 read pair. 왼쪽 막대는 raw pair 10,000개를 Stage 1에서 제거된 pair와 clean pair 4,000개로 나눈다. 오른쪽 막대는 그 4,000개를 classifier(read를 분류군에 배정하는 프로그램) 쪽과 panel(정량 대상 서열과 decoy를 모은 reference) 쪽으로 나누고, 여섯 부분을 더하면 다시 전체가 된다.

#### 단계

1. **Stage 1, `preprocess`.** fastp가 read를 다듬고 low-complexity read(같은 염기가 반복되는 단순한 read)를 버린다. DNA mode에서는 Bowtie 2 `--local`이 read를 host(숙주)
   index에 맞추고, 두 mate(pair의 한쪽 read)가 모두 unmapped(맞는 자리가 없음)인 pair만 남는다. RNA mode에서는
   BBDuk와 SortMeRNA가 rRNA read를 제거하고, 이어서 STAR가 host genome에 맞춰 unmapped read만 남긴다.
   `--organelle-index`나 `--organelle-species`를 주면 두 mode 모두에서 Bowtie 2가 host organelle read도 제거한다. 출력:
   `01_preprocess/` (`clean_reads/`, `samplesheet.clean.tsv`, `preprocess_summary.tsv`).
2. **Stage 2, `classify-reads`.** Centrifuger가 read마다 배정을 최대 5개까지 쓴다(`-k 5`, `--hitk-factor 40`).
   배정은 score가 `--min-score`(0) 이상이고 hit length(read에서 reference와 맞은 길이)가 `--min-hitlen`(25,
   `full-pipeline`과 `classify-reads`의 기본값) 이상일 때 받아들인다. 출력: `02_classify/`
   (`reports/*.cfr.tsv`, `reports.tsv`, `samplesheet.classified.tsv`, `classify_summary.tsv`).
   `classify.min_hitlen: auto`(`--min-hitlen auto`)이고 `--control-summary`가 없으면 `full-pipeline`은
   `control-reads`(`--n-reads 50000`, `02_control_reads/`), 그 read에 대한 `classify-reads`
   (`02_control_classify/`), `control-summary`(`02_control_summary/`, 목표는 chance hit(우연히 생긴 배정) 1 %와
   FDR(거짓 발견 비율) 1 %)도 실행한다. 그 표에서 threshold(기준값)를 가져와 `classify_summary.tsv`를 다시
   쓰고, 같은 threshold를 Stage 3과 4에서 쓴다. `classify-audit`은 `full-pipeline`이 실행하지 않는 별도
   command다.
3. **Stage 3, `run`.** 받아들인 배정이 없는 read를 `unclassified_reads/`에 쓰고, sample을 합쳐서
   assemble(read를 이어 붙여 contig를 만드는 일)한다(`assembler: auto`는 RNA mode에서 rnaSPAdes, DNA mode에서 PenguiN이고,
   DNA pool이 read pair 5천만 개를 넘으면 MEGAHIT). contig(read를 이어 붙여 만든 서열)마다 순서가 정해진 layer 목록(rRNA, organelle, host, virus,
   k-mer database, 진균·원생생물 marker, protein; 먼저 맞은 것이 이긴다)에서 category 하나를 받고, read를 sample별로 다시 맞춘다.
   출력: `03_run/`.
4. **Stage 4.** `contig-bin`(`panel.run_contig_bin: true`일 때만), `panel-build`(`04_panel/`),
   unclassified read(classifier가 배정하지 못한 read)에 대한 `panel-quant --ambiguous em --imputations 10`
   (`04_quant_em/`), `panel-taxonomy`(`04_ptx/`), 그리고 rank(종, 속 같은 분류 단계)마다
   `taxa-table --assign lca`(`04_taxa_<rank>_lca/`)와 `taxa-table --assign em
   --merge-panel`(`04_taxa_<rank>_em/`, 합친 table은 `merged/`).
5. **Stage 5, rank마다.** `taxa-uncertainty`(bootstrap(read를 복원 추출해 다시 계산하는 일) 100번,
   realization 10개), taxa table과 합친 table 각각에 대한 `bleed-floor`, `detection`, `da`(`--struc-zero`를
   준 ANCOM-BC2, imputation(애매한 read를 한 후보에 넣어 만든 정수 table 하나)에 걸쳐 pooling,
   `--p-adjust BH`), `da-robustness`(ANCOM-BC2, ALDEx2, LinDA; `stats.skip_robustness`면 건너뛴다).
   `effective-abundance`는 선택해서 쓰는 별도 command다.
6. **Panel b.** Stage 1은 `raw_reads`, `after_fastp`, `after_rrna`, `after_host`, `clean_reads`를 기록한다. 예시에는
   organelle 단계가 없어서 마지막 둘이 같다. clean pair 가운데
   받아들인 배정이 있는 것은 `taxa-table`이 센다(rank에서 유지, 제외한 lineage에 속함, rank 위에서
   unresolved). 나머지는 `panel-quant`가 한 번씩 센다(panel feature(panel에서 한 생물로 세는 단위),
   decoy(대상이 아닌 read를 받아 내는 서열), unmapped). `merged/reconciliation.tsv`는 두 쪽을 더한 값이
   sample의 입력 read 수와 같은지 확인한다.

#### 코드 위치

- `src/unclassified_meta/full_pipeline.py`: `STAGES`, `DEFAULT_FULL_CONFIG`, `_run_stage1_preprocess`부터
  `_run_stage5_stats`까지, `run_full_pipeline` (폴더 이름과 각 command에 넘기는 옵션)
- `src/unclassified_meta/preprocess.py`: `preprocess_samples`
- `src/unclassified_meta/classify_reads.py`; `src/unclassified_meta/extract.py`: `centrifuge_reads` (받아들인
  배정)
- `src/unclassified_meta/assemble.py`: `choose_assembler`; `src/unclassified_meta/classify.py` (layer 순서)
- `src/unclassified_meta/panel.py`: `quantify` (panel 쪽 ledger); `src/unclassified_meta/taxa.py`: `LEDGER_COLS`,
  `merge_with_panel` (reconciliation)
- README 12절

#### 한계

- panel b의 수는 예시로 지어낸 값이다(`input/partition.tsv`). 실제 sample의 값이 아니다.
- 폴더 이름은 rank S의 것만 보였다. `panel.ranks`의 기본값은 G와 S이고, rank별 폴더는 둘 모두에 대해 생긴다.
- stage 사이의 주된 전달만 그렸다. `taxa-table`은 Stage 2의 report도 읽고, `panel-quant`는
  `03_run/unclassified_reads/`를 읽는다.
- `--ambiguous ledger`(`full-pipeline` 밖에서 `panel-quant`의 기본값)에서는 panel 쪽에 애매한
  fragment(read pair 하나 또는 single read 하나)를 적는 ledger 열이 두 개 더 있다. 그것은 그리지 않았다.
- seal 파일은 `MANIFEST.json`이다. 다만 `04_panel/`과 `04_quant_em/`에서는 `provenance.json`이다(slide 2).

파일: [`figures/alg01_overview/`](../figures/alg01_overview) (입력 data, script, PNG, PDF, SVG).

## 출력 폴더는 마지막에 seal하고, 읽기 전에 확인한다

![출력 폴더는 마지막에 seal하고, 읽기 전에 확인한다](../figures/alg02_seal_verify/alg02_seal_verify.png)

(a) `taxa-table`이 출력 폴더 하나를 다시 쓰는 동안의 네 시점: 앞선 실행이 seal한 상태, `begin()` 뒤, 파일을 쓴 뒤, `seal()` 뒤. 각 행은 파일 하나와 그 sha256의 앞 글자들이고, 회색 행은 없는 파일이다. 상자 아래의 줄은 그 시점에 consumer(다른 단계의 출력을 읽는 단계)가 폴더를 받아들이는지 알려 준다. (b) `seal()`이 쓰는 manifest(파일별 sha256을 적은 봉인 기록). (c) `verify()`의 확인 항목을 코드 순서대로 적었다. (d) seal된 폴더에 가한 변경 네 가지와 다음 단계가 내는 오류. checksum과 메시지는 script가 예시 파일에서 계산한다.

#### 단계

1. command는 무엇이든 쓰기 전에 `refuse_overlap(outputs, inputs)`를 부른다. 출력이 입력 파일이면 멈춘다. 같은
   경로, symbolic link, hard link 어느 쪽으로 같아도 마찬가지다.
2. `previous_artifacts(folder)`는 예전 manifest에서 `{file: sha256}`을 읽는다. 앞선 실행의 파일을 나중에
   알아보기 위해서다.
3. `begin(folder, producer)`는 marker(이 프로그램이 쓰는 폴더임을 알리는 표시 파일)
   `.unclassified_meta_generation`을 쓰고(producer 이름이 들어 있다) 그다음 예전 manifest를 지운다. 이때부터
   폴더에는 marker만 있고 seal이 없으며, 어떤 consumer도 읽지 않는다.
4. `remove_stale(folder, previous, keep)`는 앞선 실행이 seal했지만 이번 실행이 쓰지 않는 파일을 지운다(여기서는
   `unique_counts.tsv`). 파일 이름이 `STALE_NAME`에 맞고, 폴더 안의 일반 파일이며, link를 거쳐 닿는 것이
   아니고, sha256이 seal된 값 그대로일 때만 지운다.
5. 각 파일은 `staged(path)`로 쓴다. 같은 폴더에 이름이 겹치지 않는 `.<name>.<random>.part` 파일을 만들고
   `os.replace`로 제자리에 놓는다. 오류가 나면 임시 파일만 지운다.
6. `seal(folder, files, record)`는 manifest를 마지막에, 역시 `staged`로 쓴다. 내용은 단계 기록, 시각
   (`sealed`), 그리고 나열한 모든 파일의 sha256인 `artifacts`다. 파일 없이 부르면 `ManifestError`가 난다.
7. consumer는 `verify(folder, required=...)`를 부른다. manifest가 없거나, 읽을 수 있는 JSON이 아니거나,
   artifact를 하나도 적지 않았거나, 필요한 파일을 적지 않았거나, 적힌 파일이 없거나 sha256이 다르면 실패한다.
   없는 파일과 바뀐 파일은 같은 메시지("changed after they were sealed")를 낸다. 없는 파일은
   `<file>: missing`으로 적힌다(`_changed_label`).
8. `verify_file(path)`는 그 파일 자체가 적혀 있을 것도 요구한다. `verify_consumed(paths)`는 읽을 파일만
   확인하고, marker는 있는데 manifest가 없는 폴더를 거부하며, 이 프로그램이 쓰지 않은 폴더는 확인하지 않는다.

#### 코드 위치

- `src/unclassified_meta/manifest.py`: `MARKER`, `begin`, `invalidate`, `previous_artifacts`, `STALE_NAME`,
  `remove_stale`, `seal`, `verify`, `_changed_label`, `resolve_artifact`, `verify_file`, `verify_consumed`, `sealed_bytes`, `private_copies`
- `src/unclassified_meta/io_utils.py`: `staged`, `refuse_overlap`, `same_file`, `preflight`, `folder_lock`
- `src/unclassified_meta/taxa.py`: `_write_table` (`previous_artifacts`, `begin`, `remove_stale`, staged
  쓰기, `seal`: slide가 따르는 순서), `merge_with_panel` (panel d의 consumer, `what="taxa tables"`)
- `src/unclassified_meta/panel.py`: `build_panel` (`provenance.json`을 마지막에 쓴다), `verify_panel`,
  `write_quant_provenance`, `verify_quant`

#### 한계

- 파일 네 개는 짧은 예시다(`input/files.tsv`). 실제 `taxa-table --assign em` 폴더에는
  `equivalence_classes.tsv`와 `imputations/`도 있다. 폴더는 script가 메모리 안에서 흉내 낸다. 같은 파일을
  disk에 쓰고 실제 `manifest` module로 한 번 돌렸는데, checksum과 메시지 네 개가 똑같았다.
- `remove_stale`의 순서는 command마다 다르다. `taxa-table`은 `begin` 바로 뒤에, `preprocess`와
  `classify-reads`는 `seal` 바로 앞에 부른다.
- `panel-quant`는 `manifest.seal(..., name="provenance.json")`으로 seal한다. `panel-build`는
  `provenance.json`을 직접 쓴다(`staged`로, 마지막에). 그 뒤 `verify_panel`이 없는 파일과 바뀐 파일을 같은
  방식으로 확인하지만, 자체 문구로 `StepError`를 낸다.
- 그리지 않은 것: `private_copies`(consumer가 입력을 복사하고 그 복사본을 확인한다), `sealed_bytes`(consumer가
  seal된 파일을 한 번 읽고 그 byte를 manifest 기록과 대조한다), `folder_lock`,
  `preflight`(출력 폴더 안에 link가 없어야 한다), 1 MiB 이상인 파일의 sha256 cache.
- manifest의 시각은 예시 값이다.

파일: [`figures/alg02_seal_verify/`](../figures/alg02_seal_verify) (입력 data, script, PNG, PDF, SVG).

## Stage 1: 품질이 낮은 read, rRNA read, host read를 제거한다 (preprocess)

![Stage 1: 품질이 낮은 read, rRNA read, host read를 제거한다 (preprocess)](../figures/alg03_preprocess/alg03_preprocess.png)

(a) `preprocess`의 filter. 모든 sample이 fastp를 거친다. 그다음 RNA 실행은 BBDuk와 SortMeRNA로 rRNA read를, STAR로 host read를 제거하고, DNA 실행은 Bowtie 2와 samtools로 host read를 제거한다. 점선 상자는 선택 단계로, 두 mode 모두에서 Bowtie 2로 host organelle genome에 맞는 read를 제거한다. 화살표 위의 이름은 `preprocess_summary.tsv`의 열이고, 예시 sample 두 개의 수를 함께 적었다. (b) DNA mode의 read pair 여섯 개. 두 mate가 모두 unmapped일 때만 pair가 남는다. (c) 이 stage가 쓰는 파일과 두 예시의 summary 행. (d) 두 예시에서 각 단계 뒤에 남은 read pair, 그리고 mode를 정하지 않았을 때 `full-pipeline`이 domain마다 쓰는 mode.

#### 단계

1. `count_fastq`가 R1의 record를 센다: `raw_reads`.
2. fastp가 adapter와 품질이 낮은 염기를 잘라 낸다(추가 flag: `--fastp-args`; 건너뛰기: `--skip-fastp`). 기본으로
   NovaSeq·NextSeq read 3' 끝의 poly-G 꼬리(신호가 없을 때 G로 읽히는 구간)도 자르고(`-g`; `--no-trim-poly-g`),
   low-complexity read를 지운다(`-y -Y 30`; `--complexity-threshold N`,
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

#### 코드 위치

- `src/unclassified_meta/preprocess.py`: `preprocess_samples`, `_run_fastp`, `_run_bbduk`, `_run_sortmerna`,
  `_run_bowtie2_deplete`, `_run_star_deplete`, `_resolve_bowtie2_index`, `_resolve_star_index`,
  `_clean_read_paths`
- `src/unclassified_meta/full_pipeline.py`: `DOMAIN_DEFAULT_MODE`, `default_full_config`, `load_full_config`,
  `_run_stage1_preprocess`
- `src/unclassified_meta/config.py`: `write_samplesheet`, `validate_samples`, `DOMAINS`
- `src/unclassified_meta/cli.py`: `preprocess` parser (옵션과 기본값)
- `configs/domains/{plant,human,animal,environment}.yaml`

#### 한계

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

파일: [`figures/alg03_preprocess/`](../figures/alg03_preprocess) (입력 data, script, PNG, PDF, SVG).
