# 출력 설명

[English](../Outputs-explained.md) · [DAG](#dag) · [단계별 폴더](#단계별-폴더) · [조립 결과](#조립-결과) · [Sankey](#sankey) · [통계 해석](Differential-abundance.md#세-방법을-쓰는-이유)

**`-o`로 지정한 폴더에서 시작한다.** 다른 컴퓨터로 옮길 때는 링크가 유지되도록 하위 폴더도 함께 복사한다.

- `full-pipeline` → `full_pipeline_report.html`<br>
  DAG, 완료한 단계, `Open first` 열의 대표 결과

- `run` → `report.html`<br>
  입력 수, 분류별 집계, 서열, Sankey 그림

- `extract` → `tables/input_summary.tsv`<br>
  `unclassified_reads/`에 꺼낸 수. 조립과 그림 생성 전에 끝난다.

## DAG

DAG(단계별 입력과 출력의 연결도)의 화살표는 앞 단계의 결과가 어디에 쓰이는지 보여 준다. 수량은 [Sankey](#sankey)의 띠 너비로 읽는다.

[![분류된 read는 병합으로, 미분류 read는 조립과 panel 정량을 거쳐 병합으로 간다.](../figures/workflow_dag/dag.png)](../figures/workflow_dag/dag.pdf)

- **위쪽 경로**로는 기존 분류기가 배정한 read가 간다. **아래쪽 경로**로는 미분류 read만 간다. 3단계에서는 일부만 조립할 수 있다. 4단계에서는 미분류 전체를 panel(정량용 서열 모음)에 다시 정렬한다. 두 경로는 [분류군별 집계표](Read-assignment.md)에서 합쳐진다.
- 두 보고서 모두 `figures/workflow_dag/dag.png`, `dag.pdf`, `dag.svg`를 연결한다. 단독 `run`은 분류 전후 수, 조립에 쓴 수, contig(조립 서열) 수를 보여 준다. `full-pipeline`에서는 건너뛴 단계가 점선이다. 이번 실행에서 완료한 단계에만 결과 링크가 생긴다. 기존 보고서에는 갱신된 코드로 다시 실행할 때 DAG가 생긴다.
- `input/nodes.tsv`에 각 단계의 ID, 앞 단계 ID와 표시 문구가 있다. 프로그램 환경을 활성화하고 결과 폴더에서 `python figures/workflow_dag/render.py`를 실행하면 `redrawn/`에 다시 그린다. 원본은 그대로 남는다.

## 단계별 폴더

아래 경로는 `full-pipeline`의 출력 폴더를 기준으로 한다. 선택한 단계에 따라 일부 파일만 생긴다. **G는 genus(속), S는 species(종)**다. 속 수준 결과를 찾으려면 예시의 `S`를 `G`로 바꾼다. 같은 read가 여러 단계에 나오므로 단계나 분류 수준이 다른 표를 더하지 않는다.

### 실행 기록과 read 처리

- **최상위 폴더**<br>
  `full_pipeline_summary.tsv`에 단계별 상태, 경로와 경과 시간(초)이 있다. 설정은 `config.full.used.yaml`, 실행 명령은 `logs/full_pipeline.log`에서 확인한다.

- `figures/pipeline_overview/`<br>
  `overview.png`와 PDF, SVG는 시간과 read 수를 보여 준다. 입력은 `input/steps.tsv`와 `input/reads.tsv`다. `render.py`로 다시 그린다.

- `01_preprocess/`<br>
  `preprocess_summary.tsv`에서 원본 → fastp 후 → rRNA 제거 후 → 숙주 제거 후 → 최종 수를 본다. `clean_pct`는 최종 수 ÷ 원본 수 × 100이다. `samplesheet.clean.tsv`가 `clean_reads/`의 파일을 가리킨다.

- `02_classify/`<br>
  `classify_summary.tsv`는 기준을 통과한 수, `reports/*.cfr.tsv`는 read별 후보, `reports.tsv`는 분류 파일 목록이다. `samplesheet.classified.tsv`가 FASTQ와 분류 파일을 연결한다.

- `02_control_reads/`, `02_control_classify/`, `02_control_summary/`<br>
  자동 보정 시에 생긴다. `control_samples.tsv` → `reports.tsv` → `control_summary.tsv` 순서로 대조 시료와 선택한 기준을 확인한다.

- `03_run/`<br>
  [`report.html`과 파일 목록](#조립-결과)이 단독 `run`의 출력과 같다.

### Panel과 병합 결과

- `04_contig_bins/`는 선택 항목이다. `contig_bins.tsv`는 contig별 소속, `bin_summary.tsv`와 `split_diagnosis.tsv`는 묶음의 요약과 분리 근거를 보여 준다.
- `04_panel/`에서 `features.tsv`로 정량 단위를 확인한다. `seq2feature.tsv`가 각 서열을 정량 단위나 decoy(경쟁 서열)에 연결한다. 실제 서열은 `panel.fa`, 검색용 파일은 `index/`, 경쟁 목록은 `decoys.tsv`다.
- `04_quant_em/ledger.tsv`에서 배정, 동점, 경쟁 서열, 미정렬 수를 본다. `counts.tsv`가 panel 정량표다. `unique_counts.tsv`와 `equivalence_classes.tsv`로 어느 값이 EM에 의존하는지 확인한다.
- `04_ptx/panel_taxonomy.tsv`는 선택한 경우 정량 단위와 분류군을 연결한다. `04_taxa_S_lca/`는 보수적인 분류기 집계다. `04_taxa_S_em/`에는 분류기 EM 집계, 특성 목록, 집계 내역과 선택에 따라 `imputations/`가 있다.
- **검정 전**에 `04_taxa_S_em/merged/reconciliation.tsv`를 열어 각 시료의 합계가 맞는지 본다. `merged/counts.tsv`의 행은 정량 단위, 열은 시료다. `merged/merge_summary.tsv`에서 병합 요약을, `merged/features.tsv`에서 행 ID의 뜻을, `collapsed.tsv`가 있으면 어떤 행을 합쳤는지 확인한다. 병합 결과에는 분류기 집계가 이미 포함돼 있다.

### 그룹 간 비교

- `05_taxa_S_unc/`<br>
  `assignment_support.tsv`는 단독 배정 근거, `em_bootstrap_abundance.tsv`는 재추출에 따른 변동이다. `bootstrap/`과 `realizations/`에 반복 집계표가 있다.

- `05_bleed_S/`와 `05_bleed_S_merged/`<br>
  각각 분류기와 병합 결과에서 시료 간 혼입 가능성을 검사한다. `bleed_by_group.tsv`는 그룹별 요약, `bleed_flags.tsv`는 표시된 항목이다.

- `05_detection_S/`<br>
  `detection_summary.tsv`에서 검출 여부를, `detection_by_sample.tsv`에서 근거가 있는 시료를 본다.

- `05_da_S_em_sz/`<br>
  `ancombc2_results.tsv`에 효과 크기와 보정한 P값이 있다. 설정에 따라 `structural_zeros.tsv`와 `mi_results.tsv`도 확인한다. `volcano`와 `feature_abundance` 그림은 효과와 시료별 양을 보여 준다. `warnings.txt`와 `session_info.txt`는 경고와 실행 환경이다.

- `05_rob_S/`<br>
  `robustness_summary.tsv` → `cross_method_concordance.tsv` → `fit_status.tsv` 순서로 읽는다. [세 방법의 차이와 판정 기준](Differential-abundance.md#세-방법을-쓰는-이유)을 확인한다.

<details><summary>별도로 실행하는 명령의 결과</summary>

`detect`는 `samplesheet.detected.tsv`를 만든다. `download-refs`와 `seal-refs`는 `REFS_VERSION.tsv`에 버전을 기록한다. `config`는 설정 예시를 화면에 출력한다. `classify-audit`의 요약은 `classification_audit_summary.tsv`다. `verify-taxon`은 `competitive_summary.tsv`와 `competitive_hits.tsv`에 후보 비교를 기록한다.

`effective-abundance`의 `effective_abundance.tsv`는 길이 보정용이다. 그룹 검정에는 원래 count를 쓴다. `em-uncertainty`의 변동 요약은 `em_bootstrap_abundance.tsv`, `strain-evidence`의 묶음은 `viral_strain_clusters.tsv`, `da-resolutions`의 비교 결과는 `multi_resolution_robustness.tsv`다. [명령 27개](../Run-guide.md)에서 입력을 확인한다.

</details>

## 조립 결과

`03_run/` 또는 단독 실행 폴더의 `tables/`에서 **input_summary.tsv → read_category_by_sample.tsv → reference_by_sample.tsv** 순으로 읽는다. 몇 개가 들어왔고, 무엇으로 설명되며, 어느 reference가 그 근거인지 확인할 수 있다.

<details><summary>파일 구조 펼치기</summary>

```
results/
  report.html                  one-page summary: tables, bar chart, links to the Sankey diagrams
  samplesheet.used.tsv         the samples as the pipeline understood them
  config.used.yaml             every setting of this run (references, thresholds, subsample ...)
  references.used.json         the reference files of this run, with sizes and checksums
  MANIFEST.json                the seal of the run: checksums of the contigs and tables, written last
  unclassified_reads/          the unclassified reads of every sample (all of them, not the subsample)
     S1_R1.fastq.gz  S1_R2.fastq.gz     paired samples
     S3.fastq.gz                        single-end samples
     MANIFEST.json                      the seal of this folder
  tables/
     input_summary.tsv
     read_category_by_sample.tsv
     reference_by_sample.tsv
     contig_category.tsv
     contig_counts.tsv
     contig_names.tsv
     marker_cross_check.tsv      optional marker evidence
     resources.tsv
  figures/
     read_categories.png, .pdf, .svg
     workflow_dag/               dag.png, dag.pdf, dag.svg, render.py and input/nodes.tsv
     sankey_all_samples.html
     sankey/<sample>.html
  contigs/contigs.fa           the assembled contigs (contig_000001 ...)
  logs/pipeline.log            every command that was run, with times
  work/                        intermediate files
```

</details>

## Sankey

**어느 단계의 결과인가?** `run`은 조립에 쓴 미분류 read를 contig에 다시 정렬하고 종류별로 세어 Sankey(띠 너비로 수량을 나타낸 흐름도)를 그린다. `full-pipeline`에서는 **3단계**다. 이후의 panel 정량, EM 병합과 그룹 검정 결과는 이 그림에 들어가지 않는다.

1. 브라우저에서 `example_out/report.html`을 연다. 전체 실행이라면 `full_pipeline_report.html`의 **Read categories and Sankey diagrams**를 눌러 `03_run/report.html`로 들어간다.
2. **Sankey diagrams (interactive)**에서 **sankey_all_samples**를 누르면 전체 시료를 합친 `figures/sankey_all_samples.html`이 열린다. **S1**을 누르면 `figures/sankey/S1.html`이 열린다. 내 자료라면 `samplesheet.used.tsv`에 있는 시료 이름이 S1 자리에 들어간다.
3. 띠 위에 마우스를 올리면 수가 나온다. 양쪽 끝을 읽은 경우 두 read를 한 쌍으로 센다. HTML은 인터넷으로 Plotly를 불러온다. 인터넷이 없으면 `figures/read_categories.png`를 보거나 실행 전에 [Sankey PNG 저장](How-to-install.md#선택-사항-정적인-sankey-그림)을 설정한다.

![전체 예제에서 바이러스에 해당하는 12,997개를 보여 주는 요약 그림](../figures/example_sankey/example_sankey.png)

### S1의 띠를 결과표까지 따라가기

[예제](Quick-start.md) 결과의 `tables/` 폴더에서 세 표를 확인한다.

- **입력 → 분류와 미분류** · 7,330 = 1,300 + 6,030쌍<br>
  `input_summary.tsv`

- **미분류 → virus** · 4,500 ÷ 6,030 = **74.6%**<br>
  `read_category_by_sample.tsv`

- **Virus → 가장 가까운 서열** · A 3,000쌍, B 1,500쌍<br>
  `reference_by_sample.tsv`의 `pct_S1`

같은 4,500쌍도 S1 전체 7,330쌍으로 나누면 **61.4%**다. 분모만 달라졌다. 예제의 A는 염기서열, B는 단백질 수준에서 가장 가까운 reference다. 이 이름만으로 종을 확정하지 않는다.

전체 그림의 입력은 19,640개다. 이미 분류한 2,134개와 미분류 17,506개로 나뉜다. 세 시료의 virus 수는 4,500 + 4,800 + 3,697 = **12,997개**다. 미분류 전체 17,506개로 나누면 **74.2%**다. 시료마다 크기가 달라 백분율을 단순 평균하면 이 값과 달라진다.

<details><summary>일부만 조립하면 그림에 실제 센 수가 나올까, 추정치가 나올까?</summary>

`--subsample all`에서는 `n_virus`와 `est_virus`가 같다. 미분류 6,000개 중 1,000개만 뽑았고 100개가 맞았다면 `frac_virus`는 0.10이다. `est_virus`는 0.10 × 6,000 = 600이다. 그림에는 **추정치 600**이 나온다. 시료마다 따로 환산하고 반올림한 다음 합치므로 합계에는 작은 차이가 생길 수 있다.

마지막 열에서는 `pct_<sample>`을 100으로 나눈 뒤 해당 시료의 미분류 수를 곱해 서열별 비중을 구한다. 각 미생물 범주에서 reference별 가중치 합의 1% 이상인 상위 8개까지 이름을 표시하고 나머지는 한 띠로 묶는다. [계산과 그림 코드](../../src/unclassified_meta/plots.py)

</details>

## Category

모든 contig(read를 이어 붙여 만든 서열)와 그 contig에 속한 모든 read는 다음 label 중 하나를 받는다:

| Category | 뜻 |
|---|---|
| `host:NAME` | contig가 `NAME`으로 준 host(숙주) genome에 align된다 |
| `rRNA` | 선택한 reference에 맞는 리보솜 RNA |
| `organelle` | host나 먹이에서 온 plastid 또는 mitochondria genome (`--organelle`이나 `--organelle-species`를 줄 때만) |
| `virus` | virus genome이나 virus 단백질과 비슷하다. 또는 `--extra-virus-fasta`나 `--viroid`의 서열과 비슷하다 |
| `bacteria`, `fungi`, `human`, ... | Centrifuger나 Kraken2가 배정했다 (`--centrifuger-db`나 `--kraken2-db`를 줄 때만) |
| `protein` | 식물 단백질과 비슷하지만 host genome에서는 찾지 못했다 |
| `unclassified` | 어느 reference와도 맞지 않는 contig |
| `not_assembled` | 남겨 둔 contig에 다시 정렬되지 않은 read 또는 read 쌍 |

## tables/input_summary.tsv

sample마다 한 행이다.

```
sample  paired  classifier  total_reads  classified_reads  low_score_reads  no_hit_reads  unclassified_reads  reads_used
S1      True    kraken2     7330         1300              0                6030          6030                6030
S2      True    centrifuge  6680         834               0                5846          5846                5846
S3      False   none        5630         0                 0                5630          5630                5630
```

* `total_reads`: classifier(read를 분류군에 배정하는 프로그램) 출력에 있는 read 또는 read pair 수.
* `classified_reads`: classifier가 배정했고 `--min-score`와 `--min-hitlen`을 통과한 read.
* `low_score_reads`: 배정은 되었지만 그 threshold(기준값)에 못 미치는 read. threshold를 주지 않으면 0이다.
* `no_hit_reads`: 전혀 배정되지 않은 read.
* `unclassified_reads`: `low_score_reads` + `no_hit_reads`. 이 pipeline(여러 단계를 이은 처리 흐름)이 다루는 read다.
* `reads_used`: subsampling(일부 read만 무작위로 뽑는 일) 뒤의 수.

`classified_reads` + `low_score_reads` + `no_hit_reads`는 언제나 `total_reads`와 같다.

## tables/read_category_by_sample.tsv

주된 결과다. category마다 열이 세 개 있다:

* `n_<category>`: 센 read 수;
* `frac_<category>`: 사용한 read 중의 비율. 한 sample의 비율을 모두 더하면 1이다;
* `est_<category>`: 그 비율을 sample의 unclassified read(classifier가 배정하지 못한 read) 전체에 적용한 값.

## tables/reference_by_sample.tsv

contig가 어느 reference와 가장 잘 맞았는지 보여 준다. 예를 들면 virus 이름이다.

```
category       best_hit              best_hit_title                              n_contigs  reads_pooled  blastn_identity  diamond_identity  minimap2_identity
host:testhost  chr1                  chr1                                        1          2866                                             99.99
virus          NC_900001.1           NC_900001.1 Test virus A, complete genome   1          9500          89.78
virus          YP_900002.1           YP_900002.1 polyprotein [Test virus B]      1          3497                           100.0
```

파일에는 `pct_of_reads_used_pooled`, `tblastx_identity`, 그리고 sample마다 `pct_<sample>` 열도 있다. 위에서는 뺐다. identity(서열 일치율) 열 네 개는 맞은 contig들의 identity를 read 수로 가중한 평균이며 방법별로 따로 둔다. `blastn_identity`와 `minimap2_identity`는 염기 서열 identity이고, `tblastx_identity`와 `diamond_identity`는 아미노산 identity다. **염기 서열 identity가 낮으면, 예를 들어 virus에서 70-85 %이면, 같은 strain(계통)이나 종이 아니라 그 reference의 친척이라는 뜻이다.** `YP_`나 `NP_`로 시작하는 `best_hit`는 단백질이다. 그 contig는 단백질 수준에서만 찾은 것이다.

## tables/contig_category.tsv

contig마다 한 행이다: `length`, `category`, `layer`(배정한 검사), `method`(`blastn`, `blastn_extra`, `blastn_viroid`, `diamond_blastx`, `minimap2`, `kraken2` ...), `best_hit`, `best_hit_title`, `identity`, `cover`(contig 중 align된 비율). contig를 판단하는 데 도움이 되는 열이 다섯 개 더 있다: `circular_overlap_bp`와 `circular_unit_len`(원형 서열처럼 contig의 양 끝이 서로 반복된다), `short_contig`(1,000 bp보다 짧다), `protein_only`(DIAMOND blastx로만 찾았다), `reliability_note`. unclassified contig가 120-600 nt 단위의 원형으로 보이면 run은 `--viroid`를 가리키는 경고를 출력한다.

## tables/contig_counts.tsv, tables/contig_names.tsv, tables/resources.tsv

* `contig_counts.tsv`: contig x sample의 read count. 센 그대로다(scale하지 않았고 반올림하지 않았다). read pair 하나는 한 번만 센다. mate(pair의 한쪽 read) 1이 맞은 contig에 세고, mate 2만 맞았으면 mate 2의 contig에 센다.
* `contig_names.tsv`: 새 contig 이름, assembler(read를 이어 붙여 contig를 만드는 프로그램)가 붙인 원래 이름, 길이.
* `resources.tsv`: assembler의 peak 메모리(`max_rss_gb`), 실행 시간(`wall`), 미리 낸 추정값(`estimated_gb`), 남긴 contig 수.
  `wall`은 분:초 또는 시:분:초로 쓴다. `0:02.80`은 2.80초, `0:01:30`은 90초다. 더하기 기호는 개별 작업의 시간을 구분한다. `max_rss_gb`는 최대 사용 메모리(GiB)다.

## figures/read_categories.png

![bar chart](../figures/example_read_categories/example_read_categories.png)

* **Panel A**: sample마다 막대 하나다. 색은 unclassified read가 무엇인지를 unclassified read 중의 백분율로 보여 준다.
* **Panel B**: 같은 내용을 *전체* read 중의 백분율로 보여 준다. classifier가 이미 배정한 read는 짙은 회색이다. S3처럼 classifier 출력이 없는 sample에는 짙은 회색 부분이 없다.

## unclassified_reads/

각 sample의 unclassified read를 gzip으로 압축한 FASTQ로 담는다. 다른 분석에 바로 쓸 수 있다. classifier 출력이 없어서 모든 read가 unclassified인 sample은 입력을 그대로 복사한 파일이며, link는 만들지 않는다. `unclassified-meta extract`는 이 단계에서 멈춘다. 이 folder, `tables/input_summary.tsv`, sample sheet, log를 쓰고 assembly(read를 이어 붙여 contig를 만드는 일)는 하지 않는다.

## 봉인된 folder: MANIFEST.json과 provenance.json

모든 command는 출력 folder의 manifest(파일별 sha256을 적은 봉인 기록)를 맨 마지막에 쓴다(`MANIFEST.json`, panel(정량 대상 서열과 decoy를 모은 reference)과 그 count는 `provenance.json`). 여기에는 뒤의 command가 읽는 파일의 checksum이 들어 있다. 뒤에 오는 command는 folder를 읽기 전에 manifest를 확인하고, 파일이 없거나 바뀌었으면 멈춘다. 출력 folder 안의 파일은 고치지 않는다. 고치려면 먼저 복사한다. manifest가 없는 folder는 끝나지 않은 command의 folder다. 그 command를 다시 실행한다. slide는 [개요, seal, Stage 1](Algorithms-1-Overview-sealing-and-preprocessing.md)에 있다.

## 디스크 공간

unclassified read(대략 입력 FASTQ 크기에 unclassified 비율을 곱한 만큼), reference, 그리고 `work/`에 쓸 공간을 잡아 둔다. `work/`는 assembly 동안 pooled read(모든 sample의 read를 합친 것) 크기의 2-3배쯤이 필요하다. `--keep-work`를 주지 않으면 pooled read는 끝에 지워진다.
