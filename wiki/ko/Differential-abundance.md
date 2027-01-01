# virus와 선택한 taxa(분류군)의 differential abundance

[세 방법을 쓰는 이유](#세-방법을-쓰는-이유) · [fragment 30개 계산 예](Read-assignment.md) · [결과 파일](Outputs-explained.md#그룹-간-비교)

## 목차
* [소개](#소개)
* [설치](#설치)
* [따라 하기 예제](#따라-하기-예제)
   - [1단계. panel 만들기](#1단계-panel-만들기)
   - [2단계. 모든 sample의 read 전체 세기](#2단계-모든-sample의-read-전체-세기)
   - [3단계. metadata 파일 쓰기](#3단계-metadata-파일-쓰기)
   - [4단계. 차이 검정하기](#4단계-차이-검정하기)
* [결과 설명](#결과-설명)
* [심화 주제](#심화-주제)
   - [classifier의 taxa 더하기: taxa-table](#classifier의-taxa-더하기-taxa-table)
   - [여러 taxa에 맞는 read: EM과 imputation](#여러-taxa에-맞는-read-em과-imputation)
   - [0과 그 근거: detection](#0과-그-근거-detection)
   - [다른 library에서 넘어온 read: bleed-floor](#다른-library에서-넘어온-read-bleed-floor)
   - [table 전체의 read bootstrap: taxa-uncertainty](#table-전체의-read-bootstrap-taxa-uncertainty)
   - [같은 table에 세 가지 방법: da-robustness](#같은-table에-세-가지-방법-da-robustness)
   - [genome 길이로 나눈 count: effective-abundance](#genome-길이로-나눈-count-effective-abundance)
   - [그 밖의 command](#그-밖의-command)
* [염두에 둘 한계](#염두에-둘-한계)
* [그림으로 보는 알고리즘](#그림으로-보는-알고리즘)

## 세 방법을 쓰는 이유

**`da`는 ANCOM-BC2로 그룹 간 차이를 검정한다. `da-robustness`는 통계 방법을 바꿔도 그 차이가 유지되는지 확인한다.** 두 배 깊게 읽은 시료에서는 조성이 같아도 read 수가 두 배가 될 수 있다. 또 한 종의 비율이 커지면 다른 종의 실제 양이 그대로여도 그 비율은 작아진다. 세 방법은 이 문제를 다르게 다룬다.

| 방법 | 무엇을 확인하나? |
|---|---|
| ANCOM-BC2 | 시료마다 읽힌 비율과 측정 편향을 보정해 그룹 간 차이를 추정한다. 효과 크기와 0 처리에 따른 민감도를 본다. |
| ALDEx2 | 관찰한 수로 가능한 조성들을 여러 번 뽑고 각 항목을 기준 집합의 기하평균과 비교한다. 표본 추출의 불확실성을 반영했을 때 상대적인 차이가 남는지 본다. |
| LinDA | CLR(각 항목을 기하평균으로 나눈 뒤 로그를 취한 값)에 선형 모형을 맞춘다. 회귀계수 분포로 조성에 따른 공통 편향을 추정하고 보정한 뒤에도 차이가 있는지 본다. |

**계산 예.** 대조군이 기준일 때 ANCOM-BC2의 `lfc_`가 +0.693이면 비교군의 추정량이 약 2배다. 같은 비교의 `q_`(다중 검정 보정 P값), `passed_ss_`(0 처리에 대한 민감도 검사)도 확인한다. `diff_robust_`는 ANCOM-BC2 안에서의 판정이다. 여기서 ALDEx2와 LinDA는 log2 기반 계수를 사용한다. 계수의 크기를 그대로 비교하지 말고 같은 비교에서 방향과 유의성을 본다.

1. `fit_status.tsv`에서 계산이 성공했는지 확인한다. 계산하지 못한 항목과 유의하지 않은 항목을 구분한다.
2. `cross_method_concordance.tsv`에서 방향을 본다. 두 방법에서 증가하고 `q < 0.05`이며 세 번째에서 `q = 0.12`라면 두 방법이 증가를 지지한 것이다. 세 번째에서 유의하게 감소했다면 방향이 충돌한다.
3. `robustness_summary.tsv`의 `conclusion`을 확인한다. 두 방법이 일치해도 곧바로 `high_confidence`가 되지는 않는다. 배정 근거, 재추출 후 안정성, 생물학적 반복 하나를 뺐을 때의 영향을 함께 본다. 한 그룹에서만 나타나는 structural zero(구조적 0)는 별도로 해석한다.

세 방법은 같은 시료를 사용한다. 각 방법의 P값을 평균하지 않는다. MaAsLin 3는 필요할 때 추가하는 네 번째 방법이다. [동점 read가 정량표에 들어가는 과정](Read-assignment.md) · [실행 명령](#같은-table에-세-가지-방법-da-robustness)

[시료 40개의 실제 비교](IBD40.md)에서 ANCOM-BC2의 q값 기준, 0 처리에 대한 민감도, 여러 방법의 일치 여부가 어떻게 다른 판정으로 이어지는지 확인한다.

## 소개

**답하려는 질문.** "처리한 식물에 대조군보다 virus X가 더 많은가?" `unclassified-meta run`이 unclassified read(classifier가 배정하지 못한 read)에서 찾은 virus나 그 밖에 선택한 group을 두고 이 질문에 답한다. 이것이 differential abundance(group 사이의 풍부도 차이 검정)다.

**`run`만으로는 부족한 이유.** `run`의 백분율은 unclassified read를, 그것도 흔히 일부만 뽑은 read를 설명한다. sample group 사이의 통계 비교에는 더 엄격한 자료가 필요하다. 모든 sample의 모든 read를 하나의 규칙으로, 같은 서열에 대해, 정확히 한 번씩 세어야 한다. 그래서 `run`의 결과로 작은 reference인 *panel*(정량 대상 서열과 decoy를 모은 reference)을 만들고, 모든 sample의 read를 panel에 대해 센다. classifier(read를 분류군에 배정하는 프로그램)가 배정한 taxa도 한 rank(종, 속 같은 분류 단계)에서 같은 table에 더할 수 있다.

```mermaid
flowchart TB
    R["unclassified-meta run<br/>(you already have this: contigs + what each contig is)"]
    B["panel-build<br/>features = virus contigs + the reference genomes they match<br/>decoys = host genome, rRNA, the other contigs"]
    Q["panel-quant<br/>ALL reads of every sample -> Bowtie 2 -> one outcome per read pair"]
    C["counts.tsv (feature x sample)<br/>ledger.tsv (where every read pair went)"]
    M["metadata.tsv<br/>sample, group"]
    D["da (ANCOM-BC2 in R)<br/>which features differ between groups"]
    O["ancombc2_results.tsv, volcano plot, abundance plot"]
    T["taxa-table (optional)<br/>the classifier's taxa at one rank,<br/>merged in as background features"]
    R --> B --> Q --> C --> D --> O
    M --> D
    T -.-> C
```

이 page 전체에서 쓰는 말이 셋 있다:

* **Feature**: count table의 한 행이다. 자료로 구별할 수 있는 한도 안에서 virus 하나, 또는 다른 대상 하나다. feature는 가장 가까운 알려진 reference genome의 이름을 따른다: `X`(contig(read를 이어 붙여 만든 서열)가 reference genome X와 염기 서열 identity(서열 일치율) 95 % 이상으로 맞는다), `X-like`(X와 그보다 덜 가깝게 맞는다. X 자체가 아니라 X의 친척이다), `X-like (protein only)`(비슷한 genome은 알려져 있지 않고 X의 단백질만 비슷하다), `unmatched sequence cluster N`(아무것과도 맞지 않는 contig. `unclassified` category를 넣을 때만 생긴다), `X (reference genome)`(`X-like` feature의 reference genome. 따로 둔다).
* **Decoy**: 대상이 아닌 read를 받아 내려고 panel에 넣는 서열이다: host(숙주) genome, rRNA, 그리고 run의 나머지 contig. decoy의 read는 보고만 하고 검정하지 않는다.
* **Fragment**: read pair 하나, 또는 single-end read 하나다. fragment 하나는 한 번만 센다.

이 page의 command는 모두 `main`(version 0.1.0)에 들어 있다. `unclassified-meta da --help`로 자기 checkout에 있는지 확인할 수 있다.

## 설치

세는 command는 `unclassified_meta` 환경을 쓴다. 검정(`da`, `da-robustness`)은 두 번째 환경 `unclassified_meta_r`의 R package를 실행한다:

```console
micromamba create -y -f environment-r.yml
export UNCLASSIFIED_META_RSCRIPT=$(micromamba run -n unclassified_meta_r which Rscript)
```

이 환경에는 ANCOM-BC2, ALDEx2 1.42.0, MicrobiomeStat 1.4(LinDA)가 들어 있다. 선택적인 네 번째 방법인 MaAsLin 3 1.5.8도 같은 환경에 설치한다. [설치하기](How-to-install.md#선택-사항-differential-abundance용-r-환경)를 본다. 변수 대신 command마다 `--rscript`를 주어도 된다.

## 따라 하기 예제

끝난 `run`(여기서는 `results/`, [Quick start](Quick-start.md)를 본다), 그 run에 쓴 FASTQ 파일(여기서는 `reads/`), 그리고 group당 sample 2개 이상이 필요하다.

#### 1단계. panel 만들기

```console
unclassified-meta panel-build --run results -o panel -t 16
```

이 command는 run의 host genome, rRNA, virus reference를 다시 쓰고 feature 목록을 출력한다. 목록을 확인한다. virus contig는 모두 feature의 일부가 되며, match가 약한 짧은 contig도 마찬가지다. 믿는 contig만 남기려면 그 이름(`results/tables/contig_category.tsv`의 첫 열)을 파일에 적어 `--contigs`로 준다. 그 밖에 쓸모 있는 옵션: `--categories virus,bacteria`(어느 contig category를 feature로 삼을지. 기본값 `virus`), `--extra-targets genomes.fa`(자기 target genome. 서열 하나가 feature 하나), `--same-identity 95`(`X`와 `X-like`를 가르는 기준).

#### 2단계. 모든 sample의 read 전체 세기

원래의 FASTQ 파일을 준다. `run`에 준 것과 같은 folder나 sample sheet다:

```console
unclassified-meta panel-quant --panel panel --input-dir reads -o quant -t 16
```

read pair마다 Bowtie 2로 panel에 align하고, 결과를 정확히 하나 준다:

| read pair에 일어난 일 | 세는 곳 |
|---|---|
| 가장 좋은 match가 모두 한 feature에 있다 | 그 feature에 한 번 |
| 가장 좋은 match가 feature 둘 이상에 있다 | `ambiguous` (어느 feature에도 세지 않는다) |
| feature와 decoy에 똑같이 잘 맞는다 | `ambiguous_decoy` |
| decoy class 둘 이상에 똑같이 잘 맞고 feature에는 맞지 않는다 | `decoy_mixed` |
| host genome, rRNA, 또는 나머지 contig에만 맞는다 | `decoy_host:<name>`, `decoy_rrna`, `decoy_other_contigs` |
| panel의 어느 것과도 맞지 않는다 | `unmapped` |

한 sample의 결과를 모두 더한 값이 그 sample의 read pair 수와 다르면 프로그램이 멈춘다.

#### 3단계. metadata 파일 쓰기

`metadata.tsv`는 tab으로 나눈 파일이다. `quant/counts.tsv`의 sample 이름이 든 `sample` 열, 비교할 group이 든 열 하나가 필요하고, 다른 열은 더 넣어도 된다:

```
sample	group	batch
plantA1	control	b1
plantA2	control	b2
plantB1	infected	b1
plantB2	infected	b2
```

#### 4단계. 차이 검정하기

```console
unclassified-meta da --counts quant/counts.tsv --features quant/features.tsv --metadata metadata.tsv \
    --group group --reference-level control -o da \
    --rscript "$(micromamba run -n unclassified_meta_r which Rscript)"
```

`--reference-level`은 다른 group을 견주는 기준 group이다. 다른 열을 보정하려면 `--formula "group + batch"`를 쓴다. P value는 기본으로 BH로 보정한다(`--p-adjust`). 같은 식물, plot, 동물에서 sample을 여럿 얻었으면 그것을 적은 metadata 열을 알려 준다:

```console
unclassified-meta da --counts quant/counts.tsv --features quant/features.tsv --metadata metadata.tsv \
    --group group --reference-level control --rand-formula "(1|unit)" -o da --rscript "$UNCLASSIFIED_META_RSCRIPT" -t 4
```

`(1|unit)`은 unit마다 자기 기준 수준을 준다(random intercept. ANCOM-BC2가 lme4로 맞춘다). 그 열이 없거나 모든 unit에 sample이 하나뿐이면 command가 멈추고, unit이 3개보다 적은 group이 있으면 경고한다.

## 결과 설명

```
panel/
  features.tsv        the features: id, label, closest reference, identity class, number and length of sequences
  seq2feature.tsv     which panel sequence belongs to which feature or decoy
  decoys.tsv          the decoy sets
  panel.fa, index/    the panel sequences and their Bowtie 2 index
  provenance.json     input files with checksums, tool versions, parameters, reference release
quant/
  counts.tsv          raw read-pair counts, feature x sample (the input of the test)
  ledger.tsv          per sample: read pairs in, assigned to features, ambiguous, decoys, unmapped, time, memory
  features.tsv        copy of the panel's feature table
  provenance.json     panel id, Bowtie 2 options, input files, reads scope (all reads or unclassified reads)
da/
  ancombc2_results.tsv   one row per tested feature (lines starting with # give version, settings and warnings)
  volcano.png/.pdf       effect size against significance
  feature_abundance.png/.pdf   share of each sample's assigned read pairs, per group, for the top features
  structural_zeros.tsv   only with --struc-zero
  mi_results.tsv         only with --imputations: the fits combined with Rubin's rules
  warnings.txt, session_info.txt
```

**통계보다 `ledger.tsv`를 먼저 본다.** `ambiguous`가 크면 두 feature가 너무 비슷해서 구별하지 못한다는 뜻이다. panel에 virus만 들어 있으면 `unmapped`가 큰 것이 정상이다. `assigned_to_features`가 아주 적은 sample은 정보가 거의 없다.

**`ancombc2_results.tsv` 읽기.** "infected 대 control" 비교에서는 열 이름이 `_groupinfected`로 끝난다:

* `lfc_...`: log fold change(자연로그. log2로 바꾸려면 0.693으로 나눈다). 양수이면 기준 group보다 그 group에 더 많다.
* `q_...`: feature 수에 맞춰 보정한 P value.
* `diff_...`: `q`가 alpha(0.05)보다 작으면 `TRUE`.
* `diff_robust_...`: feature가 유의하고 **동시에** 그 결과가 0인 count를 다루는 방식에 달려 있지 않으면 `TRUE`. **이 열을 답으로 쓴다.**
* `passed_ss_...`: 0을 다루는 방식에 대한 확인(pseudo-count sensitivity)만 따로 적은 열.

## 심화 주제

### classifier의 taxa 더하기: taxa-table

panel에는 unclassified read에서 찾은 것이 들어 있다. `taxa-table`은 classifier가 배정한 것을 한 rank에서 taxon x sample table로 만들고, panel table과 합칠 수 있다. 그러면 둘을 한 번에 검정할 수 있고, ANCOM-BC2의 bias 보정에 필요한 많은 배경 feature도 생긴다. Kraken 형식 report에서 만들 때:

```console
unclassified-meta taxa-table --input-dir reports --suffix .quant.kreport --report-format centrifuger-quant --rank S \
    --drop-lineage Viridiplantae,Metazoa --namespace cfr_core_nt -o taxa
```

Centrifuge나 Centrifuger의 read별 출력(`--per-read`, index의 taxonomy와 함께)에서 만들면 두 쪽 사이에서 read가 하나도 빠지지 않는다:

```console
unclassified-meta taxa-table --input-dir cfr --suffix .cfr.tsv --per-read \
    --nodes nodes.dmp --names names.dmp --taxonomy-name ncbi_core_nt_2025 \
    --min-score 49 --min-hitlen 22 --rank S --drop-lineage Viridiplantae,Metazoa -o taxa
```

panel과 합치려면 두 read 집합이 겹치지 않도록 panel을 unclassified read에 대해 세고 `--merge-panel`을 더한다:

```console
unclassified-meta panel-quant --panel panel --input-dir results/unclassified_reads -o quant_un -t 16
unclassified-meta taxa-table --input-dir reports --suffix .quant.kreport --report-format centrifuger-quant --rank S \
    --merge-panel quant_un/counts.tsv -o taxa
```

`taxa/`에는 `counts.tsv`, `features.tsv`(ID는 `namespace|taxID|rank`), `ledger.tsv`(sample마다 들어온 read, unclassified, threshold(기준값) 미만, 뺀 lineage, 그 rank에 남긴 것, rank 위에서 풀리지 않은 것. 부분의 합은 입력과 같다)가 들어 있다. `taxa/merged/`에는 `da`에 줄 합친 `counts.tsv`와 `features.tsv`, 그리고 `reconciliation.tsv`가 들어 있다: classified 쪽 + unclassified 쪽 = sample의 전체 read이며, 맞지 않으면 merge가 멈춘다. 전체 read에 대해 센 panel에는 대신 `--panel-lineage Viruses`가 필요하다. 이 옵션은 classifier 쪽에서 그 lineage를 뺀다.

같은 생물의 read가 양쪽에 다 있는 경우가 많다. `panel-taxonomy`는 panel feature마다 classifier taxonomy의 taxID(NCBI 분류군 번호)를 주고, `taxa-table --merge-panel --panel-taxonomy`는 feature를 그 taxon의 행에 더한다. 그러면 생물 하나가 feature 하나가 된다:

```console
unclassified-meta panel-taxonomy --panel panel --write-fasta panel_targets.fa
centrifuger -x cfr_nr -k 5 -u panel_targets.fa -t 16 > panel_targets.cfr.tsv        # the reads' index and -k
unclassified-meta panel-taxonomy --panel panel --classified panel_targets.cfr.tsv \
    --nodes cfr_nr.nodes.dmp --names cfr_nr.names.tsv -o ptx
```

### 여러 taxa에 맞는 read: EM과 imputation

[LCA, EM, posthoc, Joint EM으로 같은 시료를 계산한 예](Read-assignment.md)에서 분류군 배정과 두 표의 병합을 구분한다.

Centrifuger를 `-k` 1보다 크게 돌리면 read에 똑같이 잘 맞는 taxon을 모두 적고, panel fragment도 두 feature에 똑같이 잘 align될 수 있다. 기본으로는 그런 read를 LCA(가장 낮은 공통 조상)에 주거나(`taxa-table --assign lca`) `ambiguous`로 적는다(`panel-quant --ambiguous ledger`). `--assign em`과 `--ambiguous em`을 주면 EM(여러 후보에 맞는 read를 추정 비율로 나누는 반복 계산)이 그 read를 후보들의 추정 풍부도에 따라 나누고, `--imputations M`은 그런 read를 후보 하나에 뽑아 넣은 정수 table(imputation)을 M개 더 쓴다. `da --imputations`는 table마다 ANCOM-BC2를 맞추고 그 결과를 Rubin's rules로 합친다. 그래서 검정에 read 배정의 불확실성이 들어간다:

```console
# Count only unclassified fragments for this merge
unclassified-meta panel-quant --panel panel --input-dir results/unclassified_reads --ambiguous em --imputations 10 -o quant_em
# taxa: Centrifuger -k 5 output, EM shares, 10 imputations
unclassified-meta taxa-table --reports reports.tsv --per-read --nodes cfr_nr.nodes.dmp --names cfr_nr.names.tsv \
    --taxonomy-name cfr_nr_2026 --rank S --drop-lineage Viridiplantae,Metazoa \
    --assign em --imputations 10 --merge-panel quant_em/counts.tsv --panel-taxonomy ptx/panel_taxonomy.tsv -o taxa_S
# test: the expected table plus every imputation, combined
unclassified-meta da --counts taxa_S/merged/counts.tsv --features taxa_S/merged/features.tsv --metadata meta.tsv \
    --group condition --reference-level healthy --formula "condition + plant" --imputations -o da_S
```

양쪽에 같은 수의 imputation을 준다. folder에는 `unique_counts.tsv`(후보가 그 행 하나뿐인 read 수), `equivalence_classes.tsv`, `imputations/`가 더해지고, `da`는 `mi_results.tsv`를 쓴다. 여기서 `fmi_<term>`은 분산 가운데 배정에서 오는 몫이다. `fmi`가 0.3보다 작으면 imputation 10개로 충분하다. `--merge-mode joint-em`은 따로 맞춘 두 table을 더하는 대신 classifier 쪽과 panel 쪽에 걸쳐 EM을 한 번 맞춘다.

### 0과 그 근거: detection

EM에서는 어떤 group에 자기만의 read가 없는 feature도 나눠 가진 read의 일부를 받을 수 있다. 그러면 ANCOM-BC2는 0이 아닌 count를 보고 structural zero(한 group의 모든 sample에서 0인 경우)로 부르지 않는다. EM 값은 그대로 둔다. `detection`은 0의 모양이 무엇에 기대고 있는지 보여 준다:

```console
unclassified-meta detection --em taxa_S_em --lca taxa_S_lca --metadata meta.tsv --group condition -o det_S
```

`--em`은 `taxa-table --per-read --assign em` folder이고, `--lca`(선택)는 같은 read의 `taxa-table --assign lca` folder다. 모든 source에 ANCOM-BC2의 규칙(0이 아닌 count는 present)을 쓰며 threshold는 적용하지 않는다. 출력: `detection_by_sample.tsv`(feature와 sample마다 LCA count, unique count, EM expected count, imputation 평균), `detection_by_group.tsv`(feature와 group마다 source별 present sample 수와 read 수, 그리고 모든 sample이 0인지), `detection_summary.tsv`(feature마다 한 행이며 "no unique-read support in L; EM expected count there comes only from shared reads" 같은 `interpretation`이 붙는다).

### 다른 library에서 넘어온 read: bleed-floor

한 lane(같이 sequencing된 library 묶음)에서 sequencing한 library(sequencing 한 번에 올린 sample 하나)끼리는 read의 작은 몫을 주고받는다(index hopping, carry-over). 어떤 library에 read가 수백만 개 있는 virus는, 그 virus가 없는 library에서도 수십에서 수천 개의 read로 나타난다. `bleed-floor`는 lane에서 가장 풍부한 taxa로 sample별 누출 비율을 추정하고, 0이 아닌 count 가운데 누출로 설명되는 크기를 넘지 못하는 것을 보고한다. **count는 하나도 바꾸지 않는다.** floor는 검정 옆에 두고 읽는 근거다.

```console
unclassified-meta bleed-floor --counts taxa_S_em/counts.tsv --metadata meta.tsv --group condition -o bleed_S
```

sample을 여러 lane에서 sequencing했으면 `--lane lane`(metadata 열)을 더하고, 일부 sample에 없다고 알려진 taxa가 있으면 `--absent-markers absent.tsv`를 더한다. 출력: `bleed_rates.tsv`(sample별 비율), `bleed_markers.tsv`(그 근거인 marker taxa), `bleed_flags.tsv`(칸마다 기대 누출, floor, 그리고 flag `zero`, `below_bleed_floor`, `above_bleed_floor`, `no_rate`), `bleed_by_group.tsv`(feature와 group마다. `bleed_only_zero`는 ANCOM-BC2의 규칙으로는 present이지만 floor를 넘는 sample이 없다는 뜻이다). `detection --bleed-floor bleed_S`는 floor를 detection 근거 옆에 놓는다.

### table 전체의 read bootstrap: taxa-uncertainty

`taxa-uncertainty`는 `taxa-table --per-read --assign em` folder나 그 `merged/` folder에 대해 sample마다 read를 다시 뽑고(bootstrap, read를 복원 추출해 다시 계산하는 일) EM을 다시 맞추어, bootstrap table과 posterior realization(애매한 read를 무작위로 배정해 만든 table)을 쓴다:

```console
unclassified-meta taxa-uncertainty --taxa-table taxa_em/merged --bootstraps 100 --realizations 20 -t 8 -o taxa_unc
```

출력에는 `bootstrap/counts_NNN.tsv`, `em_bootstrap_abundance.tsv`, `assignment_support.tsv`(feature마다 EM count 가운데 unique read의 몫)가 들어 있다. bootstrap은 read sampling과 read 배정의 불안정성을 잰다. biological replication이 아니다. bootstrap table을 replicate로 세지 않으며 그 P value를 합치지도 않는다. panel table만 있을 때는 `em-uncertainty --quant quant98 -o unc98 -t 8`이 같은 일을 한다.

### 같은 table에 세 가지 방법: da-robustness

`da-robustness`는 같은 sample, formula, feature에 ANCOM-BC2, ALDEx2, LinDA를 돌리고, bootstrap table과 realization table에서, sample을 하나씩(또는 `--unit`을 하나씩. 예: 식물 하나씩) 빼고서, 그리고 다른 prevalence cut에서 다시 맞춘다:

```console
unclassified-meta da-robustness --taxa-uncertainty taxa_unc --metadata meta.tsv --group condition \
    --formula 'condition + plant' --unit plant --bootstrap-fits 20 --realization-fits 20 -t 12 -o da_taxa
```

`robustness_summary.tsv`는 네 가지를 서로 다른 열에 둔다: 서열 배정의 confidence, 풍부도 추정의 안정성, differential abundance의 근거, 방법 사이의 일치. `conclusion`은 feature가 두 가지 이상의 방법에서 같은 방향으로 유의하고, bootstrap과 realization에서 안정적이고, 배정이 low가 아니고, 풍부도가 unstable이 아니고, 어느 한 sample이나 unit이 결과를 좌우하지 않을 때에만 `high_confidence`다. 그 밖에 유의한 것은 모두 `exploratory`다. 다른 table: `cross_method_concordance.tsv`, `differential_abundance_stability.tsv`, `replicate_sensitivity.tsv`(leave-one-out), `unit_level.tsv`(`--unit`을 줄 때: unit에 대한 exact test), `share_check.tsv`(효과가 그 feature의 table 내 몫의 변화와 맞는가), 그리고 report `robustness_report.md`.

세 방법 모두에서 유지되는 결과는 "Robust across three complementary differential abundance frameworks"라고 쓴다. 세 방법은 같은 read를 분석하므로 서로 독립인 확인이 아니다. `--methods ancombc2,aldex2,linda,maaslin3`은 MaAsLin 3을 네 번째 방법으로 더한다. 기본으로 MaAsLin 3은 concordance에는 들어가지만 `high_confidence` 규칙에는 들어가지 않는다.

### genome 길이로 나눈 count: effective-abundance

세포 수가 같아도 긴 genome은 짧은 genome보다 read를 많이 낸다. `effective-abundance`는 봉인된 table의 count를 read가 나올 수 있는 길이 `L_eff = max(L - fragment length + 1, 1)`로 나누어, 1,000 bp당 read 수(RPK)와 상대 풍부도를 쓴다. table을 읽기만 하며, `da`가 쓰는 count는 바꾸지 않는다:

```console
unclassified-meta effective-abundance --table 04_taxa_S_em/merged \
  --panel 04_panel --size-table genome_sizes.tsv --fragment-length 250 -o 05_eff_abundance_S
```

`--size-table`은 열이 둘인 TSV다: taxID, 서열 ID 또는 accession, 그리고 bp 단위의 genome 길이. 출력: `effective_lengths.tsv`, `rpk_matrix.tsv`, `effective_abundance.tsv`.

### 그 밖의 command

| Command | 하는 일 |
|---|---|
| `strain-evidence` | virus contig들이 서로, 그리고 reference genome과 어떤 관계인지: 97/98/99 % cluster, chimera flag, read에 기반한 local haplotype |
| `em-uncertainty` | `panel-quant` table의 unique read 대 shared read 근거, read bootstrap, posterior realization |
| `da-resolutions` | `da-robustness` 결과가 clustering resolution(97, 98, 99 %) 사이에서 일치하는지 |
| `contig-bin` | match가 없는 contig를 bin(같은 생물에서 온 것으로 묶은 contig 집합)으로 묶는다(서열 조성, sample 사이의 co-abundance, read pair 연결). `panel-build --contig-bins`에 쓴다 |
| `classify-audit` | 주어진 threshold에서 Centrifuger 분류를 read 단위로 결산한다 |
| `verify-taxon` | 서열을 target genome과 그 가까운 이웃이나 organelle에 대해 competitive BLASTN으로 확인한다 |

앞의 셋은 서열 cluster 하나가 feature 하나인 panel에 함께 쓴다:

```console
unclassified-meta strain-evidence --run run --input-dir reads -o strains          # --identity 97,98,99
unclassified-meta panel-build --run run -o panel98 --strain-clusters strains/viral_strain_clusters.tsv \
    --strain-resolution 98
unclassified-meta panel-quant --panel panel98 --input-dir reads --ambiguous em -o quant98
unclassified-meta em-uncertainty --quant quant98 -o unc98 -t 8
unclassified-meta da-robustness --em-uncertainty unc98 --features quant98/features.tsv --metadata meta.tsv \
    --group condition --formula 'condition + plant' --unit plant -t 12 -o da98
unclassified-meta da-resolutions --run 97=da97 --run 98=da98 --run 99=da99 -o resolutions
```

97/98/99 % cluster는 조작적으로 정한 서열 cluster다. 서로 닮은 contig일 뿐, 입증된 strain(계통)이 아니다.

## 염두에 둘 한계

* **Replicate(반복 sample).** 검정에는 biological replicate가 필요하다. group당 sample이 2개보다 적으면 멈추고 5개보다 적으면 경고한다. group당 2~4개로는 큰 차이만 찾아낼 수 있다.
* **작은 panel.** ANCOM-BC2는 모든 feature를 함께 보고 그 대부분은 변하지 않는다고 가정해서 sequencing depth(sample당 읽은 read 수)를 보정한다. virus panel에서 흔한 것처럼 feature가 50개보다 적으면 이 보정이 약해지고, 결과는 "이 virus가 panel의 다른 feature에 견주어 변했다"로 읽어야 한다. 해결책은 classifier의 taxa를 배경 feature로 더하는 것이다(`taxa-table --merge-panel`).
* **RNA-seq는 생물의 풍부도가 아니다.** RNA-seq에서 count는 그 virus나 생물에서 나온 RNA의 양이다. DNA shotgun read에서는 genome의 풍부도에 더 가깝다.
* **`X-like`는 종이 아니라 가장 가까운 reference로 묶은 것이다.** 유의한 feature는 종 이름을 붙이기 전에 그 contig를 살펴봐야 한다.
* **read가 없다고 그 생물이 없는 것은 아니다.** 어떤 group에서 read가 0인 feature는 검출 한계 아래일 수 있다. `--struc-zero`(정말로 없는 것으로 다룬다)는 기본으로 꺼져 있다. 켜면 ANCOM-BC2가 자기 규칙(0이 아닌 count는 present)을 쓰고, 표시된 feature를 검정에서 빼며, 프로그램은 `structural_zeros.tsv`를 쓴다. count를 반올림하거나 자르지 않는다.

## 그림으로 보는 알고리즘

단계마다 손으로 확인할 수 있는 작은 예제를 그린 slide가 있다:

* [Panel과 EM](Algorithms-3-Panel-and-EM.md): `panel-build`, `panel-quant`, EM 배정, 그 불확실성.
* [Taxa table](Algorithms-4-Taxa-tables.md): `taxa-table`, joint EM, `effective-abundance`, `panel-taxonomy`.
* [통계](Algorithms-5-Statistics.md): `bleed-floor`, `detection`, imputation을 쓰는 `da`, `da-robustness`.
* [학습 model](Algorithms-6-Learned-models.md)과 [Rust helper와 benchmark](Algorithms-7-Native-helpers-and-benchmarks.md).

모든 옵션과 출력 열의 자세한 설명은 [Reference](../Reference.md)의 10-12절에 있다.

## 실제 사례

[공개 시료의 검출 수](Benchmarks.md)와 [실행 예제](../Panel-example.md)를 참고한다.
