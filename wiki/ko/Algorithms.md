## 소개

이 페이지들은 `unclassified-meta`의 알고리즘을 그림 한 장씩으로 설명한다. 그림마다 손으로 확인할 수 있는 작은 숫자 예제를 한 단계의 입력에서 출력까지 따라간다.

* 알고리즘 하나에 그림 한 장이고, 16:9라서 랩 미팅에 바로 띄울 수 있다.
* 그림의 숫자는 각 그림의 script가 `input/` 폴더의 파일에서 계산한다.
* 이름, 옵션, 기본값은 코드에서 읽었다. 코드와 README가 다르면 그림은 코드를 따르고, 그 사실을 한계 절에 적는다.
* 그림마다 단계를 글로 풀고 구현 함수를 적은 페이지로 이어진다.
* 그림 안의 글자는 영어다.

[English](../Algorithms.md)

## 그림

### 전체 흐름, 봉인된 폴더, Stage 1

workflow 전체를 한 장에 담은 그림, 단계를 잇는 seal, 그리고 read 정리.

#### [raw read에서 differential abundance까지 다섯 stage](Algorithms-1-Overview-sealing-and-preprocessing.md#raw-read에서-differential-abundance까지-다섯-stage)

[![raw read에서 differential abundance까지 다섯 stage](../figures/alg01_overview/alg01_overview.png)](Algorithms-1-Overview-sealing-and-preprocessing.md#raw-read에서-differential-abundance까지-다섯-stage)

(a) `full-pipeline`의 다섯 stage. Stage 1에서 3까지는 각각 command 하나(`preprocess`, `classify-reads`, `run`)이고 상자는 그 안의 단계다. Stage 4와 5에서는 상자 하나가 command 하나이고, 오른쪽에 그 command가 쓰는 폴더를 적었다. 점선 상자는 선택 사항이다. 각 stage 아래의 종이 모양은 seal(출력 폴더를 manifest로 봉인하는 일)된 출력이고, 다음 stage가 이것을 읽는다. (b) RNA mode인 예시 sample 하나의 read pair. 왼쪽 막대는 raw pair 10,000개를 Stage 1에서 제거된 pair와 clean pair 4,000개로 나눈다. 오른쪽 막대는 그 4,000개를 classifier(read를 분류군에 배정하는 프로그램) 쪽과 panel(정량 대상 서열과 decoy를 모은 reference) 쪽으로 나누고, 여섯 부분을 더하면 다시 전체가 된다.

#### [출력 폴더는 마지막에 seal하고, 읽기 전에 확인한다](Algorithms-1-Overview-sealing-and-preprocessing.md#출력-폴더는-마지막에-seal하고-읽기-전에-확인한다)

[![출력 폴더는 마지막에 seal하고, 읽기 전에 확인한다](../figures/alg02_seal_verify/alg02_seal_verify.png)](Algorithms-1-Overview-sealing-and-preprocessing.md#출력-폴더는-마지막에-seal하고-읽기-전에-확인한다)

(a) `taxa-table`이 출력 폴더 하나를 다시 쓰는 동안의 네 시점: 앞선 실행이 seal한 상태, `begin()` 뒤, 파일을 쓴 뒤, `seal()` 뒤. 각 행은 파일 하나와 그 sha256의 앞 글자들이고, 회색 행은 없는 파일이다. 상자 아래의 줄은 그 시점에 consumer(다른 단계의 출력을 읽는 단계)가 폴더를 받아들이는지 알려 준다. (b) `seal()`이 쓰는 manifest(파일별 sha256을 적은 봉인 기록). (c) `verify()`의 확인 항목을 코드 순서대로 적었다. (d) seal된 폴더에 가한 변경 네 가지와 다음 단계가 내는 오류. checksum과 메시지는 script가 예시 파일에서 계산한다.

#### [Stage 1: 품질이 낮은 read, rRNA read, host read를 제거한다 (preprocess)](Algorithms-1-Overview-sealing-and-preprocessing.md#stage-1-품질이-낮은-read-rrna-read-host-read를-제거한다-preprocess)

[![Stage 1: 품질이 낮은 read, rRNA read, host read를 제거한다 (preprocess)](../figures/alg03_preprocess/alg03_preprocess.png)](Algorithms-1-Overview-sealing-and-preprocessing.md#stage-1-품질이-낮은-read-rrna-read-host-read를-제거한다-preprocess)

(a) `preprocess`의 filter. 모든 sample이 fastp를 거친다. 그다음 RNA 실행은 BBDuk와 SortMeRNA로 rRNA read를, STAR로 host(숙주) read를 제거하고, DNA 실행은 Bowtie 2와 samtools로 host read를 제거한다. 점선 상자는 선택 단계로, 두 mode 모두에서 Bowtie 2로 host organelle genome에 맞는 read를 제거한다. 화살표 위의 이름은 `preprocess_summary.tsv`의 열이고, 예시 sample 두 개의 수를 함께 적었다. (b) DNA mode의 read pair 여섯 개. 두 mate(pair의 한쪽 read)가 모두 unmapped(맞는 자리가 없음)일 때만 pair가 남는다. (c) 이 stage가 쓰는 파일과 두 예시의 summary 행. (d) 두 예시에서 각 단계 뒤에 남은 read pair, 그리고 mode를 정하지 않았을 때 `full-pipeline`이 domain마다 쓰는 mode.

### Stage 2와 3: 분류, threshold, assembly

read가 classified 또는 unclassified가 되는 과정, threshold를 확인하는 방법, unclassified read의 처리.

#### [read를 하나씩 분류한 뒤, 두 threshold를 넘는 배정만 남긴다](Algorithms-2-Classification-and-assembly.md#read를-하나씩-분류한-뒤-두-threshold를-넘는-배정만-남긴다)

[![read를 하나씩 분류한 뒤, 두 threshold를 넘는 배정만 남긴다](../figures/alg04_classify_thresholds/alg04_classify_thresholds.png)](Algorithms-2-Classification-and-assembly.md#read를-하나씩-분류한-뒤-두-threshold를-넘는-배정만-남긴다)

pipeline(여러 단계를 이은 처리 흐름)의 Stage 2이다. (a) `classify-reads`는 sample마다 Centrifuger를 돌리고 read별 출력을 그대로 둔다. 출력은 배정 하나에 한 줄이다. read 8개의 toy(설명용으로 만든) 줄 10개로 규칙을 보인다. 한 줄은 서열과 taxon(분류군)을 가리키고 score와 hit length(read에서 reference와 맞은 길이)가 `--min-score`와 `--min-hitlen`에 이를 때 받아들인다. read 하나는 classified, low score, unclassified 중 하나가 된다. (b) 뒤집은 control read(서열을 뒤집어 만든 대조 read)는 어느 genome과도 맞지 않는다. 그래서 어떤 threshold(기준값)에서 여전히 분류되는 control read의 비율이 chance-hit rate(chance hit, 곧 우연히 생긴 배정의 비율)이다. plot은 toy control read 200개와 toy real read 200개로 구한 이 비율과, 거기서 나온 FDR(거짓 발견 비율) 상한, 그리고 `--min-hitlen auto`가 고르는 cell(threshold 조합 하나)을 보인다. (c) `classify-audit`는 고른 threshold를 넘는 read의 비율과, 그 가운데 우연을 넘는 몫(beyond chance)을 보고한다.

#### [unclassified read를 assemble한 뒤, contig마다 category 하나를 준다](Algorithms-2-Classification-and-assembly.md#unclassified-read를-assemble한-뒤-contig마다-category-하나를-준다)

[![unclassified read를 assemble한 뒤, contig마다 category 하나를 준다](../figures/alg05_assemble_classify_contigs/alg05_assemble_classify_contigs.png)](Algorithms-2-Classification-and-assembly.md#unclassified-read를-assemble한-뒤-contig마다-category-하나를-준다)

pipeline의 Stage 3(`run`)이다. (a) classifier의 배정이 받아들여지지 않은 read를 sample마다 추출하고, subsample(일부만 무작위로 뽑는 일)하고, 모든 sample의 것을 pool(한데 합치는 일)해 한 번에 assemble(read를 이어 붙여 contig를 만드는 일)한다. 300 bp 이상인 contig(read를 이어 붙여 만든 서열)만 남기고 이름을 새로 붙인다. (b) 그다음 모든 contig가 evidence layer(근거를 하나씩 확인하는 단계)를 왼쪽에서 오른쪽으로 지난다. 열 머리에는 layer마다 쓰는 프로그램과 기본 규칙이 있다. toy contig 7개로 결과를 보인다. box 안의 값은 그 layer를 통과해 category를 정한 hit(reference에서 찾은 맞는 자리)이다. box 없는 값은 규칙에 못 미친 hit이다. 빈 칸은 앞 layer가 이미 그 contig를 가져가서 검사하지 않았다는 뜻이다.

#### [contig가 얼마나 덮였는지, 그리고 contig에서 read를 어떻게 세는지](Algorithms-2-Classification-and-assembly.md#contig가-얼마나-덮였는지-그리고-contig에서-read를-어떻게-세는지)

[![contig가 얼마나 덮였는지, 그리고 contig에서 read를 어떻게 세는지](../figures/alg06_readback_paf_cover/alg06_readback_paf_cover.png)](Algorithms-2-Classification-and-assembly.md#contig가-얼마나-덮였는지-그리고-contig에서-read를-어떻게-세는지)

Stage 3(`run`)의 작은 계산 두 가지이다. (a) Host layer: minimap2는 contig의 alignment(서열을 reference에 맞춘 자리) 하나에 PAF 한 줄을 쓴다. 표와 interval(구간) 그림은 2,400 bp contig 하나의 toy 줄 4개를 보인다. 겹치는 interval을 합치고(파란색), 합친 길이를 contig 길이로 나눈 것이 cover(contig에서 덮인 비율)이다. match가 가장 많은 줄이 best hit(가장 좋은 맞는 자리)과 identity(서열 일치율)를 준다. (b) Read-back(read를 contig에 다시 맞추는 단계): Bowtie 2가 sample마다 read를 contig에 align한다. 표는 toy read pair 5개의 SAM record와, pair마다 어느 contig로 세는지를 보인다. 막대는 그 결과인 category별 fragment(read pair 하나 또는 single read 하나) 수이다.

### Stage 4: panel, equivalence class, EM과 불확실성

assembly로 얻은 contig가 셀 수 있는 feature가 되는 과정과, 여러 feature에 맞는 read를 배정하는 방법.

#### [panel-build: contig는 feature가 되고, 나머지는 모두 decoy가 된다](Algorithms-3-Panel-and-EM.md#panel-build-contig는-feature가-되고-나머지는-모두-decoy가-된다)

[![panel-build: contig는 feature가 되고, 나머지는 모두 decoy가 된다](../figures/alg07_panel_build/alg07_panel_build.png)](Algorithms-3-Panel-and-EM.md#panel-build-contig는-feature가-되고-나머지는-모두-decoy가-된다)

`panel-build`가 끝난 `run`의 contig로 정량용 panel을 만드는 과정이다. **a**, 예시 contig 일곱 개와 각 contig의 category, 분류한 method, 가장 가까운 reference, 그 hit의 identity, 합친 read-back fragment 수. **b**, feature(panel에서 한 생물로 세는 단위): 가장 가까운 reference가 같은 contig가 bin(같은 생물에서 온 것으로 묶은 contig 집합) 하나를 이룬다. fragment로 가중한 nucleotide identity가 class `same`과 `like`를 가른다. protein에만 hit가 있으면 `protein_like`가 된다. hit가 없는 contig는 cluster(서열이 비슷한 contig 묶음)로 묶는다. `like` bin의 reference genome은 따로 feature 하나가 된다. **c**, `panel.fa`의 모든 서열과, `seq2feature.tsv`가 그 서열에 대해 기록하는 feature 또는 decoy(대상이 아닌 read를 받아 내는 서열) class.

#### [panel-quant: fragment마다 후보 집합 하나, 그다음 equivalence class](Algorithms-3-Panel-and-EM.md#panel-quant-fragment마다-후보-집합-하나-그다음-equivalence-class)

[![panel-quant: fragment마다 후보 집합 하나, 그다음 equivalence class](../figures/alg08_equivalence_classes/alg08_equivalence_classes.png)](Algorithms-3-Panel-and-EM.md#panel-quant-fragment마다-후보-집합-하나-그다음-equivalence-class)

`panel-quant`가 target과 decoy로 이루어진 panel에 대해 read를 세는 방법이다. **a**, 예시 fragment 열 개와 Bowtie 2가 보고한 alignment(read를 서열에 맞춘 자리), 그 점수. 가장 높은 점수의 alignment만 fragment의 후보 집합을 정한다. **b**, 후보 집합이 같은 fragment를 equivalence class(같은 후보 집합을 가진 read 묶음)로 모은다. ledger(feature에 세지 않은 fragment를 결과별로 적는 장부) 정책에서는 class마다 outcome이 하나다. **c**, sample의 count. `--ambiguous ledger`(기본값)에서는 후보가 여럿인 class를 어느 feature에도 세지 않고, `--ambiguous em`에서는 그 fragment를 후보들에게 나눈다. 막대 그림은 세 feature를 비교한다.

#### [EM 배정: 여러 target에 맞는 read는 추정 풍부도에 따라 나눈다](Algorithms-3-Panel-and-EM.md#em-배정-여러-target에-맞는-read는-추정-풍부도에-따라-나눈다)

[![EM 배정: 여러 target에 맞는 read는 추정 풍부도에 따라 나눈다](../figures/alg09_em_assignment/alg09_em_assignment.png)](Algorithms-3-Panel-and-EM.md#em-배정-여러-target에-맞는-read는-추정-풍부도에-따라-나눈다)

`--ambiguous em`과 `--assign em` 뒤에서 도는 EM(여러 후보에 맞는 read를 추정 비율로 나누는 반복 계산)이다(`em.expected_counts`). **a**, 한 sample의 예시 equivalence class 여섯 개, target 비율의 log-likelihood(로그 가능도), 그리고 반복을 시작하기 전에 정해지는 것: 서로 독립인 group, 최적 share가 정확히 0인 target, laminar(class끼리 포함되거나 겹치지 않는) group의 closed form(반복 없이 바로 구하는 해). **b**, E-step과 M-step. 첫 몇 EM step의 기대 read 수, log-likelihood, certified bound(최댓값까지 남은 거리의 보증된 상한), 손으로 계산한 step 하나, 그리고 기록되는 count. **c**, plain EM과 SQUAREM(EM step 두 번으로 다음 위치를 외삽하는 가속법)의 EM step별 certified bound와 정지 수준, 가속 규칙.

#### [배정을 얼마나 믿을 수 있나: realization, read bootstrap, confidence class](Algorithms-3-Panel-and-EM.md#배정을-얼마나-믿을-수-있나-realization-read-bootstrap-confidence-class)

[![배정을 얼마나 믿을 수 있나: realization, read bootstrap, confidence class](../figures/alg10_imputation_bootstrap/alg10_imputation_bootstrap.png)](Algorithms-3-Panel-and-EM.md#배정을-얼마나-믿을-수-있나-realization-read-bootstrap-confidence-class)

EM count 뒤에 있는 불확실성을 세 가지로 본다. 예시는 target이 세 개인 sample 하나다. **a**, posterior realization(애매한 read를 모두 한 후보에 넣어 뽑은 정수 결과 하나): 공유 class의 후보별 share를 Dirichlet 분포에서 뽑고, 공유 read를 쪼개지 않은 read 단위로 뽑는다. realization 스무 개 중 네 개와 그 평균, SD. **b**, read bootstrap(read를 복원 추출해 다시 계산하는 일): 모든 input fragment를 class에 대한 multinomial 한 번으로 복원 추출하고(unmapped read 포함) EM을 다시 fit한다. replicate(다시 뽑은 한 벌) 네 개와 백 개의 요약. **c**, EM count에 대한 bootstrap count의 비, 그리고 feature별 confidence class와 그것을 정하는 규칙.

### Stage 4: taxa table, joint EM, effective abundance, panel taxonomy

classifier 쪽 read와 panel 쪽 read가 rank별 table 하나로 모이는 과정.

#### [read별 classifier 줄과 panel feature로 만드는 count table 하나](Algorithms-4-Taxa-tables.md#read별-classifier-줄과-panel-feature로-만드는-count-table-하나)

[![read별 classifier 줄과 panel feature로 만드는 count table 하나](../figures/alg11_taxa_table_merge/alg11_taxa_table_merge.png)](Algorithms-4-Taxa-tables.md#read별-classifier-줄과-panel-feature로-만드는-count-table-하나)

(a) index(classifier가 쓰는 reference 색인)의 taxonomy(분류 체계; 과 F, 속 G, 종 A와 B, 균주 A1)와 한 sample의 read 아홉 개다. read마다 받아들인 taxa와 `--assign lca`, `--assign em`에서의 결과를 함께 적었다. (b) rank(종, 속 같은 분류 단계) S의 count table과 ledger(table의 행에 세지 않은 read를 결과별로 적는 장부)를 두 규칙으로 나란히 보인다. LCA(가장 낮은 공통 조상)는 A와 B에 모두 맞는 read 두 개를 rank보다 위인 속으로 보내고, EM은 0.75 : 0.25로 나눈다. (c) `--merge-panel`과 `--panel-taxonomy`: classifier가 남긴 read 세 개를 panel에서 셌다. feature P1(taxID(NCBI 분류군 번호) A1)은 A 행에 더해지고, P2는 제 행을 지키며, 맞는 자리가 없는 read는 `panel_rest`가 된다. reconciliation(양쪽 read 수를 맞춰 보는 확인)의 합은 read 아홉 개다.

#### [Joint EM: 한 taxon의 classifier read와 panel read를 한 번에 맞추기](Algorithms-4-Taxa-tables.md#joint-em-한-taxon의-classifier-read와-panel-read를-한-번에-맞추기)

[![Joint EM: 한 taxon의 classifier read와 panel read를 한 번에 맞추기](../figures/alg12_joint_em/alg12_joint_em.png)](Algorithms-4-Taxa-tables.md#joint-em-한-taxon의-classifier-read와-panel-read를-한-번에-맞추기)

(a) 봉인된 두 class table에서 온 한 sample의 read class다. classifier 쪽(`taxa-table --per-read --assign em`)과 panel 쪽 (`panel-quant --ambiguous em`)이 있고, 각 class가 joint fit(양쪽 class를 합쳐 한 번에 하는 EM 계산)에서 어떤 class가 되는지 적었다. `--panel-taxonomy`가 P1과 P2를 taxa A와 B에 놓았다. P3은 taxID가 없다. decoy는 후보로 남는다. (b) taxon A를 세는 두 방법이다. `posthoc`은 양쪽을 따로 맞춘 뒤 행을 더하고(16 + 4 = 20), `joint-em`은 후보가 같은 class를 합쳐 한 번 맞춘다 (9 + 22 x 0.643 = 23.14). (c) 두 mode의 merge된 count와 그 막대 그림(P3은 두 mode에서 같다), 그리고 `collapsed.tsv`에 적히는 feature별 panel read 수다.

#### [Effective abundance: read count를 read가 나올 수 있는 길이로 나누기](Algorithms-4-Taxa-tables.md#effective-abundance-read-count를-read가-나올-수-있는-길이로-나누기)

[![Effective abundance: read count를 read가 나올 수 있는 길이로 나누기](../figures/alg13_effective_abundance/alg13_effective_abundance.png)](Algorithms-4-Taxa-tables.md#effective-abundance-read-count를-read가-나올-수-있는-길이로-나누기)

(a) 예제에서 각 행의 길이 L이 어디서 오는지 보인다. taxon 행 세 개는 `--size-table`과 `--seqid2taxid`에서 온다(서열은 assembly(한 genome을 이루는 서열 묶음)별로 더하고, 한 taxID의 assembly는 평균한다). panel feature 하나는 panel의 `features.tsv`에서 온다. 그 밖의 출처는 주석에 적었다. (b) 식 세 개와 계산 예 table이다. 한 sample의 네 행에 대해 effective length(read가 시작될 수 있는 길이), 1,000 bp당 read 수(RPK), genome copy의 비율을 보인다. (c) 각 행의 read 비율과 copy 비율의 막대 그림, 그리고 command가 쓰는 파일 세 개다. count table 자체는 읽기만 한다.

#### [한 생물, 한 feature: panel feature마다 taxID 하나](Algorithms-4-Taxa-tables.md#한-생물-한-feature-panel-feature마다-taxid-하나)

[![한 생물, 한 feature: panel feature마다 taxID 하나](../figures/alg14_panel_taxonomy/alg14_panel_taxonomy.png)](Algorithms-4-Taxa-tables.md#한-생물-한-feature-panel-feature마다-taxid-하나)

(a) command 세 개(또는 `--centrifuger-db`로 하나), index의 taxonomy(분류 체계), 그리고 panel feature 네 개의 target 서열 여덟 개다. 서열마다 받아들인 taxID, hit length, 그 결과인 taxon을 적었다. (b) feature마다 서열 길이로 적용하는 규칙 세 개, feature P2에서 각 taxon의 support(그 taxon이 차지하는 분류된 길이의 비율), 그 결과인 `panel_taxonomy.tsv` 행이다. `--min-cover 0.25`가 무엇을 바꾸는지는 주석에 보였다. (c) rank S에서 merge가 각 feature를 어떻게 다루는지 (`collapsed.tsv` 상태), 그리고 link가 없을 때와 있을 때 한 sample의 read 수다. P1은 A 행에 합쳐지고 (40 + 12 = 52) 나머지 feature는 제 행을 지킨다.

### Stage 5: bleed floor, detection, differential abundance, robustness

count table에서 group 사이의 검정된 차이까지.

#### [다른 library에서 넘어온 read: bleed floor](Algorithms-5-Statistics.md#다른-library에서-넘어온-read-bleed-floor)

[![다른 library에서 넘어온 read: bleed floor](../figures/alg15_bleed_floor/alg15_bleed_floor.png)](Algorithms-5-Statistics.md#다른-library에서-넘어온-read-bleed-floor)

library(sequencing 한 번에 올린 sample 하나) 네 개(H1, H2 healthy; D1, D2 diseased)와 taxon 세 개로 된 예제 lane(같이 sequencing된 library 묶음)에 `bleed-floor`를 적용한다. (a) count table과 칸마다의 `pooled_other`: 같은 lane의 다른 library에 있는 그 taxon의 read 수다. (b) 노출된 marker(누출률을 재는 데 쓰는 read가 많은 taxon)마다의 implied rate, library별 누출률(그 값들의 0.10 quantile(분위수)), 기대 누출 lambda = rate x pooled_other, 그리고 floor max(k x lambda, lambda의 Poisson 0.999 quantile)를 보인다. 이 floor가 bleed floor(다른 library에서 넘어온 read로 설명되는 상한)다. (c) 칸마다의 flag(판정 표시), floor에 견준 관측 count, read가 모두 floor 아래인 group(`bleed_only_zero`)을 보인다. count는 하나도 바뀌지 않는다. ANCOM-BC2의 structural zero(한 group의 모든 sample에서 0인 경우) 규칙은 그 group에서 여전히 존재한다고 본다.

#### [EM count에서의 0: 존재와 structural zero를 뒷받침하는 근거](Algorithms-5-Statistics.md#em-count에서의-0-존재와-structural-zero를-뒷받침하는-근거)

[![EM count에서의 0: 존재와 structural zero를 뒷받침하는 근거](../figures/alg16_detection_structural_zero/alg16_detection_structural_zero.png)](Algorithms-5-Statistics.md#em-count에서의-0-존재와-structural-zero를-뒷받침하는-근거)

healthy sample 셋과 diseased sample 셋에 있는 예제 taxon 하나에 `detection`을 적용한다. (a) sample별 근거: LCA read, unique read(후보가 이 taxon 하나뿐인 read), EM 기대 count, imputation(애매한 read를 한 후보에 넣어 만든 정수 table 하나) 네 개에 걸친 평균과 0이 아닌 비율, 그리고 bleed floor와 그 flag다. plot은 세 가지 count 출처를 sample별로 보인다. healthy sample에는 unique read가 없지만 EM은 그 가운데 둘에 공유 read의 일부를 준다. (b) group별 요약: 출처마다 count != 0인 sample, read 수, 그리고 그 group의 모든 sample이 0인지를 보인다. (c) 뒤따르는 검정이 하는 일: structural zero(한 group의 모든 sample에서 0인 경우)는 ANCOM-BC2가 받은 table에 자기 규칙을 적용한 것이며, EM 값은 쓰인 그대로 남는다.

#### [imputation table에 걸친 differential abundance: ANCOM-BC2와 Rubin 규칙](Algorithms-5-Statistics.md#imputation-table에-걸친-differential-abundance-ancom-bc2와-rubin-규칙)

[![imputation table에 걸친 differential abundance: ANCOM-BC2와 Rubin 규칙](../figures/alg17_da_ancombc2_mi/alg17_da_ancombc2_mi.png)](Algorithms-5-Statistics.md#imputation-table에-걸친-differential-abundance-ancom-bc2와-rubin-규칙)

예제 fit(table 하나에 model을 맞춘 결과)에 `da --imputations`를 적용한다. `da`는 differential abundance(group 사이의 풍부도 차이 검정)를 하는 command다. (a) ANCOM-BC2를 EM 기대 table과 M개의 imputation table 각각에 돌린다. pooling(여러 fit의 결과를 하나로 합치는 일)에는 imputation fit M개만 들어간다. (b) taxon 하나를 M = 3개 fit에 걸쳐 합친다: 평균 추정값, within 분산과 between 분산, 전체 분산, lambda(`fmi`), Barnard-Rubin 자유도, 양측 p. plot은 각 fit과 합친 추정값을 표준오차와 함께 보인다. (c) taxon 다섯 개의 `mi_results.tsv`와 BH로 보정한 q, 그리고 `mi_structural_zeros.tsv`: structural zero(한 group의 모든 sample에서 0인 경우)는 taxon마다 fit에 걸쳐 세기만 하고 결코 합치지 않는다.

#### [differential abundance 판정은 다른 방법과 다른 sample에서도 유지되는가?](Algorithms-5-Statistics.md#differential-abundance-판정은-다른-방법과-다른-sample에서도-유지되는가)

[![differential abundance 판정은 다른 방법과 다른 sample에서도 유지되는가?](../figures/alg18_robustness/alg18_robustness.png)](Algorithms-5-Statistics.md#differential-abundance-판정은-다른-방법과-다른-sample에서도-유지되는가)

예제 결과에 `da-robustness`를 적용한다. differential abundance 판정이 얼마나 견고한지 보는 command다. (a) prevalence filter(일정 비율 이상의 sample에 있는 taxon만 남기는 일)를 한 번 건 뒤, 같은 sample, formula, 기준 level로 ANCOM-BC2, ALDEx2, LinDA(선택으로 MaAsLin 3)를 돌린다. (b) taxon 다섯 개의 primary fit을 dot matrix로 그린다. 효과의 부호는 위 또는 아래 방향 삼각형으로, q < 0.05이면 속을 채운다. 옆에는 유의한 방법의 수와 concordance(방법들 사이의 일치) class를 적는다. 세 방법이 모두 동의하는 판정은 "Robust across three complementary differential abundance frameworks"로 보고한다. (c) 따로 열로 보고하는 반복 점검: unit(같은 개체에서 나온 sample 묶음) 하나 빼기, unit에 걸친 exact sign-flip 검정, share(table 합계에서 차지하는 비율) 점검, 그리고 `conclusion` 뒤의 규칙이다.

### 학습 모델: 증거 층과 benchmark

학습 모델은 모두 덧붙이는 층이고, held-out 자료에서 기존 규칙과 비교한다.

#### [database hit이 없는 contig를 위한 학습 기반 evidence layer](Algorithms-6-Learned-models.md#database-hit이-없는-contig를-위한-학습-기반-evidence-layer)

[![database hit이 없는 contig를 위한 학습 기반 evidence layer](../figures/alg19_learned_unhit_classification/alg19_learned_unhit_classification.png)](Algorithms-6-Learned-models.md#database-hit이-없는-contig를-위한-학습-기반-evidence-layer)

제안 단계의 설계이며, 지금 실행되는 것은 panel a뿐이다. (a) 구현된 census(hit 없는 contig를 세는 집계): contig의 category가 `unclassified`이고 best hit이 비어 있으면 "no hit"으로 센다. toy run에서는 contig 8개 중 3개가 no hit이고, 사용된 unclassified read(classifier가 배정하지 못한 read) 4,000개 중 180개(4.5%)를 가져가 gate(다음 단계로 갈지 정하는 조건)를 통과한다. (b) 제안된 layer: 서열로 학습한 공개 model이 no-hit contig와 open reading frame(stop codon 사이의 읽기 틀)에 label을 붙이고, 그 결과를 `hit_evidence.tsv`의 별도 열에 쓴다. (c) 제안이 고정하는 제약, 그리고 reference에서 빼 둔 held-out(학습에 쓰지 않고 남겨 둔) taxa에서 alignment만 쓴 경우와 alignment에 학습 layer를 더한 경우를 비교하려는 계획.

#### [알 수 없는 한 생물의 contig를 하나의 bin으로 묶기](Algorithms-6-Learned-models.md#알-수-없는-한-생물의-contig를-하나의-bin으로-묶기)

[![알 수 없는 한 생물의 contig를 하나의 bin으로 묶기](../figures/alg20_contig_bin/alg20_contig_bin.png)](Algorithms-6-Learned-models.md#알-수-없는-한-생물의-contig를-하나의-bin으로-묶기)

toy contig 6개에 대한 `contig-bin`. (a) 입력: 길이, GC, reference hit, sample 6개의 read 수. plot은 coverage(contig를 덮은 read의 양)를 log(1 + reads per kb)로 보여 준다. (b) contig 쌍의 증거: GC 차이, tetranucleotide(TNF, 4-mer 빈도) cosine similarity, coverage의 Pearson 상관과 cosine similarity, paired-end mate bridge(두 contig의 끝을 잇는 read pair). 연결 규칙과 complete-linkage(두 묶음의 모든 쌍이 조건을 만족해야 합치는 방식) 병합 단계도 함께 보여 준다. (c) 결과: c1, c2, c3이 `bin_0001`이 된다. c4와 c5는 서로 맞지만 c5에 reference hit이 있어, 이 쌍은 `split_diagnosis.tsv`에만 적힌다. c6은 sample에 걸쳐 c1과 같이 움직이지만 GC가 달라 혼자 남는다. 학습되는 model은 없다. 모든 threshold는 고정된 옵션이다.

#### [새로 찾은 taxa에 대한 calibration된 confidence score](Algorithms-6-Learned-models.md#새로-찾은-taxa에-대한-calibration된-confidence-score)

[![새로 찾은 taxa에 대한 calibration된 confidence score](../figures/alg21_recovery_confidence/alg21_recovery_confidence.png)](Algorithms-6-Learned-models.md#새로-찾은-taxa에-대한-calibration된-confidence-score)

지어낸 자료로 본 recovery-confidence benchmark(정답을 아는 자료로 하는 성능 시험). (a) model에 들어가는 증거 열, 절대 들어가지 않는 열, 그리고 네 개의 data split(자료를 나눈 몫): train은 ridge(계수를 0 쪽으로 줄이는 penalty) logistic regression을 맞추고, dev는 이를 다시 calibration(확률이 실제 비율과 맞도록 조정하는 일)하고 threshold를 고정하며, test와 external은 점수만 매긴다. (b) test 후보 7개의 증거, 기존 규칙의 call, 확률, 정답. 그 아래는 고정된 threshold에서, 그리고 규칙의 false call 수에 맞춘 지점에서 규칙, unique-read 순위, model이 낸 맞는 call과 틀린 call이다. (c) test 확률을 10분의 1 구간으로 나눈 reliability curve, 그리고 점수를 평가하는 규칙.

#### [CPU 예산 안에서 더 깊이 분석할 sample 고르기](Algorithms-6-Learned-models.md#cpu-예산-안에서-더-깊이-분석할-sample-고르기)

[![CPU 예산 안에서 더 깊이 분석할 sample 고르기](../figures/alg22_sample_selection/alg22_sample_selection.png)](Algorithms-6-Learned-models.md#cpu-예산-안에서-더-깊이-분석할-sample-고르기)

지어낸 자료로 본 sample-selection benchmark. (a) shallow pass(얕게 돌린 첫 분석)에서 얻는 model 입력, deep pass(깊게 돌린 분석)에서 얻는 target log(1 + new taxa / CPU hours), 그리고 split: train은 ridge(계수를 0 쪽으로 줄이는 penalty) regression을 맞추고, dev는 penalty를 고르며, test는 한 번만 순위를 매긴다. (b) held-out sample 8개의 shallow feature(model 입력 변수), 예측 rate, 두 가지 순서, deep-pass 비용과 수확. 그 아래는 CPU hours의 40%로 각 순서가 실행하는 sample이다. (c) CPU-hour 예산에 따라 찾은 새 taxa: predicted-rate 순서, unclassified-read 순서, random 순서 100개의 평균, 사후에 본 최선의 부분집합, 그리고 채택 규칙.

#### [multivariate anomaly score로 QC 검토할 sample 순위 매기기](Algorithms-6-Learned-models.md#multivariate-anomaly-score로-qc-검토할-sample-순위-매기기)

[![multivariate anomaly score로 QC 검토할 sample 순위 매기기](../figures/alg23_qc_anomaly/alg23_qc_anomaly.png)](Algorithms-6-Learned-models.md#multivariate-anomaly-score로-qc-검토할-sample-순위-매기기)

지어낸 자료로 본 QC-anomaly benchmark. (a) model에 들어가는 QC metric과, 한 domain과 assay의 reference(정상 sample의 기준 분포)를 두 batch(같이 처리된 sample 묶음)의 깨끗한 training sample에서 추정하는 방법. (b) 새 batch의 held-out sample 8개를 anomaly score(reference에서 떨어진 거리)가 높은 순으로 놓고, 기존 규칙의 alert, 가장 큰 metric 편차, 실험실의 QC 기록을 함께 보여 준다. 그 아래는 규칙과 score 상위 2개가 각각 찾은 anomaly, false alarm, 놓친 것이다. (c) host fraction 대 unique support fraction: S4는 각 단일 기준은 통과하지만 reference의 경향에서 벗어나 있다. recommendation은 자동 제외를 절대 허용하지 않는다.

### Rust helper와 benchmark

선택 사항인 Rust helper, Python 코드와의 비교, 그리고 benchmark 두 가지.

#### [선택 사항인 Rust helper와 Python이 이를 부르는 방법](Algorithms-7-Native-helpers-and-benchmarks.md#선택-사항인-rust-helper와-python이-이를-부르는-방법)

[![선택 사항인 Rust helper와 Python이 이를 부르는 방법](../figures/alg24_native_helpers/alg24_native_helpers.png)](Algorithms-7-Native-helpers-and-benchmarks.md#선택-사항인-rust-helper와-python이-이를-부르는-방법)

(a) `native.find(tool)`: 먼저 스위치 `UNCLASSIFIED_META_NATIVE`를 보고, 이어서 세 곳을 정해진 순서로 찾는다. 경로가 나오면 helper(Python이 불러 쓰는 별도 실행 파일)가 돌고, `None`이면 Python 코드가 돈다. 그 아래 표는 가상의 컴퓨터 한 대에 있는 tool 세 개에 이 규칙을 적용한 것이다. (b) `native/`에 있는 crate(Rust 패키지 단위) 세 개의 helper 호출 아홉 가지(dark red), 각 호출이 대신하는 Python 함수(navy), pipe로 오가는 내용. (c) helper가 돌려줄 수 있는 모든 신호와 Python 쪽 호출자가 그때 하는 일. `um-paf`의 "defer" 응답도 포함한다. (d) `um-em`은 저절로 쓰이지 않는다. `--engine native`로 고르는 EM engine(EM을 계산하는 구현(Python 또는 Rust))이며, manifest(파일별 sha256을 적은 봉인 기록)에 기록된다.

#### [Python engine과 Rust helper: 일치와 속도](Algorithms-7-Native-helpers-and-benchmarks.md#python-engine과-rust-helper-일치와-속도)

[![Python engine과 Rust helper: 일치와 속도](../figures/alg25_engine_agreement_speed/alg25_engine_agreement_speed.png)](Algorithms-7-Native-helpers-and-benchmarks.md#python-engine과-rust-helper-일치와-속도)

(a) 호출 아홉 가지를 Python 코드(navy)와 Rust helper로 실행한 실제 경과 시간(초). Rust helper는 dark red이다. log 축이고 helper별로 묶었다. 숫자를 붙인 두 비율은 가장 큰 것(큰 sample 하나의 `em.expected_counts`, 17×)과 가장 작은 것(`strains.read_paf`, 1.1×)이다. (b) `um-em`에서 "agree within the convergence tolerance"가 뜻하는 것: equivalence class 여섯 개짜리 작은 예에서, log-likelihood와 그 최댓값 사이의 인증된 gap이 EM 반복마다 줄어든다. 두 engine(EM을 계산하는 구현(Python 또는 Rust))은 min(`gap_tol`, `dual_tol`) = 1e-4 nats 아래에서만 멈출 수 있다. 표는 두 engine 사이에서 측정한 가장 큰 count 차이를 보여 주고, 글은 무작위 추출이 왜 다른지 설명한다.

#### [종이 변했는가, 종이 가진 유전자가 변했는가?](Algorithms-7-Native-helpers-and-benchmarks.md#종이-변했는가-종이-가진-유전자가-변했는가)

[![종이 변했는가, 종이 가진 유전자가 변했는가?](../figures/alg26_metapangenome/alg26_metapangenome.png)](Algorithms-7-Native-helpers-and-benchmarks.md#종이-변했는가-종이-가진-유전자가-변했는가)

benchmark 코드(`benchmarks/metapangenome`)이며, pipeline command가 아니다. (a) benchmark가 서로 교차시키는 catalog(유전자 cluster 목록) 세 가지와 read 배정 방법 세 가지, 그리고 모의실험 regime(모의실험 조건) 세 가지. (b) regime 1의 계산 예: 종 하나, core gene(그 종의 모든 균주가 가진 유전자) 세 개와 accessory gene(일부 균주만 가진 유전자) 세 개, control sample 하나와 treated sample 하나. gene depth를 그 종 core gene의 depth로 나누면 세포당 copy 수가 된다. 아래쪽 표는 종이 변하지 않았는데도 모든 reference gene으로 낸 종 추정값이 떨어지고, core만 쓴 추정값은 그대로임을 보여 준다. (c) 두 sample에서 유전자 여섯 개의 세포당 copy 수. 점선은 세포당 copy 하나이다.

#### [Zymo mock community: 어느 단계가 각 kit species를 되찾는가](Algorithms-7-Native-helpers-and-benchmarks.md#zymo-mock-community-어느-단계가-각-kit-species를-되찾는가)

[![Zymo mock community: 어느 단계가 각 kit species를 되찾는가](../figures/alg27_zymo_benchmark/alg27_zymo_benchmark.png)](Algorithms-7-Native-helpers-and-benchmarks.md#zymo-mock-community-어느-단계가-각-kit-species를-되찾는가)

benchmark script `benchmarks/metagenomics_eval/zymo_decomposition.py`이며, 숫자는 지어낸 예이다. Zymo mock community(조성을 아는 균주를 섞어 만든 표준 시료)를 쓴다. (a) reference 제목이나 taxID가 kit species(Zymo 제품에 들어 있는 종)인지 정하는 규칙의 순서를 제목 여덟 개에 적용했다. 마지막 열은 판정한 규칙의 번호이다. (b) 입력 fragment 1,000개인 sample 하나: baseline classifier, 더 큰 database, assembly와 panel을 거친 뒤의 kit species별 count, 각 종의 recovery stage, rank에서 배정되지 않은 나머지, expected share에 대한 L1 오차. (c) expected share와, baseline 및 assembly 뒤에 찾은 share. (d) expected share는 sample 또는 mixture label(even, log)로 찾는다.

## 그림을 만드는 방법

그림마다 [`figures/`](../figures) 아래에 자기 폴더가 있고, 그 안에 입력 data, script, 출력이 있다. script는 `input/`만 읽고, 실행하면 PNG, PDF, SVG를 다시 쓴다. 그리는 규칙은 [`figures/slide_style.py`](../figures/slide_style.py)에 있고, [`figures/build_pages.py`](../figures/build_pages.py)가 각 그림의 `README.md`와 `README.ko.md`에서 이 페이지들을 만든다.

```console
python wiki/figures/alg09_em_assignment/alg09_em_assignment.py
python wiki/figures/build_pages.py
```
