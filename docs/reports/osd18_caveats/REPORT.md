# OSD18 분석에 적용한 Eli의 caveats

2026-11-30 · DNA와 RNA 각각 식물 3개체(P257, P262, P353) × 조직 상태 2개(healthy, macho) × 반복 3개. Eli가 기록한 제약을 Pronghorn의 OSD18 실행 결과와 대조했다. [Eli의 caveats](https://github.com/holschbachPGL/OSD_microbiome/blob/dcda84711d7dbff79810bbcbed3d0e8144bc5ef6/OSD_microbiome.md#L116-L125)

RNA 요약 스크립트 수정, 동일 필터 DNA 재집계, 18개 host 재정렬과 통계 재적합, 두 후보의 서열 검증 및 합성 대조 결과는 [후속 실행 보고서](followup_20261130/REPORT.md)에 있다.

## DNA에서 S23를 포함했을 때와 제외했을 때

`3_DNA_P257_H_rep3_S23`은 P257의 세 번째 healthy DNA 샘플이다. Eli는 식물 host를 제거한 뒤 약 50%가 사람에서 유래했고 trimming(품질 정리) 전부터 read 수가 적었다고 기록했다. OSD18에 사용한 `core_nt` 분류 결과에서 식물 host 제거 후 입력은 932,937 fragment(여기서는 read pair)였다. 그중 *Homo sapiens*로 배정된 것은 162,868개(17.46%), 사람을 포함한 Metazoa 전체는 460,927개(49.41%)였다. 두 수치는 분류 범위가 겹친다. 후속 분석에서 S23를 같은 인간·식물 참조 및 미생물 비교 패널에 다시 정렬하니 엄격한 사람 단독 지지 비율은 19.05%였다. Eli의 read-flow 표에서 S23의 trimming 전 깊이는 47,658,905쌍으로, DNA 18개를 작은 순으로 정렬하면 열 번째였다.

세균 genus(속) 단위에서 `Candidatus_Phytoplasma`의 macho 효과 추정치는 아래 세 분석 모두 음수였다. LCA(공통 조상에 read를 배정)에서 ANCOM-BC2 효과 추정치는 S23 포함 −0.785, 제외 −0.752로 비슷했지만 BH 보정 q는 0.0396에서 0.0832로 바뀌었다. 전체 18개를 EM(공유 read를 추정 비율로 배분)으로 분석하면 ANCOM-BC2 q는 0.196이었다. ALDEx2와 LinDA에서도 세 비교 모두 q > 0.05였다. 따라서 이 데이터에서 감소 방향은 관찰되지만, 유의성은 분석 선택에 민감하다. 이 비교만으로 감염 여부나 OSD 원인을 판정할 수 없다. [세 방법의 효과 추정치와 q값](dna_phytoplasma_sensitivity.tsv)

세 분석의 표본 수는 각각 18, 17, 18이다. 세 방법에 동일한 `condition + plant` 설계를 사용했고 healthy를 기준으로 삼았다. S23 제외 결과는 LCA에서 확인했다. 이 표는 기존 세균 genus 분석과 입력 checksum(파일 내용 확인값)을 검증한 결과다. 후속 실행에서는 18개 DNA에 같은 host 제외 기준을 적용하고 전체 및 S23 제외 모델을 다시 적합했다.

## 우점 바이러스가 RNA library의 read 비율에 미치는 영향

RNA 18개 중 14개의 원래 `kreport`에는 root와 unclassified 두 행만 있었다. 해당 파일의 분류군 행 누락을 0으로 채우면 healthy 샘플의 바이러스 비중이 과소평가된다. 예를 들어 P257 healthy 두 번째 반복은 이런 요약 파일을 갖지만, 동일 샘플의 read별 분류에서 *Potexvirus*에 배정된 fragment는 15,140,122개다. Pronghorn의 `phyto_bact/s09_summary.py`와 `09_final/read_composition_kreport.tsv`를 수정해 이 14개 샘플에서 보고되지 않은 clade count를 `NA`로 기록했다.

RNA 18개 모두에 동일하게 genus 수준 LCA를 적용한 count table(샘플별 배정 수 표)을 사용했다. 전체 입력 fragment 중 viral genus에 배정된 비율의 샘플 중앙값은 healthy **80.67%**, macho **21.17%**였다(각 9개). Healthy P257에서는 *Potexvirus*, P262와 P353에서는 *Tobamovirus*가 세 반복 각각에서 가장 많았다. 이 값은 Centrifuger의 read별 분류를 `taxa-table --per-read`로 집계한 RNA library 내 fragment 비율이다. Centrifuger maintainer에 따르면 `nr` protein index(단백질 참조 색인)에는 metagenomic abundance(군집 내 생물의 상대량) 추정에 필요한 genome length(유전체 길이) 정보가 없다. 이 계산에는 `centrifuger-quant`의 abundance 열을 사용하지 않았다. RNA 발현량도 fragment 수에 영향을 주므로 healthy 80.67%를 조직 내 바이러스 개체 비율로 해석할 수 없다. [Centrifuger maintainer의 PR 답변](https://github.com/mourisl/centrifuger/pull/114#issuecomment-7119923491)

같은 bacterial genus fragment 수를 전체 입력으로 나누면 중앙값은 healthy **0.56%**, macho **3.93%**였다. 분모에서 viral genus로 배정된 fragment만 빼면 각각 **3.17%**, **4.85%**였다. 식물별로는 분모를 바꾼 뒤 P257에서 macho가 여전히 높았고(healthy 0.26%, macho 10.39%), P262와 P353에서는 두 조건이 비슷했다(각각 3.17%와 3.04%, 4.50%와 4.18%). 이는 분모에 대한 기술적 비교이며, 세균량이나 dysbiosis(군집 불균형)의 검정값은 제공하지 않는다. [18개 샘플의 fragment 수와 두 분모](rna_genus_composition.tsv)

샘플별 계산에서 입력 수 `N`은 `RNA/taxa_G_lca_ptx/ledger.tsv`의 `input_fragments`다. `V`와 `B`는 같은 폴더의 `counts.tsv`에서 각각 lineage(분류 계통)에 `Viruses`, `Bacteria`가 있는 genus 행의 합이다. 보고한 비율은 `100 × V/N`, `100 × B/N`, `100 × B/(N−V)`다. 마지막 분모에도 genus까지 배정되지 않은 fragment가 포함된다. 세 비율은 샘플마다 먼저 계산한 뒤 조건별 중앙값을 냈다.

## Index와 assembly의 검출 범위

- Eli의 **계획된 custom Centrifuger index**에는 fungi(진균), protists(원생생물), host capture(숙주 서열을 분류할 참조)가 빠져 있다. OSD18 v2가 실제 사용한 index는 DNA `cfr_core_nt_20251008`, RNA `cfr_nr_20260908`이다. 이 실행은 분류 후 Metazoa와 Viridiplantae를 count table에서 제외했다. 분류군 행을 제외해도 처음부터 분류되지 않거나 다른 곳에 배정된 숙주 read는 남을 수 있다. 계획된 index의 미검출로 해당 생물의 부재를 판단하거나, 그 한계를 다른 index의 결과에 그대로 적용할 수 없다.
- Eli가 설명한 SPAdes의 300 bp 절단 기준은 그보다 짧은 contig를 제외하지만, 기준 이상으로 조립된 viroid(바이로이드) 서열은 통과한다(RNA의 392 nt *Opuntia viroid 2* 원형 contig가 기준을 통과했으며, 단백질 기반 주석과 참조 누락 때문에 기존 요약에서 빠지거나 오명명됐다; [후속 보고서](followup_20261130/REPORT.md#L43-L46)). Eli가 보고한 contig(조립된 연속 서열) 길이는 중앙값 약 400 bp, 제3사분위수 약 550 bp, 최댓값 DNA 약 93 kb·RNA 약 16.6 kb다. 별도 OSD18 `run`의 보존 contig도 짧았다. DNA의 최솟값·중앙값·제3사분위수·최댓값은 300·447·629·23,192 bp, RNA는 300·395·541·12,958 bp였다. 짧은 contig의 근연종 일치만으로 종이나 완전한 genome을 확정하기 어렵다.
- 관심 대상인 Opuntia umbra-like virus는 식물별로 확인해야 한다. 기존 종 수준 분석에서는 관련 바이러스 사이에 read가 공유됐고 P257 healthy에서도 이 무리의 read가 나왔다. 여기서 확인한 우점 바이러스의 상대 비율이나 한 종의 순위만으로 OSD와의 연관성을 판단하기 어렵다. [OSD18 종 수준 결과](../osd18_structural_zero/REPORT.md)

## Eli 결과표와 OSD18 결과표의 직접 비교

DNA와 RNA 각각에서 sample ID 18개와 genus taxID를 맞췄다. Eli 쪽은 ANCOM-BC2에 입력한 genus count table(`DNA_k5h18ms49_G_tse.rds`, `RNA_hl9ms36_G38_tse.rds`), OSD18 쪽은 read별 LCA 배정 결과(`taxa_G_lca_ptx/counts.tsv`, 패널 병합 전)다. 두 실행에서 적용한 필터와 read 배정 규칙을 그대로 두었다. Eli의 `read_flow_summary.tsv`에서 식물 host 제거 후 남은 pair 수와 OSD18 ledger의 입력 fragment 수가 36개 library 각각에서 일치했다. 아래 비율은 각 샘플에서 해당 genus의 count를 이 공통 분모로 나눠 계산했다. [샘플별 count와 분모](eli_osd18_genus_comparison.tsv)

- DNA에서 진균 *Aureobasidium*과 원생생물 *Paramecium* 모두 양쪽에서 18개 샘플 전체에 배정됐다. *Aureobasidium* 합계는 Eli 49,793개, OSD18 46,249개였다. *Paramecium*은 Eli 3,601개, OSD18 297개로 12.1배 차이가 났다. 두 결과는 같은 시료와 관련된 분류 참조를 사용했다. 후속 실행에서는 필터 한 가지씩 바꿔 read를 다시 세고 두 속의 서열 근거를 따로 점검했다.
- RNA에서 healthy 조직의 우점 바이러스 신호는 양쪽에 나타났다. P257 healthy의 *Potexvirus* 비율은 세 반복의 중앙값이 Eli 84.93%, OSD18 80.51%였고, P257 macho는 양쪽 모두 0.13%였다. P262 healthy의 *Tobamovirus*는 82.82%와 81.94%, P262 macho는 양쪽 모두 0.38%였다. 이는 RNA library에서 각 genus에 배정된 fragment 비율이다.

Eli의 같은 DNA 분류 결과에서 score 기준만 바꿔 만든 저장 표도 비교했다. 18개 샘플 합계로 *Paramecium*은 최소 score 49·81·100에서 각각 3,601·443·171개, *Aureobasidium*은 49,793·47,451·46,622개였다. 우리 표에서는 score 0, 최소 hit length 25 bp를 고정하고 LCA에서 EM으로 바꿨을 때 *Paramecium*이 297개에서 기대값 302.6개로 바뀌었다. Eli의 score와 우리 hit length는 다른 기준이므로 이 비교에서 어느 값이 실제 존재량에 더 가까운지는 판단할 수 없다. [DNA 18개 샘플의 score별 배정과 LCA·EM 결과](dna_genus_score_sensitivity.tsv)

Pronghorn 기준 폴더는 `/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18`이다. DNA 결과는 `phyto_bact/06_da/{DNA_lca_all,DNA_lca_no_S23,DNA_em_all}`, contig 길이는 각 assay의 `run/tables/contig_category.tsv`에서 확인했다. S23의 분류 수는 해당 원본 `.kreport`, trimming 전 깊이는 Eli의 `OSD/results/tables/read_flow_summary.tsv`를 사용했다. [입력과 결과 파일의 SHA-256](MANIFEST.json)
