# OSD18 RNA 요약 수정과 DNA 재분석

2026-11-30 · 식물 P257·P262·P353의 healthy와 macho 조직, 식물·조건별 3개 반복. DNA 18개와 RNA 18개를 사용했다. 비교 단위는 fragment(서로 짝이 맞는 read 한 쌍)다.

같은 DNA 필터에서 *Paramecium* 배정은 Eli 251쌍, OSD18 LCA 249쌍이었다. 원래 OSD18 기준의 297쌍은 추가 서열 검증에서 genus를 확정할 근거가 부족했다. 인간 참조에 강하게 정렬된 쌍을 제외해도 세균 분석에서 유의한 genus 목록은 바뀌지 않았다.

## 1. RNA 요약을 고친 결과

Pronghorn에서 쓰는 `phyto_bact/s09_summary.py`가 새 `s09_composition.py`를 호출하게 수정했다. 원래 `kreport`가 하위 분류군을 보고하지 않은 경우는 `NA`, 명시적으로 기록한 0은 0으로 보존한다. 전체 36개 library 중 14개 RNA 파일에서 7개 clade(하위 분류군을 포함한 계통)의 count 98칸, 해당 백분율 98칸, 세균을 분모로 한 비율 14칸이 결측으로 바로잡혔다. 모든 library에서 root와 unclassified의 합은 원래 입력 수와 일치했다. 수정 전후에 영향받지 않은 기존 필드의 값도 대조했다. [수정된 kreport 표](tables/read_composition_kreport.tsv) · [회귀 검증 기록](provenance/rna_repair_verification.json)

18개 RNA의 조성은 별도 표에서 같은 기준으로 계산한다. 입력 fragment 중 viral genus에 배정된 비율의 중앙값은 healthy 80.67%, macho 21.17%였다. 새 요약 코드로 재생성한 18개 행은 기존에 검증한 표와 SHA-256까지 같았다. 보존된 `s09_summary.py`와 `s09_composition.py`는 함께 설치해야 한다. 원본 백업 위치는 회귀 검증 기록에 있다. [RNA 조성표](../rna_genus_composition.tsv) · [재생성 코드](scripts/rna_summary/s09_composition.py)

## 2. DNA에서 같은 fragment와 필터로 집계

Eli가 같은 `core_nt`에서 분류한 원래 DNA fragment 18,250,584쌍을 사용했다. 18개 샘플의 score 49 보고서를 재생성해 원래 파일과 byte 단위로 비교했다. 저장된 ANCOM-BC2 입력표의 6,439개 속 × 18개 샘플, 총 115,902개 count가 일치했다. 압축된 전체 genus 비교표는 희소 형식으로 저장했으며, 이 대조에서 Eli의 원래 행·열 순서와 0인 칸까지 복원해 확인했다. 같은 index에서 추출한 taxonomy도 OSD18에 쓰인 것과 일치했다. 아래 hit length는 요약 단계에서 추가로 적용한 최소 일치 길이이며, 추가 값 0에서도 원래 분류기의 18 bp 조건은 적용된다. Eli 값은 수용한 hit 사이에 균등 배분한 후 샘플·분류군별로 반올림된 clade count, OSD18 LCA는 공통 조상에 배정한 정수 count, EM은 공유 fragment 배정의 기대값이다. [모든 genus의 샘플별 결과](tables/dna_all_genus_matched_counts.tsv.gz) · [두 후보의 조건별 합계](tables/dna_matched_filter_totals.tsv)

*Paramecium*에서 score를 49로 고정한 채 최소 hit length를 0에서 25 bp로 높이면 Eli count가 3,601에서 251로 93.0% 감소했다. 이 49/25 조건에서 OSD18 LCA는 249, EM은 250.2였다. 같은 조건에서 *Aureobasidium*은 Eli 46,946, LCA 46,203, EM 47,577.7이었다. 서로 다른 조건을 썼을 때의 수치 차이에는 짧은 hit를 포함한 영향이 컸다. 어느 속의 동정이 맞는지는 별도의 서열 근거로 판단해야 한다. [각 fragment의 필터 통과 상태 변화](tables/dna_matched_filter_transitions.tsv)

## 3. 같은 참조로 18개 DNA의 잔여 host 신호 평가

원래 Centrifuger에 넣었던 식물 host 제거 후의 FASTQ와 분류 파일을 전체 read ID로 대조했다. 18개에 동일하게 사람 hg38의 표준 염색체 1–22·X·Y·M, 원래 사용한 식물 참조 `Ococh_noHighGC`, Eli의 미생물 참조 13개(세균 12개, 원생생물 1개)를 사용했다. 각 참조에 별도로 정렬했다. 한 host에서 두 mate가 정상 쌍으로 정렬되고 각각 MAPQ ≥20, query 정렬 길이 ≥90%, identity ≥95%이며, 다른 host 또는 미생물 참조에 어느 mate도 query 길이 ≥80%·identity ≥90%로 일치하지 않을 때만 제외했다. 약하거나 서로 구별하기 어려운 쌍은 유지했다. 아래 사람·식물 분율은 이 참조와 기준에 따른 추정이다. 참조에 없는 미생물도 있으므로 실제 오염의 절대 비율로 해석할 수 없다. [참조 목록과 checksum](tables/dna_host_qc_references.tsv)

S23에서는 932,937쌍 중 177,692쌍(19.05%)이 엄격한 사람 단독 지지를, 1쌍이 식물 단독 지지를 보였다. 나머지 17개를 합치면 사람 단독 지지는 14,627/17,317,647(0.0845%)였고 개별 샘플 중 최댓값은 0.2884%였다. 전체 18개에서 사람 192,319쌍과 식물 5쌍을 제외하고 18,058,260쌍을 유지했다. 두 host 간 또는 host와 미생물 간에 공유된 쌍 5개, host 근거가 모호한 쌍 44,951개도 유지한 수치다. [샘플별 결과](tables/dna_host_qc_by_sample.tsv) · [S23와 나머지 17개의 합계](tables/dna_host_qc_pooled.tsv)

## 4. 오염 제외 전후의 세균 분석

원래 필터(score ≥0, hit length ≥25 bp)로 18개 샘플 전체의 fragment ID와 LCA genus를 재구성했다. 샘플·분류군별 count를 기존 표와 전부 대조한 후 같은 ID로 사람·식물 제외 판정을 적용했다. 제외 전후 세균 genus에 배정된 fragment는 전체에서 1,258,299 → 1,258,296이었다. 차이가 난 3쌍은 모두 S23에 있었다(11,884 → 11,881). *Candidatus Phytoplasma* 배정 30쌍, *Aureobasidium* 46,249쌍, *Paramecium* 297쌍은 이 기준에서 모두 유지됐다. S23를 빼는 분석은 샘플 전체의 영향을, host 쌍만 제거하는 분석은 그 샘플의 강한 host 정렬 영향을 각각 측정한다. [샘플별 세균 read 수](tables/qc_bacterial_depths.tsv) · [세 후보의 전후 비교](tables/qc_focus_by_sample.tsv)

각각 `condition + plant`와 healthy 기준, 동일한 prevalence 필터·BH 보정·seed로 ANCOM-BC2, ALDEx2, LinDA를 재실행했다. *Candidatus Phytoplasma*의 ANCOM-BC2 보정 q값(제거 전 → 후)은 18개 전체에서 0.03957 → 0.03958, S23 제외 17개에서 0.08320 → 0.08320이었다. ANCOM-BC2 효과 추정치는 각각 -0.78479 → -0.78473, -0.75242 → -0.75242였다. 전체 18개에서 ALDEx2 q는 0.75357 → 0.75358, LinDA q는 0.30474 → 0.30475였다. 각 방법·표본 집합에서 q < 0.05인 세균 genus 목록과 효과 방향도 host 제거 전후에 같았다. 동일한 17개 표본에서 세균 입력 수는 제거 전후 모든 칸이 같았다. 3개 식물에서의 조건 차이, S23라는 시료 전체의 영향, host로 매핑되는 개별 쌍의 영향을 구분해야 한다. [세 방법의 보정값과 효과](tables/host_filter_phytoplasma.tsv) · [전체 세균 결과](tables/host_filter_da_all_genera.tsv) · [유의한 genus 수 비교](tables/host_filter_da_counts_summary.tsv) · [배정이 바뀐 세균](tables/host_changed_bacterial_counts.tsv)

## 5. 배정된 DNA가 실제로 해당 속을 구별하는지 점검

**진균 *Aureobasidium*.** 18개 샘플의 원래 LCA 46,249쌍을 모두 회수했다. 두 표적 진균 genome과 두 비교 진균 genome을 대조했을 때 32,631쌍(70.6%)에서 적어도 한 mate가 *Aureobasidium*만 지지했다. 이 중 28,708쌍은 양쪽 mate가 지지했고, 28,630쌍은 기준 *A. pullulans* genome의 같은 scaffold(조립 서열)에서 서로 마주 보는 방향으로 1 kb 이내에 정렬됐다. 정렬 위치를 합치면 서로 겹치지 않는 4,784,711 bp로, 29,621,078 bp 참조의 16.15%와 63개 scaffold에 걸쳤다. 하나의 짧은 반복 구간에만 몰린 신호로 설명하기 어렵다. NCBI RefSeq fungal ITS의 20,388개 참조에서 이 속만 지지한 4쌍은 모두 주석이 있는 ITS2 구간에 걸쳤다. 제한된 참조 집합 안에서의 genus 근거이며, 정확한 종 또는 모든 가능한 근연속에 대한 구별을 보장하지 않는다. [샘플별 genome·ITS 결과](tables/aureobasidium_sample_support.tsv) · [mate의 방향과 거리](tables/aureobasidium_mate_geometry.tsv) · [참조 전반에 걸친 지지](tables/aureobasidium_anchor_breadth.tsv)

**원생생물 *Paramecium*.** 원래 LCA 297쌍(594개 mate)을 전부 회수했다. 각 쌍에서 원 분류기가 수용한 가장 긴 hit는 중앙값 27 bp, 범위 25–58 bp였다. 4개 표적 종의 6개 assembly, 다른 섬모충, SILVA 18S 참조, 미생물 및 숙주 정렬을 대조했다. 한 mate에서 정렬 길이 ≥60 bp, identity ≥95%, query coverage ≥90%를 만족하는 표적 일치는 low-complexity masking(저복잡도 구간 가림) 적용·해제 모두 0/594였다. 기준을 identity ≥90%, query coverage ≥80%로 완화하면 2쌍에서만 표적 일치가 나왔다. 한 쌍은 양쪽 mate가 같은 88 bp를 덮었고 다른 쌍은 한 mate만 지지했다. SILVA 18S로 속을 뒷받침하는 적격 mate도 없었다. 출처를 아는 대조 서열은 masking 해제 시 20/20 mate에서 정확히 일치했고 8/10쌍에서 독립적인 양쪽 끝의 배치도 재현됐다. 이 참조와 샘플에서 해당 297쌍의 *Paramecium* 동정은 보류한다. 참조 밖 근연생물이나 낮은 검출 감도는 남아 있다. [18개 샘플의 두 masking 조건](tables/paramecium_specificity.tsv) · [대조 서열의 판정](tables/paramecium_unmasked_controls.tsv)

## 6. 출처를 아는 합성 DNA 대조

섬모충 2종·효모 2종·선인장 숙주에서 고정 seed로 각 2,000쌍, 총 10,000쌍을 생성해 원래 DNA classifier·index와 OSD18 LCA 필터에 넣었다. 151 bp는 원래 18개 library에서 각각 처음 2,000쌍을 조사한 mate 길이의 최빈값이다. 평균 fragment 길이 350 bp(표준편차 35 bp)와 염기 오류율 0.5%는 모의실험 조건이다. 출처별 2,000쌍을 분모로 한 정확한 genus 배정률은 *P. tetraurelia* 82.10%, *T. thermophila* 66.65%, *S. pombe* 96.55%, *S. cerevisiae* 62.60%였다. 종 수준에서는 각각 81.95%, 66.65%, 96.10%, 60.20%였다. 오배정, 상위 계급 배정, 필터 탈락, 미분류를 별도로 집계했다. [출처·분류 단계별 결과](tables/known_truth_by_source.tsv)

각 표적 이외의 출처 8,000쌍 중 해당 genus로 잘못 간 것은 *Saccharomyces* 1쌍, 다른 세 속은 0쌍이었다. 선인장 2,000쌍 중 분석을 통과한 임의 genus 배정은 11쌍이었다. 이 대조는 제한된 참조·오류 모델에서 classifier의 read 단위 판정을 시험한다. 세 assembly의 공개 시점이 index보다 늦어도 이전 참조와 서열을 공유할 수 있고 *Tetrahymena*는 원래 index에 포함됐을 수도 있다. 추출·실험 오염을 재현한 물리적 mock community나 OSD18 양성 판정의 전체 정확도로 해석할 수 없다. [다른 출처에서의 오배정](tables/known_truth_specificity.tsv) · [참조 및 공개일](tables/known_truth_control_references.tsv)

## 7. Assembly와 조직당 정량의 범위

300 bp 절단 기준은 그보다 짧게 조립된 contig를 제외한다. 기준 이상인 contig에는 viroid(바이로이드) 서열도 포함될 수 있다. 기존 Pronghorn `caveat_check`의 완료 로그와 기존 참조 정렬표를 36개 sample ID에 대조했다. 알려진 *Opuntia viroid 2* 참조에 정렬된 쌍이 보고된 샘플은 RNA 10/18, DNA 0/18이었다. RNA 한 샘플은 단 한 쌍이었고 9개 샘플에서는 보고된 reference breadth(한 번 이상 덮인 참조 길이의 비율)가 100%였다. 이는 기존 참조에 대한 관찰이며 짧은 신규 viroid의 부재나 양성 샘플 수를 확정하는 진단 결과로 사용할 수 없다. [기존 점검의 집계](tables/previous_viroid_screen.tsv)

Healthy 조직의 우점 바이러스가 다른 분류군의 상대 비율을 낮추는 효과는 이미 두 분모와 식물별 결과로 확인했다. 본 후속 분석도 조직량당 바이러스 RNA 양을 직접 측정하지 않는다. *Opuntia umbra-like virus*와 증상의 관계는 P257과 P262·P353 사이의 방향 차이를 유지해 해석한다. 같은 시료의 실험 결과와 연결하려면 plant·조직·반복에 맞춘 PCR 결과표가 필요하다. [이전 식물별 분석](../../osd18_structural_zero/REPORT.md)

## 재현 기록

Pronghorn 실행 루트는 `/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18`이다. RNA 수정은 `phyto_bact/s09_summary.py`와 같은 폴더의 `s09_composition.py`에 적용했다. 나머지 결과는 원래 분석과 분리한 `caveat_followup_*` 폴더에 보존했다. 로컬에는 샘플별 집계와 코드, 입력·출력의 checksum을 보존했다. 원래 FASTQ와 host 제외 대상 read ID는 Pronghorn에 있다.

- `caveat_followup_dna`에는 원래 DNA 분류기의 genus 표, 필터별 LCA·EM 결과, 두 조건 사이에서 배정이 달라진 fragment 수가 있다. 원래 OSD18 생성 버전인 `ace3467`을 사용했다. [실행 순서](scripts/dna_match/REPRODUCE.txt) · [입력 checksum](provenance/dna_input_sha256.tsv)
- `caveat_followup_qc`에서 참조 색인(6334248), 샘플별 정렬·판정(6334278), 합계 검증(6334284)을 실행했다. 모든 read ID가 원래 분류 입력과 1대1로 맞는지 검사했다. [판정 코드](scripts/host_qc/merge.py) · [원본 결과의 MANIFEST](provenance/host_qc_run.json)
- `caveat_followup_da`에서 genus 배정 복원(6334255), host 판정 결합(6334280), 전체 18개와 S23 제외 17개 모델(6334281, 6334282), 전후 결과 대조(6334325)를 실행했다. `em_code_v3` 배포본 `734c77e`와 원래 분석의 R 환경을 사용했다. [입력 표 생성 코드](scripts/host_da/post_qc_tables.py) · [모델 실행 명령](scripts/host_da/da.sbatch)
- 후보 genus의 서열 근거, 합성 대조, 기존 viroid 표 재점검은 각각의 참조 기록과 원본 결과 checksum을 남겼다. [전체 산출물 MANIFEST](MANIFEST.json)

배포 코드 스냅샷 `734c77e`의 전체 테스트와 RNA 수정 회귀 테스트 4개를 함께 실행해 379개가 통과했다. [테스트 결과](provenance/deployed_code_and_rna_tests.log) · [Slurm 완료 기록](provenance/slurm_jobs.tsv)
