# Effective abundance: read count를 read가 나올 수 있는 길이로 나누기

**그림 설명.** (a) 예제에서 각 행의 길이 L이 어디서 오는지 보인다. taxon(분류군) 행 세 개는 `--size-table`과
`--seqid2taxid`에서 온다(서열은 assembly(한 genome을 이루는 서열 묶음)별로 더하고, 한 taxID(NCBI 분류군 번호)의
assembly는 평균한다). panel(정량 대상 서열과 decoy를 모은 reference) feature(panel에서 한 생물로 세는 단위) 하나는
panel의 `features.tsv`에서 온다. 그 밖의 출처는 주석에 적었다. (b) 식 세 개와 계산 예 table이다. 한 sample의 네 행에
대해 effective length(read가 시작될 수 있는 길이), 1,000 bp당 read 수(RPK), genome copy의 비율을 보인다.
(c) 각 행의 read 비율과 copy 비율의 막대 그림, 그리고 command가 쓰는 파일 세 개다. count table 자체는 읽기만 한다.

## 단계

1. `effective-abundance --table DIR`은 `taxa-table`, `taxa-table/merged` 또는 `panel-quant` 폴더의 seal(출력 폴더를
   manifest로 봉인하는 일)을 확인하고, 거기서 `counts.tsv`, `features.tsv`, `collapsed.tsv`, `imputations/`를 읽는다.
2. taxon 행의 길이: `--size-table`(두 열: key, bp 단위 길이)에서 그 taxID의 항목이다. key가 같은 항목이 여럿이면
   `--taxid-agg`(`mean` 기본값, `median`, `max`, `sum`)로 합친다.
   `--seqid2taxid`가 있으면 key는 서열 ID다. 한 assembly의 서열을 더하고(세균: chromosome + plasmid), 그다음 한
   taxID의 assembly들을 `--taxid-agg`로 합친다(곰팡이: 두 genome의 평균). assembly는 파일의 셋째 열이고, 셋째 열이
   없으면 서열 ID 안의 `GCF_`/`GCA_` accession이다. 둘 다 없는 서열은 그 자체로 genome 하나로 센다(virus).
   `--nodes`가 있으면 항목이 없는 taxon은 그 아래 항목들의 `--taxid-agg`를 받는다.
3. panel feature의 길이: `total_length`(table의 `features.tsv` 또는 `--panel`의 것). 제 reference를 포함하는 class
   `same`의 feature는 reference 길이를 받는다.
4. collapse된 panel feature를 가진 taxon 행(`--panel`): reference 길이와 panel 길이 가운데 큰 쪽이다.
   `--panel`은 그 table을 만든 panel generation이어야 한다. 아니면 command가 멈춘다.
5. 주어진 파일로 정할 수 없는 길이(reference를 포함하지만 reference 길이가 없는 `same` feature; collapse된 feature가
   있는데 `--panel`이 없는 taxon 행)는 `length_source` `unassessed_undecomposable`과 함께 `NA`로 쓴다. 그 행의 RPK는
   `NA`이고, 그런 행에 read가 있는 sample은 abundance가 `NA`가 된다.
   길이가 전혀 없는 행이 있으면 command가 멈춘다. `--allow-fallback-median`이 있으면 그 행은 유한한 길이를 가진
   행들의 L 중앙값을 받는다(`length_source` = `fallback_median`).
6. `L_eff = max(L - l_frag + 1, 1)`, `--fragment-length`(기본값 250)를 쓴다. `--fragment-length 0`이면
   `max(L, 1)`이다.
7. `RPK = 1000 x c / L_eff`; relative abundance = `(c / L_eff) / sum over rows of (c / L_eff)`, sample별로 계산한다.
8. 출력, 마지막에 봉인한다: `effective_lengths.tsv`, `rpk_matrix.tsv`, `effective_abundance.tsv`. table에
   imputation(애매한 read를 한 후보에 넣어 만든 정수 table 하나)이 있으면 `effective_abundance_uncertainty.tsv`
   (imputation table 전체의 평균, SD, 2.5 %와 97.5 % 분위수)도 쓴다.

## 코드 위치

- `src/unclassified_meta/effective_abundance.py`: `run_effective_abundance`, `_load_reference_sizes`,
  `_parse_seqid2taxid`, `_aggregate_lengths`, `_load_panel_features`, `_verify_panel_matches_table`, `_compute_effective_lengths`,
  `_compute_rpk_and_abundance`, `_build_uncertainty_table`, `add_arguments`
- `src/unclassified_meta/manifest.py`: `sealed_bytes` (봉인된 입력을 모두 한 번 읽고, 기록된 sha256과 맞는지
  확인한다)
- README: "Read partition, Joint Equivalence-Class EM (`--merge-mode joint-em`), and abundance branches"

## 한계

- 예제의 길이는 L_eff가 딱 떨어지도록 249로 끝난다. 실제 genome이 아니다.
- fragment(read pair 하나 또는 single read 하나)보다 짧은 행은 L_eff = 1을 받으므로 RPK가 1000 x read 수가 된다.
  그런 행이 비율을 지배하기도 한다. slide는 규칙만 적고 그런 행을 보이지는 않는다.
- collapse된 panel feature를 가진 taxon 행의 규칙은 slide에서 줄여 적었다. 코드에서 panel 부분은, reference 길이를
  알 때는 collapse된 feature 가운데 class가 `same`이나 `reference`가 아닌 것들의 길이 합이다. 모를 때는 그 합,
  panel 안의 reference 서열, `same` feature(그 reference 길이를 `--taxid-agg`로 합친 값) 가운데 가장 큰 값이다.
- assembly 정보가 없으면 한 taxID의 서열 하나하나를 별개의 genome으로 다루고, 기본값 `mean`이 이들을 평균한다.
  chromosome과 그 plasmid는 같은 assembly에 있을 때만 더해진다.
- 그리지 않은 것: 길이가 `NA`인 행, uncertainty table, 기본값이 아닌 `--taxid-agg` 선택지, 숫자로 보인 `--nodes` roll-up.
- 예제의 길이(4,000,249 / 30,000,249 / 6,249)는 `input/`의 파일로 `_load_reference_sizes`와 맞춰 확인했다. 예제의
  값(L_eff, RPK 1.0 / 0.2 / 50 / 50, 비율 0.0099 / 0.0020 / 0.4941 / 0.4941)은 이 worktree의
  `_compute_effective_lengths`, `_compute_rpk_and_abundance`와 맞춰 확인했다.
