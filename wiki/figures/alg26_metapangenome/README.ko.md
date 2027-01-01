# 종이 변했는가, 종이 가진 유전자가 변했는가?

**그림 설명.** benchmark(정답을 아는 자료로 하는 성능 시험) 코드(`benchmarks/metapangenome`)이며, pipeline(여러 단계를
이은 처리 흐름) command가 아니다. (a) benchmark가 서로 교차시키는 catalog(유전자 cluster 목록) 세 가지와 read 배정 방법
세 가지, 그리고 모의실험 regime(모의실험 조건) 세 가지. (b) regime 1의 계산 예: 종 하나, core gene(그 종의 모든 균주가
가진 유전자) 세 개와 accessory gene(일부 균주만 가진 유전자) 세 개, control sample 하나와 treated sample 하나.
gene depth를 그 종 core gene의 depth로 나누면 세포당 copy 수가 된다. 아래쪽 표는 종이 변하지 않았는데도
모든 reference gene으로 낸 종 추정값이 떨어지고, core만 쓴 추정값은 그대로임을
보여 준다. (c) 두 sample에서 유전자 여섯 개의 세포당 copy 수. 점선은 세포당
copy 하나이다.

## 단계

1. Catalog (`evaluate.py`의 `CATALOG_MODES`): `reference_baseline`은 한 종의 모든 reference gene의 read를
   더한다. `reference_core_only`와 `augmented_pangenome`은 `reference_core` gene만 더한다.
   `augmented_pangenome`은 unclassified contig(classifier가 배정하지 못한 read를 이어 붙여 만든 서열)에서 되찾은 gene cluster도
   담는다(`unclassified_contig_augmented`). 여러 종이 공유하는 cluster는 어느 종에도 세지 않는다
   (`species_unresolved`). 방법 (`ASSIGNMENT_METHODS`): `lca`, `em_expected` (`em.expected_counts`),
   `em_mi` (`em.imputations`, `--imputations 16`, `em.rubin`으로 합침).
2. Regime (`simulate.py`): 1, 종의 양은 일정하고 새 accessory block의 carriage(세포당 보유 비율)가 0.10 -> 0.85로 변한다(reference accessory
   gene은 0.90 -> 0.15). 2, 균주 구성은 고정(0.50)이고 종의 양이 x 2.5가 된다.
   3, core gene이 97 % 같은 근연종이 없다.
3. 계산 예 (`input/genes.tsv`). Core depth = core read의 합 / core bp의 합 = 800 / 4,000 =
   0.200으로 두 sample에서 같다.
4. 유전자의 세포당 copy 수 = (reads / bp) / core depth이며, `evaluate_regimes`의 `accessory_carriage_rmse`
   block과 같다. 예: treated sample의 n1은 (170 / 1,000) / 0.200 = 0.85.
5. sample마다 검정하는 값은 `log2((reads + 0.5) / bp) - log2((core reads + 0.5) / core bp)`이다
   (`_gene_carriage_table_fit`). 마지막 열은 이 값의 treated - control이다.
6. Catalog별 종 depth: 모든 reference gene으로는 (800 + 270) / 5,500 = 0.195와 (800 + 45) / 5,500 =
   0.154이고 log2 변화는 -0.34이다. core gene만 쓰면 0.200과 0.200으로 변화가 없다. benchmark는 이어서
   각 종의 depth를 모든 종의 합으로 나눠 상대 풍부도를 구한다 (`_quantify_sample_classes`).
7. 검정: sample별 값에 대한 두 group fit(treated - control). 기본값은 `--samples-per-group 5`,
   `--p-adjust BH`이고 `--alpha 0.05`에서 판정한다. 유전자 또는 그 종의 core가 한 group의 모든 sample에서
   count == 0이면 structural zero(한 group의 모든 sample에서 0인 경우)이며, 추정값이 아니라 NaN을 받는다
   (`check_structural_zero_no_threshold`).

## 코드 위치

- `benchmarks/metapangenome/evaluate.py`: `_quantify_sample_classes`, `_species_table_da_fit`,
  `_gene_carriage_table_fit`, `_ols_two_group_fit`, `_pool_or_single_test`,
  `check_structural_zero_no_threshold`, `evaluate_regimes`
- `benchmarks/metapangenome/simulate.py`: `simulate_regimes` (`_regime_spec`)
- `benchmarks/metapangenome/pangenome.py`: `augment_pangenome`, `GeneCluster`
- `benchmarks/metapangenome/__init__.py`: `main` (옵션과 기본값)
- `benchmarks/metapangenome/README.md`

## 한계

- 작은 예는 group마다 sample이 하나뿐이어서 계산만 보여 준다. 검정에는 group마다 sample이 적어도 두 개
  필요하다. 작은 예의 숫자는 지어낸 것이고, carriage 값은 regime 1의 것이다.
- 종이 하나이면 상대 풍부도가 항상 1이므로, slide는 depth(bp당 read 수)를 보여 준다.
- 뺀 내용: median bias 보정을 하는 종 수준 검정(`_species_table_da_fit`), 짝지은
  RNA 층과 DNA copy 보정, FDR(거짓 발견 비율)과 검정력 표(경험적 FDR은 replicate별 false discovery
  proportion의 평균), `case_summary.tsv`, 외부 비교 도구(`--external-profiles`),
  train/evaluation 분리 검사, read를 cluster에 배정하는 방법(equivalence class(같은 후보 집합을 가진 read 묶음)).
- script는 benchmark를 import하지 않는다. 숫자를 benchmark 실행으로 확인하지 않았다.
