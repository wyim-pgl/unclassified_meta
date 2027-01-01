# 배정을 얼마나 믿을 수 있나: realization, read bootstrap, confidence class

**그림 설명.** EM(여러 후보에 맞는 read를 추정 비율로 나누는 반복 계산) count 뒤에 있는 불확실성을 세 가지로
본다. 예시는 target이 세 개인 sample 하나다. **a**, posterior realization(애매한 read를 모두 한 후보에 넣어 뽑은
정수 결과 하나): 공유 class의 후보별 share를 Dirichlet 분포에서 뽑고, 공유 read를 쪼개지 않은 read 단위로 뽑는다.
realization 스무 개 중 네 개와 그 평균, SD. **b**, read bootstrap(read를 복원 추출해 다시 계산하는 일): 모든 input
fragment(read pair 하나 또는 single read 하나)를 class에 대한 multinomial 한 번으로 복원 추출하고(unmapped read
포함) EM을 다시 fit한다. replicate(다시 뽑은 한 벌) 네 개와 백 개의 요약. **c**, EM count에 대한 bootstrap
count의 비, 그리고 feature(panel에서 한 생물로 세는 단위)별 confidence class와 그것을 정하는 규칙.

## 단계

1. **class (a).** input fragment 700개: A만 300, B만 8, A와 B 공유 100, C만 150, unmapped 142. EM count는
   A 397.40, B 10.60, C 150이다.
2. **realization (a).** laminar(class끼리 포함되거나 겹치지 않는) group에서는 정확하게 뽑는다: share를
   Dirichlet(자기 read 수 + prior 0.5)에서 뽑고, 공유 read를 read 단위의 multinomial 한 번으로 뽑는다. 교차하는
   class가 있는 group은 같은 두 추출을 되풀이하는 Gibbs chain을 쓴다(500 sweep, 후보 256개에서 importance
   resampling으로 시작). `em-uncertainty --realizations`(기본값 20)가 이것을 쓴다. `panel-quant --imputations M`은
   `da --imputations`용으로 같은 종류의 table을 쓰고, `da --imputations`는 fit들을 Rubin's rules로 합친다.
3. **read bootstrap (b).** `--bootstraps`(기본값 100). replicate 하나는 후보 tuple 순으로 정렬한 class에 대한
   multinomial(input fragments, class fragments / input fragments) 한 번이며 unmapped class도 포함한다. 그래서
   replicate의 fragment 합계는 그대로다. replicate의 mapped class에 EM을 다시 fit한다.
4. **요약 (b).** `em_bootstrap_abundance.tsv`: `em`, `boot_mean`, `boot_sd`, `boot_p2_5`, `boot_p97_5`,
   `boot_cv`(`boot_mean`이 `--min-mean-for-cv`, 기본값 1 이상일 때 준다).
5. **taxa-uncertainty (b).** classifier(read를 분류군에 배정하는 프로그램)의 class와 그 밖의 read에 대해 같은
   방식으로 뽑는다. panel(정량 대상 서열과 decoy를 모은 reference)이 unclassified read(classifier가 배정하지 못한
   read)를 센 merged table에서는 multinomial 한 번이 양쪽을 모두 덮는다.
6. **confidence class (c).** `unique_fraction` = unique fragment 수 / EM fragment 수이며 sample 전체의 합으로
   계산한다. `low`: fraction이 `--unique-fraction-cut`(기본값 0.5, `em_driven`)보다 작거나, unique fragment가
   10개보다 적거나, bootstrap CV(SD를 평균으로 나눈 값)의 median이 0.5보다 크거나, EM이 unique의 2배보다 크다.
   `high`: low가 아니고, fraction이 0.8 이상, CV가 0.2 이하, identity class가 `same` 또는 `reference`,
   `mixed_identity`가 아니다. `moderate`: 그 밖의 경우. 여기서 A는 moderate(0.755), B는 low(unique fragment 8개),
   C는 high다.

## 코드 위치

- `src/unclassified_meta/em.py`: `imputations`, `_Tree.flow`, `_chains`, `_sir_starts`, `PRIOR`, `SWEEPS`
- `src/unclassified_meta/uncertainty.py`: `resample_classes`, `_sample_task`, `run`, `classify`,
  `confidence_rule`, `add_arguments`
- `src/unclassified_meta/taxa_uncertainty.py`: `_sample_task` (세 가지 bootstrap 배치), `_taxa_criteria`
- `src/unclassified_meta/panel.py`: `quantify` (`--imputations`), `src/unclassified_meta/em.py`: `rubin`

## 한계

- 예시 group은 laminar다. 그래서 script는 fit에 closed form(반복 없이 바로 구하는 해)을, 추출에 정확한
  Dirichlet-tree draw를 쓴다. 교차하는 class용 Gibbs chain은 한 줄로 설명만 하고 돌리지 않는다.
- script는 package와 같은 seed 방식(bootstrap은 `default_rng([seed, 3, sample_index])`, realization은 stream 4)과
  같은 추출 순서를 쓴다. script의 EM count, 처음 몇 realization과 replicate, bootstrap 평균과 SD를
  `uncertainty._sample_task`와 한 번 비교했고 일치한다. 이것은 `--engine python`에서 성립한다. native
  engine(EM을 계산하는 구현(Python 또는 Rust))은 자기 random stream을 쓴다.
- sample이 하나뿐이다: `boot_cv_median`은 sample에 대한 median이고 합계는 sample에 대한 합이다.
- 그리지 않은 것: 다른 기준(`even_split`, `any_candidate`), aggregation, 출력 그림 두 개, `taxa-uncertainty`의
  joint-EM 배치, Rubin's rules 자체.
- bootstrap과 realization은 library(sequencing 한 번에 올린 sample 하나) 하나 안의 read sampling과 배정을
  나타낸다. biological replicate가 아니다.

실행: `~/miniconda3/bin/python alg10_imputation_bootstrap.py`
