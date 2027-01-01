[알고리즘](Algorithms.md) / Rust helper와 benchmark

선택 사항인 Rust helper, Python 코드와의 비교, 그리고 benchmark 두 가지.

* [선택 사항인 Rust helper와 Python이 이를 부르는 방법](#선택-사항인-rust-helper와-python이-이를-부르는-방법)
* [Python engine과 Rust helper: 일치와 속도](#python-engine과-rust-helper-일치와-속도)
* [종이 변했는가, 종이 가진 유전자가 변했는가?](#종이-변했는가-종이-가진-유전자가-변했는가)
* [Zymo mock community: 어느 단계가 각 kit species를 되찾는가](#zymo-mock-community-어느-단계가-각-kit-species를-되찾는가)

## 선택 사항인 Rust helper와 Python이 이를 부르는 방법

![선택 사항인 Rust helper와 Python이 이를 부르는 방법](../figures/alg24_native_helpers/alg24_native_helpers.png)

(a) `native.find(tool)`: 먼저 스위치 `UNCLASSIFIED_META_NATIVE`를 보고, 이어서 세 곳을 정해진 순서로 찾는다. 경로가 나오면 helper(Python이 불러 쓰는 별도 실행 파일)가 돌고, `None`이면 Python 코드가 돈다. 그 아래 표는 가상의 컴퓨터 한 대에 있는 tool 세 개에 이 규칙을 적용한 것이다. (b) `native/`에 있는 crate(Rust 패키지 단위) 세 개의 helper 호출 아홉 가지(dark red), 각 호출이 대신하는 Python 함수(navy), pipe로 오가는 내용. (c) helper가 돌려줄 수 있는 모든 신호와 Python 쪽 호출자가 그때 하는 일. `um-paf`의 "defer" 응답도 포함한다. (d) `um-em`은 저절로 쓰이지 않는다. `--engine native`로 고르는 EM(여러 후보에 맞는 read를 추정 비율로 나누는 반복 계산) engine(EM을 계산하는 구현(Python 또는 Rust))이며, manifest(파일별 sha256을 적은 봉인 기록)에 기록된다.

#### 단계

1. `native.find(tool)`은 `UNCLASSIFIED_META_NATIVE`가 `0`, `false`, `no`, `off` 중 하나이면 `None`을 돌려준다
   (기본값 `1`). 그렇지 않으면 `$UNCLASSIFIED_META_NATIVE_DIR/<tool>`, checkout 옆의
   `native/target/release/<tool>`, `PATH`의 `<tool>` 가운데 처음 나오는 실행 파일을 돌려준다.
   알려진 tool: `um-em`, `um-fragments`, `um-paf` (`native.TOOLS`).
2. 계산 예 (`input/find_example.tsv`): `um-fragments`는 2번 자리에만 있으므로 `find`가 2번 자리를 돌려준다.
   `um-paf`는 세 곳 모두에 있으므로 1번 자리가 선택된다. `um-em`은 어디에도 없으므로 `find`가 `None`을 돌려준다.
   스위치가 `0`이면 셋 다 `None`이다. script가 이 탐색 순서를 표에 적용한다.
3. Panel b (`input/helpers.tsv`). `um-fragments sam-primary`와 `sam-classes --map FILE`은 Bowtie 2의 출력 pipe를
   표준 입력으로 읽고, count 행과 fragment(read pair 하나 또는 single read 하나) 수를 돌려준다. `sam-classes`는
   서열 -> feature(panel에서 한 생물로 세는 단위) 대응표를 임시 binary 파일로 받는다. `um-fragments kraken2 FILE`과
   `centrifuge [--min-score N] [--min-hitlen N] FILE`은 추출할 read의 ID, 구분 줄,
   `total, classified, low-score, sum h, sum h^2`를 차례로 흘려보낸다(마지막 둘은 모든 read ID의 `io_utils.IdChecksum`). `um-fragments centrifuge-audit [--min-score N] [--min-hitlen N]
   [--fallback-taxid ID]... FILE`은 `classify-audit` command를 위해 sample 하나의 read별 집계를 하고
   (`classify_audit._audit_one_sample`), count 11개를 한 줄로 출력한다: total, unfiltered_any, no_hit,
   classified, named_classified, fallback_only, below_threshold, hl_lt25, hl_25_29, hl_ge30, unclassified.
   `um-fragments control-grid --scores N,.. --hitlens N,.. [--prefix P] [--all-control] FILE`은
   `control-summary`를 위해 Centrifuge(r) 파일 하나의 threshold(기준값) grid를 만든다(`control._file_grids`). 형식 줄
   `um-fragments control-grid 1`에 이어, control read(서열을 뒤집어 만든 대조 read)와 real read 각각 한 줄씩 read 수와
   (hit-length cutoff x score bin) count를 출력한다. `control-summary --threads`는 worker마다 파일 하나를 돌린다.
   `um-paf cover FILE`과 `segments FILE`은 정수 표를 출력하며, 표는
   `#um-paf<TAB>ok<TAB><rows>`로 끝난다. `um-em fit | impute | resample`은 표준 입력으로 작업 text(`um-em 1`, `params`,
   `key`, `draws`, `block`..., `end`)를 읽고 `point` / `boot` / `real` 기록과 `end`를 출력한다.
4. `um-fragments`와 `um-paf`는 찾아지면 항상 쓰인다. 결과는 Python 결과와 같아야 한다
   (값, 순서, 오류 종류와 메시지). `um-fragments`는 아무도 읽지 않은 `run_bowtie2`의 Bowtie 2 stream일 때,
   text가 strict UTF-8로 해석될 때, 그리고 Centrifuge threshold가 평범한 64-bit 정수일 때만 쓰인다.
   `centrifuge-audit`는 같은 두 조건(strict UTF-8, 평범한 64-bit 정수 threshold)에서 쓰이며, Bloom filter(중복 후보를
   빠르게 걸러 내는 bit 배열) 크기가 기본값이고 fallback taxID(NCBI 분류군 번호)가 앞뒤 공백 없는 비어 있지 않은
   text일 때만 쓰인다. `control-grid`는 Centrifuge(r) 파일(Kraken2 제외)에, `--max-real-reads-per-file` 없이,
   strict UTF-8 text이고 grid 값이 64-bit일 때 쓰인다.
   `um-paf`는 정수만 돌려주고, Python이
   `round(100 * matches / block, 2)`와 `covered / qlen`을 계산한다.
5. Panel c (`input/outcomes.tsv`). `um-fragments`: exit 3이고 stderr 마지막 줄이
   `UMERR<TAB>kind<TAB>hex text`이면 Python parser 자신의 예외가 된다(`ValueError`, `KeyError`, 또는
   `int(text)`, `int(float(text))`, `normalise_read_id(text)`의 예외). 0이 아닌 그 밖의 exit는
   `StepError`이다 (`native.raise_helper_error`). `centrifuge-audit`에서는 kind `centrifuge-audit-columns`와
   `centrifuge-blocks`가 Python audit의 `ValueError`가 되고(열이 6개 미만인 경우, read 하나가 떨어진 block에
   나뉘어 나온 경우), field가 11개가 아닌 응답은 `StepError`이다. `control-grid`에서는 kind
   `control-columns`와 `centrifuge-blocks`가 Python 코드의 `ValueError`가 된다. exit 2(이 subcommand가 없는
   build)와 다른 형식 줄은 다시 build하라고 알리는 `StepError`이다. count가 맞지 않는
   `kraken2` / `centrifuge` 응답도 `StepError`이다. `um-paf`: `#um-paf<TAB>defer<TAB><reason>`은 파일을 되돌려 주는 신호이고,
   Python parser가 그 파일을 읽는다. exit 65는 helper의 메시지를 담은 `ValueError`이다. 다른 exit이거나
   닫는 줄이 없으면 `StepError`이다 (`classify.run_um_paf`). `um-em`: exit가 0이 아니거나 출력이 불완전하면
   `RuntimeError`이다 (`em.native_job`). 어떤 실패도 Python으로 되돌아가지 않는다.
6. Panel d. `--engine python`이 기본값이며 helper를 시작하지 않는다. `--engine native`는 `um-em`을 찾지 못하면
   어떤 작업도 하기 전에 실패한다. engine은 worker process를 위해 `UNCLASSIFIED_META_EM_ENGINE`에 보관된다.
   manifest에는 `"engine": "native"`와 `"engine_native": {helper, helper_sha256, generator, seed_derivation,
   sampling, tolerance}`가 기록된다 (`em.engine_record`). `em.require_engine_of`는 `taxa-uncertainty`와
   `taxa-table --merge-panel --merge-mode joint-em`에서 다른 engine이 만든 EM table을 거부한다.

#### 코드 위치

- `src/unclassified_meta/native.py`: `find`, `enabled`, `version`, `utf8_strict`, `raise_helper_error`
- `src/unclassified_meta/fragments.py`: `_helper_for`, `_helper_rows`, `native_count_primary`,
  `native_count_classes`, `count_primary`, `count_classes`, `count_features`, `run_bowtie2`
- `src/unclassified_meta/extract.py`: `_native_parse`, `_fits_helper`, `parse_kraken2`, `parse_centrifuge`
- `src/unclassified_meta/classify_audit.py`: `_native_audit`, `_audit_one_sample` (`extract._fits_helper`를 씀)
- `src/unclassified_meta/control.py`: `_native_grids`, `_file_grids`, `NATIVE_GRID_FORMAT`
- `src/unclassified_meta/classify.py`: `run_um_paf`, `parse_paf_cover`, `parse_paf_cover_python`
- `src/unclassified_meta/strains.py`: `read_paf`, `parse_paf`, `parse_cs`
- `src/unclassified_meta/em.py`: `engine`, `set_engine`, `native_binary`, `native_job`, `engine_record`,
  `require_engine_of`, `add_engine_argument`
- `native/um-fragments/README.md`, `native/um-paf/README.md`, `native/um-em/README.md`, `native/Cargo.toml`

#### 한계

- `native/`에는 crate가 세 개 있다(`um-em`, `um-fragments`, `um-paf`). Centrifuge audit와 control grid는 독립된 crate가 아니라
  `um-fragments`의 subcommand이다(`src/audit.rs`, `src/control.rs`). 떨어진 block에 나온 read를 찾는 2단계 Bloom filter 검사는
  그리지 않았다.
- panel a의 가상 컴퓨터는 지어낸 것이다. 이 slide를 위해 binary를 build하거나 실행하지 않았다.
- 뺀 내용: 작업과 출력의 정확한 형식, `um-fragments`의 exit code 1과 2(I/O 오류와 사용법 오류,
  둘 다 `StepError`), Python은 받아들이는 값을 helper가 거부하는 알려진 경우(`UNCLASSIFIED_META_NATIVE=0`으로
  다시 실행하라는 안내가 붙은 `StepError`), `UNCLASSIFIED_META_EM_THREADS`, 실행 시간
  (`alg25_engine_agreement_speed` 참고).

파일: [`figures/alg24_native_helpers/`](../figures/alg24_native_helpers) (입력 data, script, PNG, PDF, SVG).

## Python engine과 Rust helper: 일치와 속도

![Python engine과 Rust helper: 일치와 속도](../figures/alg25_engine_agreement_speed/alg25_engine_agreement_speed.png)

(a) 호출 아홉 가지를 Python 코드(navy)와 Rust helper로 실행한 실제 경과 시간(초). Rust helper는 dark red이다. log 축이고 helper별로 묶었다. 숫자를 붙인 두 비율은 가장 큰 것(큰 sample 하나의 `em.expected_counts`, 17×)과 가장 작은 것(`strains.read_paf`, 1.1×)이다. (b) `um-em`에서 "agree within the convergence tolerance"가 뜻하는 것: equivalence class(같은 후보 집합을 가진 read 묶음) 여섯 개짜리 작은 예에서, log-likelihood(로그 가능도)와 그 최댓값 사이의 인증된 gap이 EM 반복마다 줄어든다. 두 engine(EM을 계산하는 구현(Python 또는 Rust))은 min(`gap_tol`, `dual_tol`) = 1e-4 nats 아래에서만 멈출 수 있다. 표는 두 engine 사이에서 측정한 가장 큰 count 차이를 보여 주고, 글은 무작위 추출이 왜 다른지 설명한다.

#### 단계

1. Panel a는 `input/timings.tsv`를 읽는다. 각 행은 helper를 끄고 켠 상태로 시간을 잰 호출 하나이다. 모든 숫자는
   2026-12-08에 공용 workstation 한 대(Intel Xeon E5-1650 v4, logical core 12개, WSL2, 다른 작업이 도는 중)에서
   잰 개발 중 측정값이다. 입력은 합성 자료이고 한 번씩 실행했다(`um-paf` 두 행은 세 번 중 가장 빠른 값). 값은
   `native/um-em/README.md`, `native/um-fragments/README.md`, `native/um-paf/README.md`의 "Timing(s)" 절에서
   옮겼다(`source` 열에 파일 이름이 있다).
2. `um-fragments`와 `um-paf`는 build되어 있으면 자동으로 쓰이고 Python 코드와 같은 결과를 돌려주므로,
   시간만 달라진다. `um-em`은 `--engine native`일 때만 돈다(기본값 `--engine python`).
3. Panel b는 `input/toy_classes.tsv`를 읽는다(class A 30, B 12, C 6, AB 24, BC 18, AC 10 reads). script는
   균등 분할에서 시작해 plain EM을 돌리고, 반복마다 tangent-plane bound
   `max_i grad_i - N`을 계산한다(`grad_i = sum over classes holding i of reads / class proportion`). 이 bound는
   현재 log-likelihood와 그 최댓값 사이 거리의 상한이다 (`em._squarem`, `done`).
4. 점선은 정지 tolerance(허용 오차) `min(GAP_TOL, DUAL_TOL) = min(0.5, 1e-4)` nats이다
   (`input/agreement.tsv`). 점은 그 아래로 내려간 첫 반복이다(이 예에서는 17). 그때의 count는
   maximum-likelihood count에서 6.9e-5 reads 떨어져 있다. 둘 다 선 아래에서 멈춘 두 engine은
   log-likelihood가 서로 1e-4 nats 안에 있지만, byte까지 같지는 않다.
5. 표는 두 engine 사이에서 측정한 가장 큰 차이를 보여 준다. 기본 tolerance에서 0.028 reads,
   둘 다 1e-10 인증까지 돌리면 1.4e-8 reads이다(`native/um-em/README.md`, "Measured"). test가 확인하는
   한계도 함께 적었다(`tests/test_native_em.py`의 `COUNT_TOL = 0.25`, `TIGHT_TOL = 1e-5`).
6. 무작위 부분: native engine은 `rand_pcg` `Pcg64`를 쓰고, 작업 단위마다 generator 하나를
   (key = seed와 sample index, domain, part, replicate index)로 seed한다. 그래서 같은 seed라도 numpy와 다른 추출이 나오고,
   결과는 `--threads`에 따라 달라지지 않는다. bootstrap(read를 복원 추출해 다시 계산하는 일) table과 realization(애매한
   read를 무작위로 배정해 만든 table) table은 분포로 비교한다.

#### 코드 위치

- `src/unclassified_meta/em.py`: `_squarem` (정지 검사 `done`), `_dual_gap`, `GAP_TOL`, `DUAL_TOL`,
  `expected_counts`, `imputations`, `engine`, `native_job`, `NATIVE_GENERATOR`, `NATIVE_SEED`
- `native/um-em/README.md` (일치 기준, 측정한 차이, 실행 시간), `native/um-em/src/`
- `native/um-fragments/README.md`, `native/um-fragments/tests/bench.py`
- `native/um-paf/README.md`, `native/um-paf/tests/bench.py`
- `tests/test_native_em.py`: `COUNT_TOL`, `TIGHT_TOL`

#### 한계

- 실행 시간은 부하가 걸린 컴퓨터에서 합성 입력으로 한 번씩 잰 값이다. 실제 자료로는 시간을 재지 않았고,
  `panel-quant` / `taxa-table`을 처음부터 끝까지 잰 적도 없다.
- 작은 예는 plain EM과 tangent-plane bound만 쓴다. 실제 코드는 SQUAREM으로 가속하고, dual
  bound(`_dual_gap`)와 Newton polish를 더하며, laminar group은 closed form으로 푼다.
- script는 두 engine 중 어느 것도 실행하지 않았다. 작은 예의 숫자는 script 안의 numpy 줄에서 나온다.
- `um-fragments centrifuge-audit`(`classify-audit`의 helper)와 `um-fragments control-grid`(`control-summary`의
  helper)는 `native/um-fragments/README.md`에 실행 시간이 없으므로 막대가 없다.
- 뺀 내용: `em.imputations` 실행 시간(201.0 s -> 65.5 s, 1 thread), 3-thread 행,
  threshold를 준 `parse_centrifuge` 행, 분포 기준(평균은 표준오차 5배 이내,
  분산 비 0.6-1.67).

파일: [`figures/alg25_engine_agreement_speed/`](../figures/alg25_engine_agreement_speed) (입력 data, script, PNG, PDF, SVG).

## 종이 변했는가, 종이 가진 유전자가 변했는가?

![종이 변했는가, 종이 가진 유전자가 변했는가?](../figures/alg26_metapangenome/alg26_metapangenome.png)

benchmark(정답을 아는 자료로 하는 성능 시험) 코드(`benchmarks/metapangenome`)이며, pipeline(여러 단계를 이은 처리 흐름) command가 아니다. (a) benchmark가 서로 교차시키는 catalog(유전자 cluster 목록) 세 가지와 read 배정 방법 세 가지, 그리고 모의실험 regime(모의실험 조건) 세 가지. (b) regime 1의 계산 예: 종 하나, core gene(그 종의 모든 균주가 가진 유전자) 세 개와 accessory gene(일부 균주만 가진 유전자) 세 개, control sample 하나와 treated sample 하나. gene depth를 그 종 core gene의 depth로 나누면 세포당 copy 수가 된다. 아래쪽 표는 종이 변하지 않았는데도 모든 reference gene으로 낸 종 추정값이 떨어지고, core만 쓴 추정값은 그대로임을 보여 준다. (c) 두 sample에서 유전자 여섯 개의 세포당 copy 수. 점선은 세포당 copy 하나이다.

#### 단계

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

#### 코드 위치

- `benchmarks/metapangenome/evaluate.py`: `_quantify_sample_classes`, `_species_table_da_fit`,
  `_gene_carriage_table_fit`, `_ols_two_group_fit`, `_pool_or_single_test`,
  `check_structural_zero_no_threshold`, `evaluate_regimes`
- `benchmarks/metapangenome/simulate.py`: `simulate_regimes` (`_regime_spec`)
- `benchmarks/metapangenome/pangenome.py`: `augment_pangenome`, `GeneCluster`
- `benchmarks/metapangenome/__init__.py`: `main` (옵션과 기본값)
- `benchmarks/metapangenome/README.md`

#### 한계

- 작은 예는 group마다 sample이 하나뿐이어서 계산만 보여 준다. 검정에는 group마다 sample이 적어도 두 개
  필요하다. 작은 예의 숫자는 지어낸 것이고, carriage 값은 regime 1의 것이다.
- 종이 하나이면 상대 풍부도가 항상 1이므로, slide는 depth(bp당 read 수)를 보여 준다.
- 뺀 내용: median bias 보정을 하는 종 수준 검정(`_species_table_da_fit`), 짝지은
  RNA 층과 DNA copy 보정, FDR(거짓 발견 비율)과 검정력 표(경험적 FDR은 replicate별 false discovery
  proportion의 평균), `case_summary.tsv`, 외부 비교 도구(`--external-profiles`),
  train/evaluation 분리 검사, read를 cluster에 배정하는 방법(equivalence class).
- script는 benchmark를 import하지 않는다. 숫자를 benchmark 실행으로 확인하지 않았다.

파일: [`figures/alg26_metapangenome/`](../figures/alg26_metapangenome) (입력 data, script, PNG, PDF, SVG).

## Zymo mock community: 어느 단계가 각 kit species를 되찾는가

![Zymo mock community: 어느 단계가 각 kit species를 되찾는가](../figures/alg27_zymo_benchmark/alg27_zymo_benchmark.png)

benchmark script `benchmarks/metagenomics_eval/zymo_decomposition.py`이며, 숫자는 지어낸 예이다. Zymo mock community(조성을 아는 균주를 섞어 만든 표준 시료)를 쓴다. (a) reference 제목이나 taxID가 kit species(Zymo 제품에 들어 있는 종)인지 정하는 규칙의 순서를 제목 여덟 개에 적용했다. 마지막 열은 판정한 규칙의 번호이다. (b) 입력 fragment 1,000개인 sample 하나: baseline classifier(read를 분류군에 배정하는 프로그램), 더 큰 database, assembly(read를 이어 붙여 contig를 만드는 일)와 panel(정량 대상 서열과 decoy를 모은 reference)을 거친 뒤의 kit species별 count, 각 종의 recovery stage, rank(종, 속 같은 분류 단계)에서 배정되지 않은 나머지, expected share에 대한 L1 오차. (c) expected share와, baseline 및 assembly 뒤에 찾은 share. (d) expected share는 sample 또는 mixture label(even, log)로 찾는다.

#### 단계

1. 대응 (`_match_kit_species`). 규칙 1: 제목에 virus, phage, plasmid, satellite, viroid,
   transposon 단어가 있거나 taxID가 12450이면 kit species가 아니다. 규칙 2: taxID가 있으면 taxID가 정한다. 알려진
   strain taxID는 그 species taxID로 바꾼 뒤(511145 -> 562) kit 목록에서 찾는다.
   `--nodes`가 있으면 `nodes.dmp`의 경로에서 species를 찾는다. lineage 이름 가운데 kit species가 있어도
   인정한다. 그 밖의 taxID는 kit species가 아니다. 규칙 3: taxID가 없고 제목에 `-like`가 있으면
   거부한다(panel bin(같은 생물에서 온 것으로 묶은 contig 집합)에는 "<title>-like"라는 이름이 붙는다). 규칙 4: 제목이 kit 이름이나 동의어여야 한다
   (`Lactobacillus fermentum` -> `Limosilactobacillus fermentum`). 이름만 있거나, 이름 뒤에 strain 표기가 올 수 있다
   (`str.`, `strain`, `subsp.`, 숫자가 든 token, 또는 `EGD-e` 같은 표기). 이름 뒤에 오는 평범한 대문자 시작
   단어는 strain 표기가 아니다.
2. script는 코드에서 옮겨 온 정규식으로 이 규칙들을 `input/labels.tsv`에 적용한다.
3. 한 kit species에 대응하는 모든 feature의 count를 단계마다 sample별로 더한다
   (`_profile_species_lookup`). 모든 단계가 같은 입력 총수를 보고해야 하며, 이 값이 분모이다.
4. `recovery_stage` (`decompose_zymo`): baseline count가 `--min-count`(기본값 1.0) 이상이면
   `baseline_detected`, 아니면 `--expanded-db` count가 그 이상일 때 `db_expansion_only`, 아니면
   `--assembly` count가 그 이상일 때 `assembly_recovered`, 그것도 아니면 `still_missed`이다. 예: 두 종은
   baseline에서, 한 종은 더 큰 database에서, 한 종은 assembly 뒤에 나온다.
5. 어떤 kit species에도 대응하지 않는 feature는 extra candidate이다: `non_kit_taxon`, `sequence_only_unresolved`
   (panel class unmatched, like, protein_like), `unresolved_at_rank`. rank에서 배정되지 않은 수 = 입력
   - kit count - `non_kit_taxon` count: baseline에서 1,000 - 440 - 10 = 550, assembly 뒤에는 78.
6. Expected share (`--expected-tsv`, 열 `expected_read_prop`; `_match_expected_row`): sample 이름을 적은 행이
   하나 있으면 그 행을 쓴다. 없으면 sample이 비어 있고 `mixture`가 `--mixtures sample=even|log`로 준 sample의 label과
   같은 행을 쓴다(대소문자 무시). 맞는 행이 없으면 오차는 NA로 남는다.
7. `read_prop_l1_<step>` = kit species에 대한 |count / input - expected_read_prop|의 합:
   이 예에서 0.560 (baseline), 0.345 (더 큰 DB), 0.090 (assembly).

#### 코드 위치

- `benchmarks/metagenomics_eval/zymo_decomposition.py`: `normalize_species_label`, `_match_kit_species`,
  `REFERENCE_SUFFIX_RE`, `STRAIN_DESIGNATION_RE`, `LIKE_LABEL_RE`, `NON_TARGET_ORIGIN_RE`,
  `_profile_species_lookup`, `_unresolved_category`, `_resolve_stage_totals`, `_load_expected_table`,
  `_match_expected_row`, `decompose_zymo`, `main`
- `benchmarks/metagenomics_eval/adapters.py`: `UNRESOLVED_CLASSES`, `MethodProfile`
- `benchmarks/metagenomics_eval/README.md`

#### 한계

- 모든 count와 expected share는 지어낸 것이다(kit species 열 개 중 네 개). 실제 kit 비율은
  보여 주지 않는다. script는 `zymo_decomposition.py`를 실행하지 않았다.
- `zymo_decomposition.py`는 Zymo kit에 포함된 10개 species를 평가한다.
- script의 대응 함수에는 `--nodes` taxonomy 탐색과 lineage 규칙이 빠져 있다.
- 이 분해에는 host(숙주)나 decoy(대상이 아닌 read를 받아 내는 서열) class가 없다. 채점 rank에서 판정이 없는 fragment는
  나머지 하나로 묶인다. detection precision, recall, Bray-Curtis, RMSE, Spearman, decoy rate는
  `score_benchmark.py`의 것이고, 이 script는 Zymo sample이 아니라 합성 mock cohort를 채점한다.
- 뺀 내용: `expected_genome_prop`(저장만 하고 오차는 계산하지 않음), 외부 profile(`--external`),
  `assembly_unique_count`, `reconciliation_status`, 봉인된 출력(`zymo_species_decomposition.tsv`,
  `zymo_extra_candidates.tsv`, `zymo_summary.tsv`, `zymo_report.md`).

파일: [`figures/alg27_zymo_benchmark/`](../figures/alg27_zymo_benchmark) (입력 data, script, PNG, PDF, SVG).
