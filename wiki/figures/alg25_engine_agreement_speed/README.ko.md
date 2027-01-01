# Python engine과 Rust helper: 일치와 속도

**그림 설명.** (a) 호출 아홉 가지를 Python 코드(navy)와 Rust helper(Python이 불러 쓰는 별도 실행 파일)로 실행한
실제 경과 시간(초). Rust helper는 dark red이다. log 축이고 helper별로 묶었다. 숫자를 붙인 두 비율은 가장 큰 것(큰 sample 하나의
`em.expected_counts`, 17×)과 가장 작은 것(`strains.read_paf`, 1.1×)이다. (b) `um-em`에서 "agree within the convergence
tolerance"가 뜻하는 것: equivalence class(같은 후보 집합을 가진 read 묶음) 여섯 개짜리 작은 예에서, log-likelihood(로그
가능도)와 그 최댓값 사이의 인증된 gap이 EM(여러 후보에 맞는 read를 추정 비율로 나누는 반복 계산) 반복마다 줄어든다. 두
engine(EM을 계산하는 구현(Python 또는 Rust))은 min(`gap_tol`, `dual_tol`) = 1e-4 nats 아래에서만 멈출 수 있다. 표는 두
engine 사이에서 측정한 가장 큰 count 차이를 보여 주고, 글은 무작위 추출이 왜 다른지 설명한다.

## 단계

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

## 코드 위치

- `src/unclassified_meta/em.py`: `_squarem` (정지 검사 `done`), `_dual_gap`, `GAP_TOL`, `DUAL_TOL`,
  `expected_counts`, `imputations`, `engine`, `native_job`, `NATIVE_GENERATOR`, `NATIVE_SEED`
- `native/um-em/README.md` (일치 기준, 측정한 차이, 실행 시간), `native/um-em/src/`
- `native/um-fragments/README.md`, `native/um-fragments/tests/bench.py`
- `native/um-paf/README.md`, `native/um-paf/tests/bench.py`
- `tests/test_native_em.py`: `COUNT_TOL`, `TIGHT_TOL`

## 한계

- 실행 시간은 부하가 걸린 컴퓨터에서 합성 입력으로 한 번씩 잰 값이다. 실제 자료로는 시간을 재지 않았고,
  `panel-quant` / `taxa-table`을 처음부터 끝까지 잰 적도 없다.
- 작은 예는 plain EM과 tangent-plane bound만 쓴다. 실제 코드는 SQUAREM으로 가속하고, dual
  bound(`_dual_gap`)와 Newton polish를 더하며, laminar group은 closed form으로 푼다.
- script는 두 engine 중 어느 것도 실행하지 않았다. 작은 예의 숫자는 script 안의 numpy 줄에서 나온다.
- `um-fragments centrifuge-audit`(`classify-audit`의 helper)와 `um-fragments control-grid`(`control-summary`의
  helper)는 `native/um-fragments/README.md`에 실행 시간이 없으므로 막대가 없다.
- 뺀 내용: `em.imputations` 실행 시간(201.0 s -> 65.5 s, 1 thread), 3-thread 행,
  threshold(기준값)를 준 `parse_centrifuge` 행, 분포 기준(평균은 표준오차 5배 이내,
  분산 비 0.6-1.67).
