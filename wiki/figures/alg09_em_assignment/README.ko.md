# EM 배정: 여러 target에 맞는 read는 추정 풍부도에 따라 나눈다

**그림 설명.** `--ambiguous em`과 `--assign em` 뒤에서 도는 EM(여러 후보에 맞는 read를 추정 비율로 나누는 반복
계산)이다(`em.expected_counts`). **a**, 한 sample의 예시 equivalence class(같은 후보 집합을 가진 read 묶음) 여섯
개, target 비율의 log-likelihood(로그 가능도), 그리고 반복을 시작하기 전에 정해지는 것: 서로 독립인 group, 최적
share가 정확히 0인 target, laminar(class끼리 포함되거나 겹치지 않는) group의 closed form(반복 없이 바로 구하는
해). **b**, E-step과 M-step. 첫 몇 EM step의 기대 read 수, log-likelihood, certified bound(최댓값까지 남은 거리의
보증된 상한), 손으로 계산한 step 하나, 그리고 기록되는 count. **c**, plain EM과 SQUAREM(EM step 두 번으로 다음
위치를 외삽하는 가속법)의 EM step별 certified bound와 정지 수준, 가속 규칙.

## 단계

1. **class (a).** input은 `{candidate set: reads}`이다. 여기서는 target A-D에 걸친 class 여섯 개에 read 108개가
   있다.
2. **group (a).** read를 공유하지 않는 target은 따로 fit한다(`_class_components`).
3. **dominated target (a).** D는 A와 함께만 나오고, A는 더 많은 class에 들어 있다. D의 share를 A로 옮겨도
   likelihood는 결코 낮아지지 않으므로, fit 전에 D를 정확히 0으로 둔다(`dominated`).
4. **laminar group (a).** group의 어느 두 class도 포함 관계이거나 서로 겹치지 않으면 최댓값에 closed form이
   있다(`_Tree.flow`): child의 share는 그 아래 read 수를 parent 아래 read 수로 나눈 값이다. 예시에는 교차하는
   class({A, B}와 {B, C})가 있어 EM이 필요하다.
5. **시작 (b).** 공유 class마다 dominated가 아닌 후보들에게 똑같이 나눈다: 58, 36, 14, 0.
6. **E-step과 M-step (b).** 기대 read 수 x_i = theta_i * (i가 든 class에 대해 n_j / (그 class의 share)를 더한
   값). 새 비율 theta_i = x_i / N. 표에는 step 0-4와 마지막 plain EM step이 있다.
7. **정지 규칙 (b, c).** bound max_i(x_i / theta_i) - N은 log-likelihood가 최댓값보다 얼마나 아래에 있는지를
   제한한다. 이 bound, 또는 `_dual_gap`의 더 좁은 dual bound가 min(`gap_tol` 0.5, `dual_tol` 1e-4) 이하이면 fit을
   멈춘다. `max_iter`는 200000이다. 거기에 이르지 못한 fit은 `converged = False`가 되고 `panel-quant`는 error로
   멈춘다.
8. **SQUAREM (c).** code는 EM step 두 번으로 외삽하고 EM step을 한 번 더 한 뒤, log-likelihood가 두 번째 EM
   step의 값보다 낮지 않을 때만 그 결과를 받아들인다. 그렇지 않으면 step 길이를 plain EM step 쪽으로 옮긴다.
   예시는 plain EM step 22번, 또는 SQUAREM iteration 4번(EM step 12번)이 필요하다.
9. **반올림 (b).** `round_preserving`은 소수 6자리로 쓰고, 나머지가 가장 큰 값부터 올려서 기록된 count의 합이
   read 수와 같게 한다.

## 코드 위치

- `src/unclassified_meta/em.py`: `expected_counts`, `_class_components`, `_fit_component`, `dominated`
- `src/unclassified_meta/em.py`: `_Classes.estep`, `_Classes.loglik`, `_grad`, `_gap`, `_dual_gap`, `_squarem`
- `src/unclassified_meta/em.py`: `_Tree` (laminar closed form), `round_preserving`, `GAP_TOL`, `DUAL_TOL`
- `native/um-em` (`--engine native`): Rust로 쓴 같은 kernel; `native/um-em/README.md`

## 한계

- script는 예시 class에 대해 plain EM, SQUAREM(backtracking이 있는 scheme S3), 두 가지 bound를 구현한다.
  `_newton_polish`는 뺐다. package는 작고 느린 group에서 128번째 iteration마다만 이것을 시도한다.
- 그림의 x축은 계산한 EM step 수다. SQUAREM iteration 한 번에는 EM step 두 번에 더해, 시도한 외삽마다 한 번이
  든다. package는 SQUAREM iteration 수를 보고한다(여기서는 4).
- 그림은 두 방법 모두 tangent-plane bound(접평면으로 구한 상한)를 보여 준다. package는 dual bound에서 조금 더
  일찍 멈출 수 있다. 예시 class에서 script의 SQUAREM 결과를 `em.expected_counts`와 한 번 비교했다: count가 같고
  iteration도 똑같이 4번이다.
- genome 길이 보정은 그리지 않았다. code에 없기 때문이다. EM은 read count에 대해 계산한다.

실행: `~/miniconda3/bin/python alg09_em_assignment.py`
