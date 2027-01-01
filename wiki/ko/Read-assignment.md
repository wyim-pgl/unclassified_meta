[홈](Home.md) · [English](../Read-assignment.md) · [실측 비교](Benchmarks.md) · [그룹 간 차이 검정](Differential-abundance.md#세-방법을-쓰는-이유)

## 한 read가 두 종에 똑같이 맞으면 어떻게 셀까?

**LCA와 EM은 애매한 read를 어떻게 셀지 정한다. Posthoc과 Joint EM은 두 출처의 정보를 언제 합칠지 정한다.** 한쪽 끝만 읽으면 read 하나, 양쪽 끝을 읽으면 한 쌍을 fragment(계수 단위) 하나로 센다. 각 시료는 따로 계산한다.

### 1. 여러 후보에 맞는 fragment 처리

- **LCA**(lowest common ancestor, 가장 가까운 공통 조상)는 두 후보가 공유하는 가장 구체적인 이름까지만 붙인다. 같은 속에 속하는 A종과 B종이 동점이면 속 수준에서는 셀 수 있지만 종 수준에서는 미결정으로 남는다. `ledger.tsv`의 `unresolved_above_rank`에서 확인한다. `taxa-table --assign lca`가 기본값이다.
- **Ledger**(별도 집계)는 panel(정량용 서열 모음)에서 두 feature(정량 단위)가 동점이면 어느 쪽에도 더하지 않고 `ambiguous`에 기록한다. 단독 실행에서는 `panel-quant --ambiguous ledger`가 기본값이다.
- **EM**(expectation-maximization, 배정과 비율 추정을 반복하는 방법)은 시료 안에서 각 후보의 비율을 추정한다. 그 비율에 따라 동점 수를 나누고 다시 비율을 구하는 과정을 값이 안정될 때까지 반복한다. 0.8과 0.2로 나누어도 합계는 한 개다. 소수점은 배정의 기댓값이며 그 종을 확정했다는 뜻은 아니다.

### 2. 합산 시점이 결과를 바꾸는 예

분류기가 배정한 fragment는 첫 번째 표에 들어간다. 분류하지 못한 fragment만 조립한 panel에 다시 맞춰 두 번째 표를 만든다. 두 표의 fragment는 겹치지 않는다. `panel-taxonomy`에서 근거가 있는 경우 두 표의 행이 같은 종을 가리킬 수 있다.

**한 시료에 30개가 있다고 가정하자.** 분류 결과에는 A만 맞는 8개, B만 맞는 2개, A와 B에 모두 맞는 10개가 있다. 나머지 10개는 panel에서 B에만 맞았다. A와 B는 같은 속의 서로 다른 종이다.

| 계산 방식 | A | B | 종 미결정 |
|---|---:|---:|---:|
| LCA에 panel의 B 10개를 더한 경우 | 8 | 12 | 10 |
| Posthoc (따로 추정한 뒤 합산) | 16 | 14 | 0 |
| Joint EM (합친 뒤 한 번에 추정) | 12 | 18 | 0 |

1. **Posthoc**에서는 분류기 쪽 근거 8 대 2를 사용해 동점 10개를 A에 8개, B에 2개 배분한다. 이때 A는 16개, B는 4개다. 뒤에 panel의 B 10개를 더하면 B는 14개다. 먼저 나눈 동점은 그대로 둔다.
2. **Joint EM**에서는 같은 종으로 연결된 후보 정보를 먼저 모은다. 이제 단독 근거는 A 8개, B 12개다. 동점 10개가 4개와 6개로 나뉘어 최종적으로 A는 12개, B는 18개다.
3. 어느 쪽이든 합계는 30개다. 두 쪽이 후보를 공유하지 않거나 나눌 동점이 없으면 두 EM 결과가 같을 수 있다. [Zymo 실측값](Benchmarks.md#zymo)에서도 두 방식의 오차가 소수 넷째 자리까지 같았다.

### 3. 어떤 옵션을 고를까?

종명을 보수적으로 보고하려면 LCA를 쓴다. 동점까지 반영해 양을 추정하려면 EM을 쓴다. 두 표의 기존 추정치를 유지하려면 기본값 `--merge-mode posthoc`을 선택한다. 같은 종의 근거를 양쪽에서 함께 반영하려면 `--merge-mode joint-em`을 쓴다. `full-pipeline`에서는 `panel.merge_mode`를 `joint-em`으로 지정한다. 4단계에서는 선택한 분류 수준마다 LCA 비교표도 만든다.

Joint EM에는 `taxa-table --per-read --assign em`, `unclassified_reads/`에 대해 `--ambiguous em`으로 계산한 panel, `--merge-panel`이 필요하다. 양쪽의 EM 계산 방식과 imputation 횟수를 맞춘다. `--panel-taxonomy`를 주면 연결 근거가 있는 feature만 해당 종의 행으로 합친다. 연결되지 않은 서열은 자체 ID로 남는다. **전체 read로 센 panel을 분류 결과에 그대로 더하면 중복된다.**

### 4. 어떤 파일에서 확인할까?

- `unique_counts.tsv`는 후보가 하나뿐인 수다. `equivalence_classes.tsv`는 후보 목록이 같은 fragment를 묶은 표다.
- `merged/counts.tsv`가 합산 결과다. `merged/collapsed.tsv`가 있으면 어떤 feature가 어느 종으로 들어갔는지 확인한다. `merged/reconciliation.tsv`로 시료별 수가 맞는지 확인한다.
- **Imputation**(가능한 배정을 한 번 뽑는 일)에서는 동점 fragment마다 후보 하나를 뽑는다. `--imputations 20`은 같은 시료로 가능한 정수 집계표 20개를 만드는 옵션이다. 생물학적 반복 수는 그대로다. `da`에서 각 표의 검정 결과를 합치면 `mi_results.tsv`에 기록된다.

[실행 명령](Differential-abundance.md#여러-taxa에-맞는-read-em과-imputation) · [다른 숫자로 그린 계산 예](Algorithms-3-Panel-and-EM.md)
