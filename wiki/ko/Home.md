[English](../Home.md) · [공개 저장소](https://github.com/wyim-pgl/unclassified_meta)

**미분류 read에서 무엇을 더 찾았을까?** 합성 시료 6개에서 `unclassified-meta`는 시료마다 14종 중 9종의 이름을 맞혔다. 다른 4종에서는 서열만 찾았다. [다른 도구와 회수율·오차·실행 시간 비교](Benchmarks.md)에서 차이를 확인할 수 있다.

## 하고 싶은 일부터 선택하기

| 목적 | 먼저 볼 페이지 |
|---|---|
| 예제 시료 3개 돌려 보기 | [설치](How-to-install.md) 또는 [Singularity](Singularity.md) → [예제 실행](Quick-start.md) |
| 내 자료로 시작하기 | [도구별 역할](Tools.md) → [Reference 자동 다운로드](How-to-get-references.md) → [입력 파일 준비](How-to-prepare-input.md) |
| 결과 파일 찾기 | [DAG로 분석 순서 보기](Outputs-explained.md#dag) · [Sankey 숫자 읽기](Outputs-explained.md#sankey) |
| 두 종에 걸친 read 세기 | [30개로 계산하는 LCA, EM, posthoc과 Joint EM](Read-assignment.md) |
| 그룹 간 차이 검정하기 | [ANCOM-BC2, ALDEx2, LinDA를 함께 쓰는 이유](Differential-abundance.md#세-방법을-쓰는-이유) |

## 실제 사례

- [장내 미생물 시료 40개](IBD40.md)에서 통계 기준을 통과한 47개가 높은 신뢰도 판정에서는 0개인 이유를 살펴본다.

- [Zymo 시료 두 개](Benchmarks.md#zymo)에서 DB를 넓혔을 때와 조립을 추가했을 때의 결과를 나눠 본다.
- [선인장 RNA-seq](Real-world-examples.md)에서 read 60만 쌍이 어느 단계로 넘어갔는지 확인한다.
- [본문 그림](Paper-figures.md), [보충 그림](Supplementary-figures.md), [알고리즘 그림](Algorithms.md)에서 분석별 설명을 찾는다.

## 자주 묻는 질문

**어느 단계부터 시작하나?** 원본 FASTQ는 [5단계 분석](How-to-run-and-choose-options.md#5-stage-pipeline-full-pipeline), read별 분류 파일이 있으면 [`run`](Quick-start.md), 요약표만 있으면 [단독 명령](../Workflows.md)을 본다.

**예상과 다른 결과가 나오면?** [출력 설명](Outputs-explained.md)과 [문제 해결](Troubleshooting-FAQ.md)을 먼저 확인한다. [명령 27개](../Run-guide.md)와 [전체 옵션](../Reference.md)은 영어로 제공한다.
