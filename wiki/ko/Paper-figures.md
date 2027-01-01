[홈](Home.md) · [English](../Paper-figures.md) · [성능 비교](Benchmarks.md) · [보충 그림 S1–S15](Supplementary-figures.md)

## 논문 그림

그림을 누르면 원본 크기로 볼 수 있다. 영문 페이지에는 논문의 그림 설명을 실었다. 논문에서 비교한 합성 자료는 14종을 포함한 시료 6개다. [설치 후 실행하는 벤치마크](Benchmarks.md)는 11종을 포함한 시료 4개를 쓴다.

[Overview](#graphical-abstract) · [1](#figure-1) · [2](#figure-2) · [3](#figure-3) · [4](#figure-4) · [5](#figure-5) · [6](#figure-6)

### Graphical abstract

[![분석의 네 가지 핵심 원리](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Graphical_Abstract.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Graphical_Abstract.png)

**분석의 네 가지 핵심 원리**

분류 기준 보정, 조립 서열 정량, 공동 배정과 통계 추론의 관계를 보여 준다.

### Figure 1

[![전체 분석 흐름](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_1.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_1.png)

**전체 분석 흐름**

전처리한 read(시퀀싱으로 읽은 서열)를 분류 여부에 따라 나눈다. 조립한 서열과 기존 분류 결과를 합칠 때 같은 fragment(한 쌍 또는 단일 read)를 한 번만 센다.

### Figure 2

[![종 검출과 서열 회수](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_2.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_2.png)

**종 검출과 서열 회수**

종 이름을 맞힌 경우와 서열만 회수한 경우를 구분한다. 두 분류기 모두 배정하지 못한 Zymo read가 어느 단계에서 회수됐는지도 보여 준다.

### Figure 3

[![풍부도 추정 오차](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_3.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_3.png)

**풍부도 추정 오차**

합성 시료의 정답과 추정치를 비교한다. 두 Zymo 표준 시료에서는 전체 입력 수를 분모로 종별 비율의 절대 오차를 합산했다.

### Figure 4

[![통계 검정과 배정 불확실성](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_4.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_4.png)

**통계 검정과 배정 불확실성**

여러 후보에 맞는 read의 비율을 바꾸면서 잘못된 검출, 신뢰구간이 참값을 포함하는 비율, 검정력을 비교했다.

### Figure 5

[![공개 데이터 분석](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_5.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_5.png)

**공개 데이터 분석**

토마토 RNA-seq의 단계별 read 수, 토양과 영아 장내 자료의 marker(분류 확인에 쓴 표지 서열) 일치율, 돼지 장내 자료의 추가 배정량을 보여 준다.

### Figure 6

[![처리 시간과 메모리](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_6.png)](https://raw.githubusercontent.com/wiki/wyim-pgl/unclassified_meta/images/Figure_6.png)

**처리 시간과 메모리**

합성 시료 6개의 처리 비용을 비교하고 Zymo 자료로 CPU thread 수와 입력량에 따른 처리 시간, 정밀도, 재현율을 측정했다.
