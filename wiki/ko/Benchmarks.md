[홈](Home.md) · [English](../Benchmarks.md) · [설치 확인용 예제](#설치-확인용-예제) · [장내 시료 40개](#ibd40) · [비교 코드](../../benchmarks/README.md)

## 조립하면 무엇을 더 찾을까?

**합성 시료 6개에서는 시료마다 14종 중 9종의 이름을 맞히고 4종의 서열을 추가로 찾았다.** 공개 Zymo 시료에서는 DB를 넓힌 단계에서 이미 10종을 모두 검출했다. 그 뒤 조립이 더한 것은 기존 분류기가 놓친 read의 근거였다.

[종 회수율](#합성-시료-6개) · [도구별 비교](#zymo) · [미분류 read 회수](#미분류-read-회수) · [실행 시간과 메모리](#실행-시간) · [Python과 Rust](#python과-rust)

## 합성 시료 6개

시료마다 정답을 아는 14종을 넣었다. **Recall(재현율)**은 종 이름을 맞힌 수를 14로 나눈 값이다. **Precision(정밀도)**은 보고한 종 중 정답에 포함된 비율이다. 이 실험에서는 일곱 방법의 precision이 모두 100%였다. 서열만 찾아낸 경우는 종 수준 recall에서 제외한다. [LCA는 공통 조상까지만 배정하고 EM은 동점 수를 나눈다.](Read-assignment.md) **L1**은 종별 비율 오차의 절댓값을 더한 값으로 0에 가까울수록 좋다.

| 방법 | Recall | L1 오차 | 시간(초) |
|---|---:|---:|---:|
| Kraken2 | 51.2% | 0.5789 | 1.55 |
| Kraken2 + panel | 51.2% | 0.5789 | 43.02 |
| 모의 LCA | 44.0% | 0.5839 | 12.91 |
| 모의 균등 배분 | 44.0% | 0.5792 | 11.67 |
| 모의 EM | 44.0% | 0.5537 | 12.99 |
| Panel + posthoc EM | 64.3% | 0.3836 | 46.67 |
| Panel + Joint EM | 64.3% | 0.3836 | 46.53 |

회수율과 오차는 시료별 평균이고, **시간은 시료 6개 전체를 16 thread(동시 작업 단위)로 한 번 실행한 경과 시간**이다. 공통 처리 시간도 포함했다. Kraken2는 합성 reference(비교 기준 서열)를 썼다. 아래 다섯 행은 Centrifuger 형식으로 결과를 출력하는 모의 분류기에서 시작한다. 실제 Centrifuger의 속도나 정확도를 나타내지 않는다. 균등 배분의 시간에는 공통 분류 단계만 기록됐다.

- **추가 비용과 효과**. 모의 EM에 조립, panel(정량용 서열 모음), 분류군 배정과 Joint EM을 더하면 33.54초가 더 걸렸다. 반올림 전 수치로 종 회수율은 20.2%p 올랐고 L1 오차는 30.7% 줄었다.
- **무엇을 더 맞혔나?** 시료마다 reference와 서열이 다른 균주 3개(세균 2개, 바이러스 1개)를 넣어 총 18건을 비교했다. 종 이름을 맞힌 횟수는 모의 LCA 1건, Kraken2 7건, 두 panel EM 방식 각각 18건이었다. 이 비교에서 평가한 단위는 종이다.
- **항상 종이 더 늘어나는가?** Kraken2에 panel만 더한 경우 나머지 출처의 서열을 찾았지만 맞힌 종 수는 그대로였다. 두 EM 병합 방식의 결과도 표에 표시한 자리까지 같았다. [LCA, EM, posthoc과 Joint EM 계산 예](Read-assignment.md)

[방법별 집계표](../figures/benchmark/input/six_sample_comparison.tsv) · [시료별 9종, 서열만 4종, 미검출 1종](Supplementary-figures.md#figure-s3) · [Reference별 비교](Paper-figures.md#figure-2)

## Zymo

세균 8종과 효모 2종을 섞은 공개 표준 시료다. 균등 혼합물([ERR2984773](https://www.ebi.ac.uk/ena/browser/view/ERR2984773))에는 8,723,192개, 농도 차이가 큰 로그 혼합물([ERR2935805](https://www.ebi.ac.uk/ena/browser/view/ERR2935805))에는 46,475,242개의 fragment(단일 read 하나 또는 한 쌍)가 있었다. 한 시료 안에서는 모든 방법에 같은 전처리 결과를 사용했다.

**검출**은 추정 fragment가 한 개 이상인 기준 종의 수다. 두 시료에서 검출 수가 같아 한 열에 썼다. **L1**은 전체 입력 fragment를 분모로 구한 종별 비율과 기준 DNA 비율의 차이를 절댓값으로 바꿔 10종에 걸쳐 합한 값이다. 기준 10%인 종을 7%로 추정하면 0.03이 더해진다. 0.0714를 회수율 7.14%로 읽으면 안 된다.

| 방법 | 검출 | 균등 L1 | 로그 L1 |
|---|---:|---:|---:|
| Kraken2 Standard-8 | 8/10 | 0.8512 | 0.9711 |
| Bracken Standard-8 | 8/10 | **0.3944** | 0.2580 |
| Centrifuger 제한 DB | 8/10 | 0.6383 | 0.9097 |
| Centrifuger-quant | 8/10 | 0.4978 | 0.4751 |
| Centrifuger `core_nt` LCA | 10/10 | 0.7086 | 0.8733 |
| `unclassified-meta` posthoc EM | 10/10 | 0.4719 | **0.0714** |
| `unclassified-meta` Joint EM | 10/10 | 0.4719 | **0.0714** |

**전체 입력 fragment를 분모로 둔 이 일곱 방법의 비교에서는 균등 시료에서 Bracken, 로그 시료에서 두 panel EM 방식의 오차가 가장 작았다.** 분모, reference, 비교 도구를 바꾸면 순위도 [달라진다](#순위가-바뀌는-조건). Bracken은 Kraken2 결과로 양을 다시 추정한다. `centrifuger-quant`는 비교를 위해 별도로 실행한 도구다. `unclassified-meta`는 자체 EM을 사용한다. 로그 시료에서 `core_nt` LCA의 0.8733이 0.0714로 줄어든 단계에는 조립과 배정 방식의 변화가 모두 포함된다.

효모 2종은 `core_nt`에서 이미 검출됐다. **조립으로 새로 검출한 기준 종은 0종**이다. Joint EM은 균등 시료에서 기준 목록 밖의 종도 878개, 로그 시료에서 1,104개 보고했다. 따라서 균등 시료의 recall은 10/10 = 100%지만 precision은 10/888 = 1.13%다.

[7개 방법 수치](../figures/benchmark/input/zymo_method_comparison.tsv) · [단계별 검출](../figures/benchmark/input/zymo_summary.tsv) · [세 단계의 반올림 전 오차](../figures/benchmark/input/zymo_read_share_error.tsv) · [검출 기준에 따른 변화](Supplementary-figures.md#figure-s13)

### 순위가 바뀌는 조건

- **예측값만 보정한 L1 오차**는 10종의 추정 수를 반올림 전에 그 합으로 나누고 발표된 기대 DNA 비율과 비교한 값이다. 균등·로그 시료에서 Bracken은 0.4013과 0.0438, Joint EM은 0.5256과 0.0663이다. 로그 시료의 기대 비율 합이 0.99968769라서 아래처럼 기대 비율까지 합이 1이 되도록 조정하면 값이 조금 달라진다.
- **우점종 하나의 영향**. *Listeria monocytogenes*는 로그 시료 기대 DNA의 89.1%이고, Kraken2에서 Joint EM으로 줄어든 오차의 93.2%가 이 종에서 나왔다. 나머지 9종의 오차 합은 Bracken 0.0252, Joint EM 0.0385다.
- **Reference**. Bracken은 Standard-8(8.1 GB), 위 표의 panel EM은 `core_nt`를 썼다. 제한 DB를 쓴 Joint EM은 균등 시료에서 0.3648로 Bracken보다 낮았다. 이때 효모 2종은 이름 없는 panel feature로 남았다.
- **다른 profiler(조성 추정 도구)**. 추정값과 기준값의 DNA 비율을 모두 다시 맞추면 Sylph가 균등(0.2946, Joint EM 0.5256)과 로그(0.0336, Joint EM 0.0661)에서 더 낮았다. 검출한 종은 10종 중 각각 9종과 6종이다.
- **농도 차이가 있는 다른 표준**. NIBSC Gut-HiLo-RR에서는 같은 계산으로 Bracken(0.3696)과 Sylph(0.4255)가 Joint EM(0.4338)보다 낮았다.

[모든 방법의 재조정 오차](../figures/benchmark/input/rescaled_error.tsv). `dna` 행은 `dna` 행끼리만 비교한다. `genome_copy` 행은 기준 조성이 다르다.

### 미분류 read 회수

여기서는 **Kraken2 Standard-8과 제한 DB를 사용한 Centrifuger가 모두 분류하지 못한 쌍**만 센다. 분모는 균등 244,885쌍, 로그 265,300쌍이다. 각 쌍을 아래 한 행에만 넣었다.

| 처음 근거를 얻은 단계 | 균등(쌍) | 로그(쌍) |
|---|---:|---:|
| DB 확장 | 238,732 (97.49%) | 253,567 (95.58%) |
| 조립 후 분류군 배정 | 222 (0.09%) | 1,345 (0.51%) |
| 조립 후 서열만 회수 | 2,484 (1.01%) | 4,449 (1.68%) |
| 끝까지 미해결 | 3,447 (1.41%) | 5,939 (2.24%) |

백분율은 각각 반올림했다. 로그 시료는 DB를 넓힌 후 11,733쌍이 남았다. 조립은 그중 1,345 + 4,449 = **5,794쌍(49.4%)**을 회수했다. 처음 두 도구가 놓친 전체 265,300쌍을 분모로 쓰면 같은 5,794쌍이 **2.18%**다. 1,345는 read 쌍 수이고 분류군에는 종보다 높은 단계도 포함된다.

[쌍 수와 백분율](../figures/benchmark/input/zymo_read_recovery.tsv) · [그림 2D](Paper-figures.md#figure-2)

<details><summary>다른 시료에서도 같은 도구가 가장 정확할까? NIBSC 장내 표준 시료 두 개</summary>

아래 방법은 두 시료에서 각각 19종을 모두 검출했다. 이 표의 composition L1(조성 오차)은 예측된 전체 세균 종의 합을 1로 맞춘 뒤 계산한다. Zymo와 분모가 달라 이 표 안에서만 비교한다.

| 방법 | Gut-Mix-RR | Gut-HiLo-RR |
|---|---:|---:|
| Kraken2 | 0.4902 | 0.5329 |
| Bracken | **0.3913** | **0.4157** |
| 제한 DB LCA | 0.5155 | 0.5252 |
| Centrifuger-quant | 0.4999 | 0.5868 |
| 확장 DB LCA | 0.4296 | 0.5329 |
| 배경 EM(panel 없음) | 0.3962 | 0.4446 |
| Joint EM | 0.3962 | 0.4446 |

배경 EM은 조립 전에 이미 Joint EM과 같은 오차에 도달했다.

[종 수와 조성 오차](../figures/benchmark/input/nibsc_composition.tsv) · [그림 S6B](Supplementary-figures.md#figure-s6)

</details>

## 실행 시간

로그 시료 100만 쌍을 Intel Xeon E5-2683 v4에서 세 번 실행한 **평균 경과 시간(초)**이다. Kraken2 Standard-8은 분류만, `unclassified-meta`는 `core_nt` 분류부터 panel 정량까지 측정했다. **같은 열에서 thread 수의 효과를 비교**한다. 그룹 간 검정 시간은 두 열 모두에 포함되지 않는다.

| Thread 수 | Kraken2(초) | Panel 정량까지(초) |
|---:|---:|---:|
| 4 | 9.40 | 1,296.77 (21분 37초) |
| 8 | 9.41 | 856.04 (14분 16초) |
| 16 | 9.28 | 750.78 (12분 31초) |

4개에서 16개로 늘리면 panel 정량까지 약 9분 줄었다(1.73배). 16개일 때 peak RSS(최대 사용 메모리)는 Kraken2 약 8.0 GiB, panel 정량까지 약 198.0 GiB였다. 사용한 index와 작업 범위가 다르다. [반복별 측정값](../figures/benchmark/input/thread_scaling.tsv)

**입력량을 늘리면?** 다음 비교는 8 thread로 panel의 분류군 판정, Joint EM과 채점까지 포함했다. 그래서 같은 100만 쌍도 위 표보다 오래 걸린다. 각 행은 같은 입력을 세 번 측정한 평균이다.

| 입력(쌍) | 시간(초) | Recall | Precision |
|---:|---:|---:|---:|
| 50만 | 854.90 (14분 15초) | 100% | 13.70% |
| 100만 | 1,084.11 (18분 4초) | 100% | 9.71% |
| 200만 | 1,586.53 (26분 27초) | 100% | 7.46% |
| 500만 | 3,032.24 (50분 32초) | 100% | 4.83% |

50만 쌍에서 이미 기준 종을 모두 찾았다. 입력이 늘면서 한 fragment 이상이라는 검출 기준을 넘은 목록 밖의 종이 더 많아졌다. [입력량별 측정값](../figures/benchmark/input/depth_scaling.tsv) · [그림 6](Paper-figures.md#figure-6)

### Python과 Rust

**아래 숫자는 모두 한 작업에 걸린 초다.** 한 thread로 각 구현을 세 번 실행했다. Python으로 imputation(동점 배정을 다시 뽑는 일) 20회를 세 번 실행한 결과는 작은 순서로 38.20초, **40.19초**, 42.34초다. 가운데 값이 median(중앙값)이다. 6,860은 입력 항목 수이고, 40.19초는 20회를 모두 마친 시간이다.

| 작업 | Python(초) | Rust(초) | 배율 |
|---|---:|---:|---:|
| EM 집계 6,860개 | 0.1182 | 0.0553 | 2.14배 |
| 20회 대체 | 40.1946 | 20.4923 | 1.96배 |
| 대조 자료 5만 건 요약 | 1.5317 | 1.4813 | 1.03배 |
| 분류 파일 5만 행 읽기 | 0.6729 | 0.0318 | 21.13배 |
| PAF 정렬 기록 20만 행 읽기 | 0.9924 | 0.2923 | 3.40배 |

배율은 반올림 전 Python 시간을 Rust 시간으로 나눈 값이다. 21.13배는 분류 결과 파일을 읽는 작업에만 해당한다. [측정 30건](../figures/benchmark/input/python_vs_rust_runs.tsv) · [중앙값과 속도비](../figures/benchmark/input/python_vs_rust_benchmark.tsv)

별도의 합성 시료 6개에서 panel 정량의 불확실성을 계산할 때 1 thread에서는 Python 92.1초(1분 32.1초), Rust 10.2초가 걸렸다. 6 thread에서는 각각 21.8초와 5.2초였다. [작업별 시간](../figures/alg25_engine_agreement_speed/input/timings.tsv) · [결과 일치 여부](Algorithms-7-Native-helpers-and-benchmarks.md)

## IBD40

같은 시료 40개에서 ANCOM-BC2의 보정 P값이 0.05보다 작은 항목은 Core EM 1,138개, Joint EM 1,660개였다. 20회 배정한 결과를 통합하자 각각 **4개와 47개**가 남았다. Joint EM에서 높은 신뢰도로 판정된 항목은 없었다. 이 수치는 그룹 간 차이를 보인 후보 수다. 위 합성 시료의 종 회수율과는 의미가 다르다. [다섯 외부 도구와의 비교 및 분모 확인](IBD40.md)

## 설치 확인용 예제

위의 6개 시료와 별개인 **시료 4개, 시료당 11종**의 예제다. [기본 환경](How-to-install.md)을 활성화하고 저장소 최상위 폴더에서 새 출력 폴더를 지정한다. 외부 DB를 내려받을 필요가 없다.

```bash
OMP_NUM_THREADS=4 python -m benchmarks.metagenomics_eval.run_benchmark \
  --outdir benchmark42 --seed 42 --depth 1.0 -t 4
cat benchmark42/results/benchmark_report.md
cut -f1-9 benchmark42/results/benchmark_per_sample.tsv
```

모든 방식에서 11종 중 6종의 이름을 맞혔다. Precision은 6/6 = 100%, recall은 6/11 = 54.5%, 두 비율의 조화평균인 F1은 0.706이다. Panel을 쓰면 나머지 5종에서도 서열을 찾는다. Bray–Curtis는 L1을 관측 비율과 기대 비율의 합으로 나눈 값이다. 두 오차 모두 작을수록 좋다.

| 방법 | L1 | Bray–Curtis |
|---|---:|---:|
| Kraken2 | 0.4709 | 0.3658 |
| Kraken2 + panel | 0.4709 | 0.3658 |
| 모의 LCA | 0.4936 | 0.3767 |
| 모의 균등 배분 | 0.4876 | 0.3620 |
| 모의 EM | 0.4589 | 0.3408 |
| 모의 EM + panel | 0.4589 | 0.3408 |

![합성 시료 4개의 결과](../figures/benchmark/benchmark.png)

[전체 요약](../figures/benchmark/input/benchmark_summary.tsv) · [시료별 결과](../figures/benchmark/input/benchmark_per_sample.tsv) · [단계별 시간과 메모리](../figures/benchmark/input/step_resources.tsv)

`benchmark_per_taxon.tsv`에서 종별 결과를 확인하고 `MANIFEST.json`을 결과와 함께 보관한다. `wall_s`는 경과 시간(초), `cpu_s`는 CPU 사용 시간의 합(초), `peak_rss_mb`는 최대 사용 메모리(MiB)다. 빈칸은 측정값이 없다는 뜻이다.
