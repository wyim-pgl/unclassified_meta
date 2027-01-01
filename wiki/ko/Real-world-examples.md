# 실제 사례

## 선인장 RNA-seq: unclassified read는 식물 virus였다

**자료.** 선인장(*Opuntia cochenillifera*) 줄기(pad)의 RNA-seq, sample 3개. 선인장 genome에 align되지 않은 read pair만 썼고, sample당 200,000 pair다.

**1단계. Kraken2.** Standard-8 database를 쓴 Kraken2 2.1.3은 이 read pair의 0.5-1.3 %만 분류했다.

**2단계. `unclassified-meta`.** 나머지는 RNA mode로 pipeline(여러 단계를 이은 처리 흐름)에 넣었다. host(숙주)는 선인장 genome, reference는 `download-refs`로 받은 것이다:

```console
unclassified-meta run --input-dir reads --refs refs --host cactus=cactus_genome.fa \
    --mode rna -t 16 --memory 24 --subsample all -o results
```

**결과.**

| Group | unclassified read(classifier가 배정하지 못한 read) pair 중의 비율 |
|---|---|
| Virus | 93.7-96.7 % |
| Host genome | 0.1-0.5 % |
| 식물 단백질 | 0.2-1.0 % |
| Not assembled | 2.8-4.3 % |

virus 두 종이 virus read의 거의 전부를 차지한다:

| 가장 가까운 reference | 미분류 쌍 중 비율 | 염기 일치율 |
|---|---|---|
| *Potexvirus* sp. (NC_040842.1) | 89.6 % | 80.7 % |
| Cactus carlavirus 1 | 5.8 % | 89.0 % |

identity가 80.7 %이므로 이 potexvirus는 reference와 같은 virus가 아니라 그 친척이다. 정확한 k-mer(길이 k의 짧은 서열) 일치에 기대는 read classifier(read를 분류군에 배정하는 프로그램)는 이만큼 달라진 서열에서 일치를 거의 찾지 못한다. assembly(read를 이어 붙여 contig를 만드는 일) 뒤에 BLASTN과 DIAMOND를 쓰면 이런 차이가 있어도 찾아낸다.

전체 run은 2분 53초가 걸렸고 peak 메모리는 6.0 GB였다.

입력 600,000쌍 중 594,697쌍이 미분류였다. 이 중 532,787쌍과 34,399쌍이 각각 두 reference와 가장 가까운 contig에 정렬됐다. 두 번째 mate(쌍의 한쪽 read)만 정렬된 경우도 한 쌍으로 셌다.

![bar chart, cactus RNA-seq](../figures/cactus_rnaseq_read_categories/cactus_rnaseq_read_categories.png)

![Sankey diagram, cactus RNA-seq](../figures/cactus_rnaseq_sankey/cactus_rnaseq_sankey.png)

**여기서 얻을 점.** 식물 RNA-seq에서 unclassified 비율이 크다고 해서 꼭 미지의 생명체나 오염인 것은 아니다. 여기서는 그 식물을 감염한 virus 두 종이었고, database와 많이 달라서 read 분류에 걸리지 않았다.

## 여러분의 사례를 여기에

`unclassified-meta`를 자기 자료에 써 보고 결과를 공유할 수 있다면 <https://github.com/wyim-pgl/unclassified_meta/issues>에 issue를 연다.
