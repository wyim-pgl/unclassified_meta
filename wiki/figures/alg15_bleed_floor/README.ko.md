# 다른 library에서 넘어온 read: bleed floor

**그림 설명.** library(sequencing 한 번에 올린 sample 하나) 네 개(H1, H2 healthy; D1, D2 diseased)와 taxon(분류군)
세 개로 된 예제 lane(같이 sequencing된 library 묶음)에 `bleed-floor`를 적용한다.
(a) count table과 칸마다의 `pooled_other`: 같은 lane의 다른 library에 있는 그 taxon의 read 수다.
(b) 노출된 marker(누출률을 재는 데 쓰는 read가 많은 taxon)마다의 implied rate, library별 누출률(그 값들의 0.10
quantile(분위수)), 기대 누출 lambda = rate x pooled_other, 그리고 floor max(k x lambda, lambda의 Poisson 0.999
quantile)를 보인다. 이 floor가 bleed floor(다른 library에서 넘어온 read로 설명되는 상한)다.
(c) 칸마다의 flag(판정 표시), floor에 견준 관측 count, read가 모두 floor 아래인 group(`bleed_only_zero`)을 보인다.
count는 하나도 바뀌지 않는다. ANCOM-BC2의 structural zero(한 group의 모든 sample에서 0인 경우) 규칙은 그 group에서
여전히 존재한다고 본다.

## 단계

1. 입력(panel a, 위): `taxa-table` 또는 `panel-quant`의 봉인된 `counts.tsv`, `--group`이 있는 metadata, 그리고
   선택으로 `--lane`(기본: 모든 sample이 한 lane). 예제 table은 `input/counts.tsv`다.
2. `pooled_other[s,t]`(panel a, 둘째 table): s의 lane에 있는 다른 library에서 taxon t를 더한 값이다.
3. marker와 노출(panel a, 주석): lane마다 read가 가장 많은 `--markers`(50)개 taxon을 고르며, 각각 read가
   `--min-marker-reads`(100000) 이상이어야 한다. library s에서 그 marker의 `pooled_other`가 `--min-marker-reads`
   이상이면 marker가 노출된 것이다. 예제에서 각 virus는 자기가 사는 library에서는 노출되지 않는다(panel b의 줄표).
4. library별 rate(panel b, 첫째 table): 노출된 marker마다 r = (count + 0.5) / pooled_other를 구하며 count 0도
   넣는다. `rate[s]`는 이 값들의 `--quantile`(0.10, 선형 보간)이다. library에는 노출된 marker가 `--min-markers`(3)개
   있어야 하고 rate가 `--max-rate`(0.05) 이하여야 한다. 아니면 `unassessed`다.
   예제에는 taxon이 세 개뿐이라 `--min-markers 2`로 돌렸다. 이 점은 slide에 적혀 있다.
5. 기대 누출(panel b, 둘째 table): lambda[s,t] = rate[s] x pooled_other[s,t].
6. floor(panel b, 셋째 table): max(`--k`(3) x lambda, `--poisson-level`(0.999)에서의 lambda의 Poisson quantile).
   `pooled_other`가 0인 곳은 0이다. lambda가 작은 곳에서는 quantile이 값을 정한다(table 아래에 이름을 적은 세 칸).
7. 칸별 flag(panel c, table과 plot): `zero`(count 0), `below_bleed_floor`(0 < count <= floor),
   `above_bleed_floor`(count > floor), `no_rate`(rate가 없는 library의 0이 아닌 count). plot은 예제의 각 칸을
   floor 곡선에 견주어 보인다. 점선은 k x lambda만 그린 것이다.
8. group별(panel c, 아래): `bleed_by_group.tsv`는 taxon과 group마다 0이 아닌 sample 수와 floor 위의 sample 수를
   센다. `bleed_only_zero`는 read는 있으나 floor 위인 것이 하나도 없는 group을 표시한다.

예제 숫자는 `unclassified_meta.bleed.estimate`, `flags`, `by_group`과 대조했다(rate, floor, flag, group 판정이
같다). script 자체는 package를 import하지 않는다.

## 코드 위치

- `src/unclassified_meta/bleed.py`: `pooled_other`, `lane_markers`, `estimate`(노출, implied rate, quantile,
  `--absent-markers`), `poisson_quantile`, `poisson_sf`, `floors`, `flags`, `by_group`, `run`, `load`
- `src/unclassified_meta/manifest.py`: `sealed_bytes`(봉인된 입력은 각각 한 번 읽어 sha256과 대조한다)
- `src/unclassified_meta/cli.py`: `bleed-floor`의 옵션과 기본값
- `src/unclassified_meta/detection.py`: `load_bleed`, `_floors`(`detection --bleed-floor`)
- README.md, "Reads leaked from other libraries: `bleed-floor`"

## 한계

- 예제는 `--min-markers 2`를 쓴다. 기본값 3이면 library H1, H2, D1은 `unassessed`가 된다. 실제 실행은 marker를
  최대 50개 쓰므로 0.10 quantile이 marker 하나에 훨씬 덜 민감하다.
- 그리지 않은 것: 여러 lane, `--absent-markers`(없다고 알려진 쌍에서 rate = sum(count) / sum(pooled_other);
  글 한 줄뿐), 폴더에 `unique_counts.tsv`가 있을 때 거기서 가져오는 rate count(없으면 1 미만의 count를 0으로 둔
  것), `tail_p`, `bleed_markers.tsv`, `no_rate`와 `zero` flag(글로만), library에 rate가 없을 때 비어 있는
  `structural_zero_bleed_aware`.
- 이 model은 library 하나의 누출률이 모든 taxon에 같고, 노출된 marker 가운데 적어도 `--quantile`만큼의 비율은
  그 library에 없다고 가정한다.
