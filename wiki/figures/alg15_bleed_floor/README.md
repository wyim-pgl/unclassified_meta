# Reads leaked from other libraries: the bleed floor

![slide](alg15_bleed_floor.png)

**Caption.** `bleed-floor` on a toy lane of four libraries (H1, H2 healthy; D1, D2 diseased) and three taxa.
(a) The count table and, for every cell, `pooled_other`: the reads of the taxon in the other libraries of the lane.
(b) The implied rate of each exposed marker, the leak rate of each library (the 0.10 quantile of those rates), the
expected leak lambda = rate x pooled_other and the floor max(k x lambda, Poisson 0.999 quantile of lambda).
(c) The flag of every cell, the observed counts against the floor, and the groups whose reads are all below the
floor (`bleed_only_zero`). No count is changed; ANCOM-BC2's structural-zero rule still sees presence in those groups.

## Steps

1. Input (panel a, top): a sealed `counts.tsv` of `taxa-table` or `panel-quant`, the metadata with `--group`, and
   optionally `--lane` (default: every sample on one lane). The toy table is `input/counts.tsv`.
2. `pooled_other[s,t]` (panel a, second table): the sum of taxon t over the other libraries of the lane of s.
3. Markers and exposure (panel a, notes): per lane, the `--markers` (50) taxa with the most reads, each with at
   least `--min-marker-reads` (100000). A marker is exposed in library s when its `pooled_other` there is at least
   `--min-marker-reads`. In the toy each virus is not exposed in the library where it lives (dash in panel b).
4. Rate per library (panel b, first table): r = (count + 0.5) / pooled_other for each exposed marker, zero counts
   included; `rate[s]` is the `--quantile` (0.10, linear interpolation) of these values. A library needs
   `--min-markers` (3) exposed markers and a rate of at most `--max-rate` (0.05), else it is `unassessed`.
   The toy has only three taxa, so it is run with `--min-markers 2`; this is written on the slide.
5. Expected leak (panel b, second table): lambda[s,t] = rate[s] x pooled_other[s,t].
6. Floor (panel b, third table): max(`--k` (3) x lambda, Poisson quantile of lambda at `--poisson-level` (0.999));
   0 where `pooled_other` is 0. The quantile decides where lambda is small (the three cells named under the table).
7. Flag per cell (panel c, table and plot): `zero` (count 0), `below_bleed_floor` (0 < count <= floor),
   `above_bleed_floor` (count > floor), `no_rate` (nonzero count in a library without a rate). The plot shows each
   toy cell against the floor curve; the dashed line is k x lambda alone.
8. Per group (panel c, bottom): `bleed_by_group.tsv` counts nonzero samples and samples above the floor per taxon and
   group. `bleed_only_zero` marks a group with reads but none above the floor.

The toy numbers were checked against `unclassified_meta.bleed.estimate`, `flags` and `by_group` (same rates, floors,
flags and group calls). The script itself does not import the package.

## Where in the code

- `src/unclassified_meta/bleed.py`: `pooled_other`, `lane_markers`, `estimate` (exposure, implied rates, quantile,
  `--absent-markers`), `poisson_quantile`, `poisson_sf`, `floors`, `flags`, `by_group`, `run`, `load`
- `src/unclassified_meta/manifest.py`: `sealed_bytes` (each sealed input is read once and checked against its sha256)
- `src/unclassified_meta/cli.py`: the `bleed-floor` options and defaults
- `src/unclassified_meta/detection.py`: `load_bleed`, `_floors` (`detection --bleed-floor`)
- README.md, "Reads leaked from other libraries: `bleed-floor`"

## Limits

- The toy uses `--min-markers 2`; with the default 3 the libraries H1, H2 and D1 would be `unassessed`. A real run
  rests on up to 50 markers, where the 0.10 quantile is far less sensitive to one marker.
- Not drawn: several lanes, `--absent-markers` (rate = sum(count) / sum(pooled_other) over known-absent pairs; one
  line of text only), the rate counts taken from `unique_counts.tsv` when the folder has one (else counts below 1
  set to 0), `tail_p`, `bleed_markers.tsv`, the `no_rate` and `zero` flags (text only), the empty
  `structural_zero_bleed_aware` when a library has no rate.
- The model assumes one leak rate per library for every taxon and that at least a share `--quantile` of the exposed
  markers is absent from the library.
