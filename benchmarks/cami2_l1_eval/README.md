# CAMI II Paired-Sample Quantification Benchmark

This benchmark reproduces the paired-sample CAMI II marine and plant-associated evaluation tables (`Table_S23.tsv` and `Table_S24.tsv`) from SHA-256-verified archived pair balances, truth counts, taxonomic alias mappings, and per-sample L1 abundance errors. The inputs cover samples 0 through 4 of each of two CAMI II communities ([CAMI 2 Challenge Datasets](https://doi.org/10.4126/FRL01-006425521); Meyer et al., *Nature Methods* 19, 429-440, 2022, https://doi.org/10.1038/s41592-022-01431-4).

## Reproduce the Tables

Run from the repository root with Python 3.10 or later (standard library only):

```bash
python -m benchmarks.cami2_l1_eval path/to/output_dir
```

Every input TSV under [input/](input/provenance.json) is verified against its recorded SHA-256 digest before use. The command checks sample totals, rank-specific truth counts, four estimates per sample (`UM_LCA`, `UM_background_em`, `UM_posthoc_em`, `UM_joint_em`), and paired community means, then writes `Table_S23.tsv` and `Table_S24.tsv`.

## Quantities and Taxonomic Mapping Rules

- **`Table_S23.tsv`** counts each input read pair once (`total_pairs` and `unclassified_pairs`). Community shares use five sample rows per community; `pooled` rows in [balance.tsv](input/balance.tsv) are checked as identities and never added onto sample rows. The panel received `582,542.39` of `3,307,081` initially unclassified marine pairs (`17.62%`) and `1,181,230.77` of `13,153,188` initially unclassified plant-associated pairs (`8.98%`) in the species-level joint model, including features without a species name.
- **`Table_S24.tsv`** compares `UM_LCA`, `UM_background_em`, `UM_posthoc_em`, and `UM_joint_em` under a single L1 denominator: the sum of absolute proportion differences across all named taxa at the scored rank, dividing both estimated and true counts by all input pairs in the sample (`input_fragments`). Community means weight all five samples equally, and relative changes use unrounded means (`means.tsv`). Negative changes indicate reduced L1 error.
- **Taxonomic identifier mapping ([aliases.tsv](input/aliases.tsv))**: Contains 14 curated truth ID mappings aligning CAMI II simulated source identifiers to the scoring taxonomy. Former genus identifier `1912503` maps to `0` at genus rank because it now resolves above genus; its `135,076` marine pairs remain in the sample `input_fragments` denominator while leaving `80,333,813` marine pairs assigned to a named genus.
- **Bundled inputs**: [profiles.tsv](input/profiles.tsv) stores the per-sample archived L1 errors; [truth.tsv](input/truth.tsv) stores per-sample rank, identifier, and naming totals; [balance.tsv](input/balance.tsv) stores sample and pooled read-pair totals; [identity.tsv](input/identity.tsv) and [means.tsv](input/means.tsv) provide independent accounting checks.

## Testing

```bash
PYTHONPATH=src:. python -m pytest -q tests/test_cami2_l1_eval.py
```
