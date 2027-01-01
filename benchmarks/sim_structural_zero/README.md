# Simulation Suite: Structural-Zero Leakage, Low Depth, and Global Null

This benchmark evaluates read-allocation and differential-abundance methods on identical synthetic per-read `.cfr.tsv` data:

1. **Structural-zero leakage and DA calls** (`sz_nonzero_table_rate`, `sz_call_rate`): How often does an allocation produce counts in a truly absent group, and how often does the method call DA for these taxa?
2. **Unchanged-sister false signal rate (`unchanged_sister_bh_fpr`, `sister_direction_error`)**: How often do constant-abundance sisters sharing reads with changing or structural-zero sisters pick up false differential signals?
3. **True-change power, bias, RMSE, and 95% CI coverage (`power`, `changed_bias`, `changed_rmse`, `changed_cov_centered`, `changed_cov_raw`, `fmi`, `df`)**: Does multiple imputation / guarding sacrifice genuine power or miscalibrate intervals at low depth (`5,000`, `20,000`, `200,000`)?

## Files

| File | Purpose |
|---|---|
| `sim_generator.py` | Parameterized synthetic `.cfr.tsv`, taxonomy (`nodes.dmp`, `names.dmp`), `meta.tsv`, `reports.tsv`, and `truth.tsv` generator across `sz_leakage`, `low_depth`, and `global_null` regimes |
| `run_sim.py` | Executes `lca`, `even_split`, `bracken_style`, `em_expected`, `em_mi`, and `robustness_guarded` (plus MI sensitivity sweeps over `M` and Dirichlet prior) |
| `evaluate_sim.py` | Aggregates species-, dataset-, regime-, ambiguity-, and sensitivity-level metrics with Monte Carlo SEs and Wilson intervals |
| `plot_sim.py` | Generates summary figures (`fig1_sz_leakage_vs_ambiguity`, `fig2_fdr_fpr_vs_power_depth`, `fig3_ci_coverage_and_bias`, `fig4_mi_sensitivity`) in PNG and PDF |
| `submit_full_sim.sbatch` | Slurm array script (100 replicates × depths × priors) |

## Simulation Regimes

Each synthetic dataset simulates 5 genera × 10 species (50 species total; 6 `control` vs 6 `treated` samples by default). Each genus contains:
- A **crossing quartet** (`j=0..3`): overlapping 2- and 3-way equivalence classes so zero-count members are non-dominated in SQUAREM EM.
- **Two laminar pairs** (`j=4..5` equal ambiguity; `j=6..7` unequal in `low_depth`): closed-form Dirichlet-tree posterior in EM.
- **Two unique-only species** (`j=8..9`): zero ambiguous reads.

1. **`sz_leakage`**: `j=0` (crossing) and `j=4` (laminar) are truly present in `control` and **truly 0 in `treated`**, sharing 10%–70% ambiguous reads across the 5 genera (`0.10, 0.25, 0.40, 0.55, 0.70`) with both changing (`±ln 4`) and unchanged sisters in `treated`.
2. **`low_depth`**: All 50 species present in both groups across depths `5,000 / 20,000 / 200,000` × ambiguity `0.30 / 0.50 / 0.75` with balanced up/down true changes (`12` changed, `30` unchanged sisters, `8` unique unchanged).
3. **`global_null`**: All 50 species have `true_lfc = 0`, combining normal-abundance taxa (genera 0–2), sparse low-abundance taxa paired with abundant sisters (genus 3), and absent-in-both taxa sharing reads with present sisters (genus 4).

## Methods Compared

- **`lca`**: `taxa-table --assign lca` → `da --struc-zero`
- **`even_split`**: Centrifuger-quant-style equal split across accepted species candidates (half-up integer rounding) → `da --struc-zero`
- **`bracken_style`**: Bayesian re-estimation of ambiguous reads using per-sample unique-read priors + smoothing (`prior=0.5`, total-preserving integers) → `da --struc-zero`
- **`em_expected`**: `taxa-table --assign em` → `da --struc-zero` (expected-count primary fit)
- **`em_mi`**: `taxa-table --assign em --imputations M` → `da --struc-zero --imputations` (Rubin's rules + Barnard–Rubin df)
- **`robustness_guarded`**: `taxa-uncertainty` → `da-robustness --taxa-uncertainty ... --struc-zero` (3-method concordance across ANCOM-BC2, ALDEx2, LinDA + bootstrap/realization stability + `unique_zero_in_group` guard). Evaluation also reports `robustness_concordant_unguarded` (`n_methods_significant >= 2`, same direction) from the same output to isolate the guard's effect.

## Evaluation denominators

- `alt_fdr` averages each dataset's fraction of DA calls on null taxa (zero when there are no calls). Equal-abundance present taxa and taxa absent from both groups are null. A taxon present in one group only has a true group difference. Its DA call contributes only to the denominator. `present_null_fdr` restricts the numerator to the present nulls. Effect bias and CI coverage are assessed only for finite effects on taxa present in both groups.
- `sz_call_rate` counts calls among taxa with a truly absent group. `sz_share_of_calls` is the fraction of all calls belonging to those taxa. The historical columns `sz_false_call_rate` and `sz_fdr` are aliases for these two descriptive measures.
- `sz_nonzero_table_rate` is the fraction of assessed structural-zero taxa with a positive count in any truly absent group. For MI, a feature meets this criterion if **any assessed fit** leaks. Per species, `sz_frac_fits_absent` is the fraction of assessed fits where **all truly absent groups** stayed zero. `sz_flagged_rate` measures the feature-level ANCOM-BC2 flag in any group (any assessed fit for MI), separately from leakage. Missing structural evidence is NA and omitted from these denominators. `n_sz_table_assessed` and `n_sz_flags_assessed` report their sizes. Missing tests contribute no discoveries to the unconditional call and power rates. Monte Carlo standard errors require at least two contributing datasets.
- Primary outputs are selected from the methods recorded in `run.json`, including the expected-count fit generated with a primary MI analysis. Older records without a method list use the available fit files.

## Local Example Run

```bash
E=/path/to/micromamba/envs
export PYTHONPATH=src
export PATH="$E/unclassified_meta/bin:$PATH"
export UNCLASSIFIED_META_RSCRIPT="$E/unclassified_meta_r/bin/Rscript"

python benchmarks/sim_structural_zero/run_sim.py \
  -o benchmarks/sim_structural_zero/example_output \
  --regimes sz_leakage low_depth \
  --sz-depths 20000 --depths 20000 --ambig-probs 0.50 \
  --rep-start 1 --rep-end 2 \
  --imputations 5 --bootstraps 5 --boot-fits 5 --real-fits 5 \
  --mc-samples 64 --prv-cuts "" --workers 2 --threads 4

python benchmarks/sim_structural_zero/evaluate_sim.py benchmarks/sim_structural_zero/example_output
python benchmarks/sim_structural_zero/plot_sim.py benchmarks/sim_structural_zero/example_output/eval
```

Completed runs record the simulation and analysis settings in `run.json`. Repeating a matching configuration skips the fit. Use a separate output folder or `--overwrite` when changing the design or reusing an older run without recorded settings. Use `--append-sensitivity` to add MI fits to the retained reads with their original seed. Selecting a subset of the standard grid preserves its seeds.

## Full 100-Replicate Slurm Run

```bash
mkdir -p logs
sbatch benchmarks/sim_structural_zero/submit_full_sim.sbatch
```

Once the Slurm array completes:

```bash
python benchmarks/sim_structural_zero/evaluate_sim.py benchmarks/sim_structural_zero/full_output
python benchmarks/sim_structural_zero/plot_sim.py benchmarks/sim_structural_zero/full_output/eval
```

## Testing

```bash
E=/path/to/micromamba/envs
PYTHONPATH=src PATH="$E/unclassified_meta/bin:$PATH" UNCLASSIFIED_META_RSCRIPT="$E/unclassified_meta_r/bin/Rscript" \
  python -m pytest -q tests/test_sim_structural_zero.py
```
