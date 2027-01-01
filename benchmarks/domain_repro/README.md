# 4-Domain Reproducibility Benchmark Suite

This directory provides clean third-party reproducibility tools and dataset specifications across four biological domains (`human`, `animal`, `plant`, `environment`).

## Contents

| File | Purpose |
| :--- | :--- |
| [public_datasets.tsv](public_datasets.tsv) | Curated public benchmark registry covering all 4 domains (`human`, `animal`, `plant` RNA-seq, `environment` soil/marine/ZymoBIOMICS D6300 mock) with host specs and metadata schemas |
| `../../configs/domains/{plant,human,animal,environment}.yaml` | Production `full-pipeline` YAML templates valid under `full_pipeline.load_full_config()` |
| [run_domain_repro.sh](run_domain_repro.sh) | Reproducible runner executing `unclassified-meta full-pipeline` + `repro_audit.py` + paired EasyMetagenome DNA comparison guidance |
| [repro_audit.py](repro_audit.py) | Clean third-party reproducibility auditor verifying `MANIFEST.json` / `provenance.json` seals, `config.full.used.yaml`, software/`sessionInfo` versions, `reconciliation.tsv`, and wording compliance |
| [paired_marker_eval.py](paired_marker_eval.py) | Paired shotgun vs 16S/ITS2 auditor freezing shotgun baseline & assembly-recovered candidates prior to marker inspection, enforcing kingdom scope and genus-level resolution rules |
| [unhit_and_merge_audit.py](unhit_and_merge_audit.py) | Three-command empirical auditor: `unhit-census` (unhit contig/ORF census using `reads_used` pool denominator), `panel-split-audit` (background vs panel duplicate-organism & `--min-cover` chimera sensitivity), and `mi-dof-audit` (Barnard-Rubin `dof` & `FMI` diagnostic) |

For paired marker tables, pass `--marker-unit count`, `proportion`, or `percent` when the units are known. In auto mode a long table can declare its units with a `count`, `reads`, `proportion`, or `percent` column. For unlabeled values, auto mode recognizes fractional profiles summing to 1 or 100 across each nonempty sample and integer counts with a sample total over 100. Other profiles require an explicit unit. A grouped genus such as `g__Escherichia-Shigella` contributes one observation to the marker total and leaves candidates from either genus unresolved at species rank.

## Clean Third-Party Reproducibility Protocol

1. **Pin code and environments from a clean checkout**:
   ```bash
   git clone https://github.com/wyim-pgl/unclassified_meta.git
   cd unclassified_meta
   # Checkout the release tag or commit recorded in the study
   git checkout <pinned_tag_or_commit>

   # Python + R environments (environment.yml and environment-r.yml)
   E=/path/to/micromamba/envs
   export PYTHONPATH=src
   export PATH="$E/unclassified_meta/bin:$PATH"
   export UNCLASSIFIED_META_RSCRIPT="$E/unclassified_meta_r/bin/Rscript"
   ```

2. **Pin reference snapshots (`download-refs` / `seal-refs` + Centrifuger DB)**:
   - Record exact RefSeq/SILVA/UniProt release tags with `unclassified-meta seal-refs <refs_dir> --version refseq_viral=...` (or use `download-refs`, which seals `MANIFEST.json` per reference folder).
   - Keep one fixed Centrifuger core index (`--core-centrifuger-db`) together with its exact `nodes.dmp` / `names.dmp` snapshot.
   - Supply domain host indices:
     - **Human** (`human`): T2T-CHM13v2.0 (`GCF_009914755.1`), `drop_lineage: Metazoa`
     - **Animal** (`animal`): host reference (e.g., GRCm39 / Sscrofa11.1), `drop_lineage: Metazoa`
     - **Plant** (`plant`): host genome + plant rRNA (`SILVA`), `drop_lineage: "Viridiplantae,Metazoa"`
     - **Environment** (`environment`): host-free (`--no-host-decoy` automatic), `drop_lineage: ""`

3. **Prepare sample sheet & metadata matching `public_datasets.tsv`**:
   - Sample sheet (`samples.tsv`): `sample`, `r1`, `r2` (or omit `r2` for single-end).
   - Metadata (`metadata.tsv`): `sample`, `<group>` (e.g., `condition`, `diagnosis`, `diet`, `distribution`), optional biological unit (`--unit` e.g., `plant`, `subject_id`, `mouse_id`), covariates, and optional sequencing `--lane`.

4. **Dry-run or execute `run_domain_repro.sh`**:
   ```bash
   bash benchmarks/domain_repro/run_domain_repro.sh \
     --domain environment --mode dna \
     --samples env_samples.tsv --metadata env_metadata.tsv \
     --group distribution --reference-level even --unit library_id \
     --core-db /db/cfr_core_nt --nodes /db/tax/nodes.dmp --names /db/tax/names.dmp \
     --outdir results_zymo --dry-run
   ```

5. **Audit reproducibility of any completed `full-pipeline` or stage output**:
   ```bash
   python3 benchmarks/domain_repro/repro_audit.py results_zymo -o results_zymo/repro_audit
   ```
   `repro_audit.py` exits `0` only if all discovered `MANIFEST.json` / `provenance.json` checksum seals verify, `config.full.used.yaml` and `session_info.txt` / software versions pass inspection, all `reconciliation.tsv` rows (`unclassified` scope) reconcile (`status == ok`), and wording rules hold (rejects forbidden `"validated by"` phrasing and requires `"Robust across ... complementary differential abundance frameworks"` for `da-robustness` outputs).

The TSV and Markdown report are sealed together in `reproducibility_audit.manifest.json`; the original pipeline manifest is preserved.

## Paired EasyMetagenome Head-to-Head Comparison (DNA Benchmarks)

The domain runner prints the comparison guide. Requesting automatic execution with `--run-easymetagenome` returns an error before running either workflow.

For DNA shotgun benchmarks marked `easymetagenome_comparable=true` in [public_datasets.tsv](public_datasets.tsv), run [EasyMetagenome](https://github.com/YongxinLiu/EasyMetagenome) (Bai et al., 2025, *iMeta*) on the identical sample sheet, host genome, and metadata:
- Stage 1 QC/Host: `KneadData` (`Trimmomatic` + `Bowtie2`) vs `unclassified-meta preprocess` (`fastp` + `Bowtie2 --local`)
- Stage 2 Profiling: `Kraken2 + Bracken` / `MetaPhlAn 4` vs `unclassified-meta classify-reads` (`Centrifuger`) + `taxa-table --assign em`
- Stage 3 Assembly: whole-read `MEGAHIT` vs unclassified-read `PenguiN` (or `MEGAHIT`) + decoy-competitive Bowtie2 `panel-build` / `panel-quant`
- Stage 5 DA: standard R DA vs `bleed-floor` + `detection` + structural-zero-aware ANCOM-BC2/LinDA/ALDEx2 (`da-robustness`)
