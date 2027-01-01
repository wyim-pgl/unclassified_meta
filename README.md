# unclassified-meta

**What did the classifier miss?** `unclassified-meta` assembles unclassified DNA or RNA reads, maps each sample back to the assembled sequences, and keeps species assignments separate from sequence matches.

## The panel identified the right species in 18 of 18 divergent strain cases

Six simulated samples each contained three strains that differed from their references (two bacterial and one viral). Across those **18 strain–sample pairs**, Kraken2 identified the right species 7 times. The assembly panel with Joint EM identified it 18 times. The score tests species identity. [See the seven workflows](wiki/figures/benchmark/input/six_sample_comparison.tsv).

| Six samples, 14 species each | Species recall | Elapsed time |
|---|---:|---:|
| Kraken2 with the mock reference | 51.2% | 1.55 s |
| Simulated k-mer classifier with EM | 44.0% | 12.99 s |
| `unclassified-meta` with assembly and Joint EM | **64.3%** | 46.53 s |

In each sample the combined workflow named **9 species**, recovered **4 more by sequence alone**, and missed one. Precision of the species calls was 100% in this simulation. Times cover all six samples in one 16-thread run. The combined workflow includes assembly and quantification. [Check the counts, errors and timing](wiki/Benchmarks.md#six-synthetic-samples).

**What changed on real reads?** In the [Zymo log mixture](wiki/Benchmarks.md#public-mock-communities), two initial classifiers both left 265,300 pairs unclassified. A broader index assigned 253,567. Assembly added 1,345 taxonomic assignments and recovered sequence for 4,449 more pairs. All ten expected species were already detectable before assembly.

[**Wiki**](https://github.com/wyim-pgl/unclassified_meta/wiki) · [Install](wiki/How-to-install.md) · [Get references](wiki/How-to-get-references.md) · [All 27 commands](wiki/Run-guide.md) · [Read the outputs](wiki/Outputs-explained.md) · [Benchmarks](wiki/Benchmarks.md) · [Singularity](wiki/Singularity.md) · [Figures](wiki/Paper-figures.md) · [한국어](wiki/ko/Home.md)

Use `run` with existing read assignments or `full-pipeline` for raw FASTQ. [Which tools do I need?](wiki/Tools.md) · [How does Joint EM work?](wiki/Read-assignment.md)

**Does the result hold across statistical methods?** In [40 samples from a public gut study](wiki/IBD40.md), 47 Joint EM features met the adjusted P value cutoff after multiple imputation. None met the high-confidence criteria across methods.

## Try three samples

Use [micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html) and Git on Linux or WSL2. The example generates its own reads and references.

```bash
git clone https://github.com/wyim-pgl/unclassified_meta.git
cd unclassified_meta
eval "$(micromamba shell hook -s bash)"
micromamba create -y -f environment.yml
micromamba activate unclassified_meta
python -m pip install -e .
python tests/make_synthetic.py example
unclassified-meta run --input-dir example/reads --refs example/refs \
  --host testhost=example/host.fa --mode rna --subsample all -t 4 --memory 8 -o example_out
```

Open `example_out/report.html` for the [workflow DAG and interactive Sankey diagrams](wiki/Outputs-explained.md#sankey). In `example_out/tables/input_summary.tsv`, expect 6,030, 5,846 and 5,630 unclassified fragments for S1–S3.

[![Where the example fragments went](wiki/figures/example_sankey/example_sankey.png)](wiki/Quick-start.md)

For your own data, follow the [five-stage workflow](wiki/Run-guide.md) or the [standalone examples](wiki/Workflows.md). Raw-read processing and [differential abundance](wiki/Differential-abundance.md) require additional packages.

[Command reference](wiki/Reference.md) · [Tools and credits](wiki/Reference.md#14-tools-and-citations) · [MIT license](LICENSE)
