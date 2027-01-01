# How to install

**For the example, install only the base environment.** Raw RNA typically goes through fastp, BBDuk, SortMeRNA and STAR. Raw DNA uses fastp and Bowtie 2. `centrifuger` assigns reads at stage 2. `penguin` assembles DNA at stage 3. [What each tool does and when to skip it](Tools.md) · [Automatic reference download](How-to-get-references.md)

If you have a SIF, start with the [Singularity guide](Singularity.md).

You need a Linux computer or a cluster login with internet access, about 10 GB of free disk for the software and the references, and 16 GB of memory or more. Install the command in the Python environment. Differential abundance needs a second, separate R environment (below).

## Step 1. Install micromamba

Skip this step if `micromamba --version` already prints a version.

For a new x86-64 Ubuntu or Debian machine, run the following in Bash. On a cluster, use site installations if available.

```bash
sudo apt-get update
sudo apt-get install -y git curl bzip2 ca-certificates wget
mkdir -p "$HOME/.local/bin"
curl -fsSL https://micro.mamba.pm/api/micromamba/linux-64/latest \
  | tar -xj -C "$HOME/.local" bin/micromamba
export PATH="$HOME/.local/bin:$PATH"
micromamba --version
```

On WSL2 keep the environment and cache on the Linux filesystem. For a new root, set `export MAMBA_ROOT_PREFIX="$HOME/micromamba"` before the shell hook and in later sessions.

## Step 2. Get the code

```console
git clone https://github.com/wyim-pgl/unclassified_meta.git
cd unclassified_meta
git rev-parse --short HEAD
```

## Step 3. Create the environment

```console
eval "$(micromamba shell hook -s bash)"
micromamba create -y -f environment.yml
micromamba activate unclassified_meta
```

This takes 5-20 minutes. `environment.yml` installs the core programs. Centrifuger and the raw-read tools are listed separately below.

* SPAdes 4.0.0 (rnaSPAdes, metaSPAdes), PenguiN (package `plass`), MEGAHIT 1.2.9<br>
  assembly
* BLAST+ 2.16.0<br>
  rRNA, organelle, virus genome and viroid checks
* DIAMOND 2.1.10<br>
  virus protein and plant protein checks
* minimap2 2.28<br>
  host genome check
* Bowtie 2 2.5.4, samtools 1.21<br>
  aligning the reads back to the contigs, and to a panel
* seqtk 1.4, seqkit 2.9.0<br>
  sampling reads for assembly and retrieving sequences for the panel
* Kraken2 2.1.3<br>
  optional check of the contigs
* Python 3.11 with pandas, numpy, matplotlib, plotly, pyyaml, pytest<br>
  tables, figures, report, tests

If PenguiN stops with `Kmer matching step died` on Linux x86-64, follow the [upstream binary instructions](Troubleshooting-FAQ.md#penguin).

## Step 4. Install the command

```console
python -m pip install -e .
unclassified-meta --version
```

The last command prints `0.1.0`.

## Step 5. Test the installation

```console
python -m pytest -q -rs tests/test_e2e.py
```

This builds a small artificial data set and runs the whole of `run` on it in RNA and DNA mode. It needs no downloads and takes about one minute; all 6 tests should pass. `python -m pytest -q` without a file name runs the complete test suite, which takes about 35-40 minutes; tests that need the R environment, the Rust helpers or an optional program are skipped when that part is not installed.

## Using the environment in a cluster job

Activate the environment inside the job script:

```console
eval "$(micromamba shell hook --shell bash)"
micromamba activate unclassified_meta
```

or put the environment's `bin` folder first in `PATH`:

```console
export PATH=/path/to/envs/unclassified_meta/bin:$PATH
```

## Optional: the R environment for differential abundance

`da` and `da-robustness` run R packages, which live in their own environment, `unclassified_meta_r`:

```console
micromamba create -y -f environment-r.yml
```

`environment-r.yml` installs R 4.5, ANCOM-BC2 (`ANCOMBC` 2.14.0), ALDEx2 1.42.0 and MicrobiomeStat 1.4 (LinDA). The two commands find its `Rscript` through `--rscript` or the variable `UNCLASSIFIED_META_RSCRIPT`:

```console
export UNCLASSIFIED_META_RSCRIPT=$(micromamba run -n unclassified_meta_r which Rscript)
```

MaAsLin 3, the optional fourth method of `da-robustness`, goes into the same environment. `environment-r.yml` installs its dependencies and MaAsLin 3 1.5.8 itself is installed from the pinned upstream commit. Run this from the repository folder:

```console
m3_src=$(mktemp -d)
curl -fL -o "$m3_src/maaslin3.tar.gz" \
  https://codeload.github.com/biobakery/maaslin3/tar.gz/d5f36fbc0a6a77001f0736ae389618fba07b1e1f
(cd "$m3_src" && echo '9bc2a8fe4964ef4e5cf834045f1c1784c8f6c53e5db09a279b882b21632b2b0f  maaslin3.tar.gz' | sha256sum -c -) && \
  micromamba run -n unclassified_meta_r R CMD INSTALL "$m3_src/maaslin3.tar.gz"
micromamba run -n unclassified_meta_r Rscript -e 'cat(as.character(packageVersion("maaslin3")), "\n")'   # 1.5.8
```

If micromamba cannot find the environment by name, use its path: `micromamba run -p <env path> ...`. Creating `unclassified_meta_r` again from `environment-r.yml` removes MaAsLin 3; run the block again.

## Optional: programs for stages 1 and 2

`preprocess`, `classify-reads`, `panel-taxonomy --centrifuger-db` and `full-pipeline` call programs that `environment.yml` lists only as comments: fastp, BBDuk (package `bbmap`), SortMeRNA, STAR and Centrifuger. They are looked for only when one of those commands runs. Install the ones you need into the environment, for example:

```console
micromamba install -n unclassified_meta -c conda-forge -c bioconda fastp bbmap \
  bioconda::sortmerna=4.3.6=h9ee0642_0 star=2.7.11b centrifuger=1.2.0
command -v fastp bbduk.sh sortmerna STAR centrifuger penguin
```

`command -v` checks paths only. `bbduk.sh` screens for rRNA, `sortmerna` checks the remaining RNA against rRNA again, and `STAR` removes RNA aligning to the host. `centrifuger` classifies the cleaned reads. The base package `plass` already provides the DNA assembler `penguin`.

## Optional: Rust helpers

Three small programs in `native/` (`um-fragments`, `um-paf`, `um-em`; Rust 1.86) do the slowest loops. Python is the default EM engine. Keep one engine throughout the analysis because the random draws differ.

```console
cargo build --release --locked --manifest-path native/Cargo.toml
cargo test --release --locked --manifest-path native/Cargo.toml
```

The helpers are looked for in `$UNCLASSIFIED_META_NATIVE_DIR`, then in `native/target/release`, then on `PATH`; `UNCLASSIFIED_META_NATIVE=0` turns them off. `um-em` is used only with `--engine native`. See [Rust helpers and benchmarks](Algorithms-7-Native-helpers-and-benchmarks.md).

## Optional: static Sankey images

The Sankey diagrams are written as interactive HTML. To get a PNG next to each HTML file as well, install one more package into the environment:

```console
python -m pip install kaleido==0.2.1
```

Without it the run prints a note and writes only the HTML.

## If something fails

* **`micromamba create` cannot solve the environment.** The versions in `environment.yml` are pinned and were chosen to run on old clusters too (glibc 2.17, CentOS 7). If the solver fails on your system, remove the version pin of the package it names and try again.
* **`required tool(s) not on PATH`.** The environment is not active, or the message names one of the optional programs above. Run `micromamba activate unclassified_meta`, or install the program.
* **`unclassified-meta: command not found`.** Step 4 was skipped, or it was run in another environment.

Next: [How to get the references](How-to-get-references.md).
