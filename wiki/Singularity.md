[Home](Home.md) · [한국어](ko/Singularity.md) · [Build recipe](../containers/README.md)

## Introduction

The Singularity Image Format (SIF) bundles the 27 commands, Python, R and the three optional Rust helpers in one Linux x86-64 file. It runs on CPUs. A GPU and CUDA are unnecessary.

[Tool roles](Tools.md) · [Automatic downloads and separate databases](How-to-get-references.md) · [Read the output](Outputs-explained.md#sankey)

## Installation

Obtain the SIF and its matching `.sha256` file from your administrator or [build them from source](../containers/README.md). The examples use the [tested application revision](https://github.com/wyim-pgl/unclassified_meta/commit/d68bc27f3f31297554c496d435c9c7264ef99e2b). Substitute the filename of your own build if different.

The image includes fastp, BBDuk, SortMeRNA, STAR, Centrifuger, PenguiN, SPAdes, MEGAHIT, the alignment and counting tools, ANCOM-BC2, ALDEx2, LinDA and MaAsLin 3. Supply reference databases separately. Interactive Sankey diagrams use HTML. The optional Kaleido exporter is outside this build.

## Walk-through example

#### Step 1. Check the image

Start in the directory holding both files.

```bash
image="$PWD/unclassified-meta-d68bc27-linux-x86_64.sif"
sha256sum -c "$image.sha256"
singularity run --cleanenv "$image" --version
singularity exec --cleanenv "$image" cat /opt/unclassified-meta/COMMIT
```

#### Step 2. Create a fresh working directory

Use writable Linux storage. A bind mount makes a host directory visible inside the container. The separate temporary directory accommodates assembly files that can exceed the default isolated `/tmp`.

```bash
work=$(mktemp -d "$PWD/um-example.XXXXXXXX")
mkdir "$work/tmp"
opts=(--cleanenv --containall --bind "$work:/work,$work/tmp:/tmp" --pwd /work)
singularity exec "${opts[@]}" "$image" python /opt/unclassified-meta/tests/make_synthetic.py example
```

#### Step 3. Run the analysis

```bash
singularity run "${opts[@]}" "$image" run --input-dir example/reads --refs example/refs --host testhost=example/host.fa --mode rna --subsample all -t 4 --memory 8 -o results
cat "$work/results/tables/input_summary.tsv"
printf '%s\n' "$work/results/report.html"
```

## Results explained

The unclassified totals are 6,030 pairs for S1, 5,846 pairs for S2 and 5,630 single reads for S3. Open the printed HTML path on the host. [Read the output guide](Outputs-explained.md) for the category and reference tables.

## Advanced topics

Use `singularity run` for the application and `singularity exec` for commands such as Python or R. Keep a separate work directory for each concurrent analysis. For real data, mount inputs read-only and write outputs under `/work`. Use the paths visible inside the container in your sample sheet and YAML file.

```bash
singularity run "${opts[@]}" --bind "$PWD/data:/data:ro,$PWD/refs:/refs:ro" "$image" run --samples /data/samples.tsv --refs /refs --host plant=/data/host.fa --mode dna -t 8 --memory 32 -o study
```

For raw reads, follow the [five-stage guide](Run-guide.md). Templates are available in `/opt/unclassified-meta/configs/domains`. Use a writable copy. The default EM engine is Python. Select `--engine native` consistently when using Rust for EM.

## Real-world examples

[Benchmark results](Benchmarks.md) and [paper figures](Paper-figures.md) describe the study datasets. The three-sample example above checks installation independently of those datasets.
