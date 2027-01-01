[한국어](ko/Home.md) · [Project](https://github.com/wyim-pgl/unclassified_meta)

**What can you learn from unclassified reads?** In a six-sample simulation, `unclassified-meta` named 9 of 14 species per sample and recovered sequence from 4 more. [Compare the results and runtime with other tools](Benchmarks.md).

## Applications

| I want to… | Start here |
|---|---|
| Try three small samples | [Install](How-to-install.md) or use [Singularity](Singularity.md), then [run the example](Quick-start.md). |
| Analyze my own reads | [Choose tools](Tools.md), [download references](How-to-get-references.md) and [prepare input](How-to-prepare-input.md). |
| Find my results | [Follow the workflow DAG](Outputs-explained.md#dag) or [trace a Sankey band](Outputs-explained.md#sankey). |
| Understand shared reads | [Compare LCA, EM, posthoc and Joint EM with 30 fragments](Read-assignment.md). |
| Compare groups | [Why use three statistical methods?](Differential-abundance.md#why-three-methods) |

## Case studies

- [A 40-sample gut study](IBD40.md) shows why 47 candidates and zero high-confidence results can coexist.

- [Two Zymo mixtures](Benchmarks.md#public-mock-communities) show what a larger reference and assembly each recover.
- [Cactus RNA sequencing](Real-world-examples.md) follows 600,000 read pairs through the workflow.
- [Main figures](Paper-figures.md), [supplementary figures](Supplementary-figures.md) and [illustrated algorithms](Algorithms.md) explain individual analyses.

## FAQ

**Where should I start?** For raw FASTQ use the [five-stage pipeline](Run-guide.md). With per-read calls, start at [`run`](Quick-start.md). With a summary report, see [standalone workflows](Workflows.md).

**How do I check an unexpected result?** Start with the [output guide](Outputs-explained.md), then see [troubleshooting](Troubleshooting-FAQ.md) or the [command reference](Reference.md).
