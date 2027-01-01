# Real-world examples

## Cactus RNA-seq: the unclassified reads are plant viruses

**Data.** RNA-seq of cactus pads (*Opuntia cochenillifera*), three samples. Only the read pairs that did not align to the cactus genome were used, 200,000 pairs per sample.

**Step 1. Kraken2.** Kraken2 2.1.3 with the Standard-8 database classified only 0.5-1.3 % of these read pairs.

**Step 2. `unclassified-meta`.** The rest went through the pipeline in RNA mode, with the cactus genome as host and the references from `download-refs`:

```console
unclassified-meta run --input-dir reads --refs refs --host cactus=cactus_genome.fa \
    --mode rna -t 16 --memory 24 --subsample all -o results
```

**Result.**

| Group | Share of the unclassified read pairs |
|---|---|
| Virus | 93.7-96.7 % |
| Host genome | 0.1-0.5 % |
| Plant protein | 0.2-1.0 % |
| Not assembled | 2.8-4.3 % |

Two viruses carry almost all viral reads:

Shares use all unclassified pairs as the denominator.

| Reference | Share | Identity |
|---|---|---|
| *Potexvirus* sp. (NC_040842.1) | 89.6 % | 80.7 % |
| Cactus carlavirus 1 | 5.8 % | 89.0 % |

At 80.7 % identity the potexvirus is a relative of the reference, not the same virus. Read classifiers that rely on exact k-mer matches find few matches in sequences this divergent; assembly followed by BLASTN and DIAMOND tolerates the differences.

The whole run took 2 min 53 s with a peak memory of 6.0 GB.

Of the 600,000 input pairs, 594,697 entered assembly. The two closest references account for 532,787 and 34,399 of these pairs. Each pair is counted once, including pairs for which only mate 2 aligned.

![bar chart, cactus RNA-seq](figures/cactus_rnaseq_read_categories/cactus_rnaseq_read_categories.png)

![Sankey diagram, cactus RNA-seq](figures/cactus_rnaseq_sankey/cactus_rnaseq_sankey.png)

**What to take from it.** A large unclassified fraction in plant RNA-seq is not necessarily unknown life or contamination. Here it was two viruses that infect the plant, divergent enough from the database to escape read classification.

## Your example here

If you use `unclassified-meta` on your data and can share the outcome, open an issue at <https://github.com/wyim-pgl/unclassified_meta/issues>.
