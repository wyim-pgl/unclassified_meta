# How to get the references

[한국어](ko/How-to-get-references.md) · [Which programs use them?](Tools.md) · [Prepare input](How-to-prepare-input.md)

## Automatic download

**Run `download-refs` once before working with your own samples.** It downloads the default reference sets, builds search indexes and records versions. `run` and `full-pipeline` read the prepared files. They do not fetch missing databases. The [three-sample example](Quick-start.md) creates its own references.

1. **Preview the transfer** on an internet-connected machine. This optional check contacts the servers without downloading sequence files. A `?` means that a server did not report the size.

```bash
unclassified-meta download-refs --outdir refs --dry-run
```

2. **Download and index** in a writable folder. The 8 is the thread count. Allow about 1.8 GB of temporary space for the default bundle based on the [measured release](#links-and-sizes). Repeat the command with the same folder after an interruption.

```bash
unclassified-meta download-refs --outdir refs --threads 8
cat refs/REFS_VERSION.tsv
```

3. **Point the analysis at that folder.** Pass `--refs refs` to `run`. For `full-pipeline` set `assemble.references.refs_dir` to the path of `refs` in your YAML. Replace the example host name and path in the [run command](How-to-run-and-choose-options.md#the-basic-command). On a cluster, download on a machine with network access, then copy the entire folder, including manifests, to storage visible to the job.

### What is included?

- **RefSeq viral genomes and proteins** · Default `viral/`<br>
  BLASTN and DIAMOND search contigs.

- **SILVA and Rfam rRNA** · Default `rrna/`<br>
  RNA preprocessing and contig checks use the domain-appropriate set.

- **Swiss-Prot plant proteins** · Default `protein/`<br>
  DIAMOND checks plant protein similarity.

- **Human genome or organelles** · Optional `--only human` or `--only organelle`<br>
  Separate host and organelle checks described below.

- **Your host genome** · Supply your own FASTA<br>
  Stage 1 uses `preprocess.host_index`. Stage 3 uses `--host` or `assemble.references.host`.

- **Centrifuger or Kraken2 database** · Supply separately<br>
  Stage 2 needs a Centrifuger prefix with matching taxonomy. Extra contig indexes are optional.

For a host-free `environment` sample the host can be omitted. Standalone `run` with a working Centrifuger or Kraken2 contig index can omit the three default sets. Keep the classifier index distinct from the BLAST and DIAMOND indexes in `refs/`.

### How to check the download

Inspect `refs/download-refs.log` and `refs/REFS_VERSION.tsv`. Each default subfolder has a `MANIFEST.json`. Keep it with its files. If SILVA's published checksum cannot be fetched, the command stops. Retry with network access. The explicit override `--allow-unverified-silva` records those files as unverified.

The default layout is

```
refs/
  viral/refseq_viral.fna            RefSeq viral genomes, with BLAST index
  viral/refseq_viral_protein.dmnd   RefSeq viral proteins, DIAMOND database
  rrna/plant_rrna.fasta             plant rRNA, with BLAST index
  rrna/metazoa_rrna.fasta           animal rRNA (used by --domain human / animal)
  rrna/eukaryote_rrna.fasta         plant + animal rRNA (used by --domain environment)
  protein/sprot_viridiplantae.dmnd  Swiss-Prot plant proteins, DIAMOND database
  REFS_VERSION.tsv                  what was downloaded, from where, when, sizes, sequence counts
```

## Links and sizes

Sizes were measured on 2026-11-17 with RefSeq release 238. RefSeq viral grows with every release, so expect slightly larger numbers.

* [RefSeq viral genomes](https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/)<br>
  `viral.*.1.genomic.fna.gz` · 178 MB · 709 MB (19,641 genomes, with BLAST index)
* RefSeq viral proteins<br>
  `viral.*.protein.faa.gz` · 107 MB · 447 MB (722,823 proteins, with DIAMOND database)
* [SILVA 138.2 SSU](https://www.arb-silva.de/fileadmin/silva_databases/release_138.2/Exports/)<br>
  `SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz` · 201 MB · rRNA together: 71 MB (37,663 sequences)
* SILVA 138.2 LSU<br>
  `SILVA_138.2_LSURef_NR99_tax_silva.fasta.gz` · 71 MB · in the rRNA total
* [Rfam 5.8S rRNA](https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/fasta_files/RF00002.fa.gz)<br>
  `RF00002.fa.gz` · 0.8 MB · in the rRNA total
* Swiss-Prot Viridiplantae · [UniProt REST query](https://rest.uniprot.org/uniprotkb/stream?format=fasta&compressed=true&query=%28reviewed%3Atrue%29%20AND%20%28taxonomy_id%3A33090%29)<br>
  streamed FASTA (42,110 proteins) · 10 MB · 41 MB

**Total: about 0.53 GB to download and 1.3 GB on disk.** About 1.8 GB is used at the peak, while the downloaded `.gz` files still exist. They are deleted after preparation unless you add `--keep-sources`. The whole command took 2 minutes and 0.3 GB of memory on our cluster; with a slow connection allow 5-20 minutes.

The plant rRNA set keeps the SILVA records of green plants (nuclear 18S and 28S), plastids and mitochondria, plus all Rfam 5.8S sequences. The animal set (`metazoa_rrna.fasta`) keeps animals and mitochondria, and the eukaryote set both. `--domain` picks the set: plant for `plant`, animal for `human` and `animal`, eukaryote for `environment`. Bacterial and fungal rRNA is left out of all three, so those contigs stay available for the later checks.

## Optional: a human genome as host

For human samples, or to catch human reads as a decoy, `download-refs` can fetch the T2T-CHM13v2.0 genome, or adopt a human genome FASTA you already have. Either way the file is `refs/human/human_t2t_chm13v2.fna`:

```console
unclassified-meta download-refs --outdir refs --only human
unclassified-meta download-refs --outdir refs --only human --human-fasta /path/human_genome.fa
```

## Optional: organelle genomes

`download-refs --only organelle --taxonomy tax/` fetches the RefSeq mitochondrion and plastid releases, or sorts your own files given with `--organelle-fasta`, by lineage (`tax/` holds `nodes.dmp` and `names.dmp`):

```
refs/organelle/
  host_dietary_organelle.fna        animal and plant organelles (host or food)
  viridiplantae_organelle.fna       plant organelles (used by --domain plant)
  metazoa_mitochondrion.fna         animal mitochondria
  human_mitochondrion.fna           human mitochondrion
  microbial_organelle_ox.fna        fungal and protist organelles, headers tagged OX=<taxid>
  models/<species>_organelle.fna    one file per model species
```

Fungal and protist organelles are kept apart from host organelles, so a contig that matches them becomes `fungi` or `protozoa` (`--microbial-organelle`) instead of being removed as host. `--organelle-species` takes these keys, comma-separated or repeated: `human`, `mouse`, `rat`, `macaque`, `pig`, `cattle`, `sheep`, `dog`, `chicken`, `xenopus`, `zebrafish`, `drosophila`, `celegans`, `honeybee`, `mosquito`, `arabidopsis`, `rice`, `maize`, `wheat`, `tomato`, `tobacco`, `soybean`, `medicago`, `poplar`, `physcomitrium`, `chlamydomonas`, `yeast`, `fission_yeast`, `neurospora`, `aspergillus_nidulans`, `candida`, `dictyostelium`. Scientific names such as `homo_sapiens` also work.

## Optional: a Kraken2 database or a Centrifuger index for the contigs

With `--kraken2-db DIR`, the contigs that are not rRNA, host or virus are also classified with Kraken2, which adds categories such as bacteria, fungi and human. `--centrifuger-db PREFIX` (repeatable, with `--centrifuger-taxonomy DIR`, the folder that holds `nodes.dmp` and `names.dmp` of the index) does the same with a Centrifuger index, and is checked before Kraken2. Prebuilt databases are at <https://benlangmead.github.io/aws-indexes/k2>. Sizes of the 10/22/2026 release, archive / index:

| Database | Archive | Index |
|---|---|---|
| Viral | 0.5 GB | 0.6 GB |
| Standard-8 | 5.5 GB | 7.5 GB |
| Standard | 84.6 GB | 109.4 GB |
| PlusPF | 89.7 GB | 116.1 GB |

Kraken2 loads the index into memory, so the job needs at least the index size in RAM.

## Download by hand

For offline use, copy the entire prepared `refs/` from a connected machine. Intact manifests travel with it. If you assembled the files yourself without manifests, match the layout above and adopt the folder with `seal-refs`. This checks the FASTA files, builds missing BLAST and DIAMOND indexes and writes the manifests. Verify sources and versions before sealing a replacement.

```console
unclassified-meta seal-refs refs --version refseq_viral_genomic=RELEASE --version refseq_viral_protein=RELEASE \
    --version plant_rrna=SILVA_138.2
```

Replace `RELEASE` with the number in the `RELEASE_NUMBER` file of the RefSeq release folder. Run `seal-refs` again after replacing any file in the folder.

## Reuse references you already have

* A plant rRNA FASTA you already built: `unclassified-meta download-refs --outdir refs --rrna-fasta /path/plant_rrna.fasta`
* Only some of the sets: `--only viral`, `--only rrna`, `--only protein`, `--only human`, or several of them (`--only viral rrna`). Without `--only`, the three default sets are downloaded.
* Any single file can be given straight to `run` instead of `--refs`: `--rrna`, `--virus`, `--virus-protein`, `--protein`. FASTA and DIAMOND `.dmnd` files are accepted, and missing BLAST indexes are built automatically.
* Your own references are given to `run` in the same way: `--organelle`, `--extra-virus-fasta`, `--viroid` and `--host-proteome`; see [How to run and choose options](How-to-run-and-choose-options.md#all-options-of-run).

If a required reference or the host genome is missing, `run` stops at the start with `ERROR: missing references:`, the list of what is missing, and the advice to run `download-refs` first.

Next: [How to prepare input](How-to-prepare-input.md).
