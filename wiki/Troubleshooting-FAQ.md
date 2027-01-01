# Troubleshooting and FAQ

## PenguiN

If PenguiN stops with `Kmer matching step died`, check its log and the available memory. On Linux x86-64, try the upstream SSE2 executable from [release 5-cf8933](https://github.com/soedinglab/plass/releases/tag/5-cf8933). This is the build used by GitHub Actions. Start in the repository root with the Python environment active.

```bash
penguin_dir=$(mktemp -d) &&
curl -fsSL --retry 3 https://github.com/soedinglab/plass/releases/download/5-cf8933/plass-linux-sse2.tar.gz -o "$penguin_dir/plass.tar.gz" &&
echo "51f48201e536d66e7622cfc719514c6f269547403ec7dacf68ac7034790c6fe2  $penguin_dir/plass.tar.gz" | sha256sum -c - &&
tar -xzf "$penguin_dir/plass.tar.gz" -C "$penguin_dir" plass/bin/penguin &&
export PATH="$penguin_dir/plass/bin:$PATH" &&
penguin version &&
python -m pytest -q -rs tests/test_e2e.py
```

Run the test only after the SHA-256 check succeeds. The override lasts for this shell. It leaves the environment’s installed binary in place. For later sessions, put the verified binary directory first on `PATH` after activating the environment.

## Error messages

<details open>
<summary><b>ERROR: missing references ... Run unclassified-meta download-refs first</b></summary>

<br/>

`run` needs the three reference sets and a host genome. Give `--refs refs`, the folder made by `download-refs`, or the individual files, and the host genome with `--host NAME=genome.fa`. For samples without a host, add `--domain environment`. See [How to get the references](How-to-get-references.md).
</details>

<details>
<summary><b>required tool(s) not on PATH</b></summary>

<br/>

The environment is not active:

```console
micromamba activate unclassified_meta
```

If the message names `fastp`, `bbduk.sh`, `sortmerna`, `STAR` or `centrifuger`, that program is not part of `environment.yml`; see [How to install](How-to-install.md#optional-programs-for-stages-1-and-2).
</details>

<details>
<summary><b>not Kraken2 per-read output ... pass the --output file, not the --report file</b></summary>

<br/>

The summary report was given. Run Kraken2 again with `--output sample.kraken2`; `--report` can be added as well. See [How to prepare input](How-to-prepare-input.md).
</details>

<details>
<summary><b>N FASTQ records, but the classifier output has M reads</b></summary>

<br/>

The FASTQ file does not hold exactly the reads of the classifier output: the classifier was run on other files, for example trimmed ones. The message `the FASTQ read IDs are not the reads of the classifier output` means the same with equal numbers of reads. Use the same FASTQ files that went into the classifier.
</details>

<details>
<summary><b>mate files out of sync at record N</b></summary>

<br/>

The R1 and R2 files are not in the same read order, or one of them holds more reads than the other (`hold different numbers of records: the mate files are not in sync`).
</details>

<details>
<summary><b>The assembler was killed, std::bad_alloc, or out of memory</b></summary>

<br/>

Lower `--subsample`, or request more memory and raise `--memory`. MEGAHIT needs much less memory than rnaSPAdes, and `--assembler megahit` also works for RNA-seq. DNA mode uses PenguiN by default, which also needs little memory. See the memory table in [How to run and choose options](How-to-run-and-choose-options.md#memory-and-the-warning-before-assembly).
</details>

<details>
<summary><b>No samples detected with --input-dir</b></summary>

<br/>

Check the file names against the list in [How to prepare input](How-to-prepare-input.md) and run:

```console
unclassified-meta detect --input-dir DIR
```
</details>

<details>
<summary><b>Downloads fail on a compute node</b></summary>

<br/>

Many clusters block outgoing connections from compute nodes. Run `download-refs` on the login node, then point `--refs` at that folder.
</details>

<details>
<summary><b>MANIFEST.json not found (no manifest) for a reference folder</b></summary>

<br/>

The reference folder was prepared by hand or copied from another machine. Adopt it once:

```console
unclassified-meta seal-refs refs
```

See [How to get the references](How-to-get-references.md#download-by-hand).
</details>

<details>
<summary><b>another run is using this folder</b></summary>

<br/>

Every command locks its output folder. Wait for the other command to finish, or give another output folder with `-o`.
</details>

<details>
<summary><b>--min-score / --min-hitlen apply to Centrifuge and Centrifuger per-read output only</b></summary>

<br/>

Kraken2 output has no score column. Leave the two options out for Kraken2 samples and use `kraken2 --confidence` when classifying. See [How to run and choose options](How-to-run-and-choose-options.md#classifier-thresholds---min-score-and---min-hitlen).
</details>

## Questions

<details>
<summary><b>Do I need a BLAST database such as nt or nr?</b></summary>

<br/>

No. The databases are built locally from the three reference sets, about 1.3 GB on disk.
</details>

<details>
<summary><b>Can I use it without Kraken2 or Centrifuge output?</b></summary>

<br/>

Yes. Give reads that are already unclassified, or reads that did not map to the host. The classifier columns in the tables are then 0.
</details>

<details>
<summary><b>Can I add my own virus sequences?</b></summary>

<br/>

Yes: `--extra-virus-fasta my_viruses.fa`. Add `--tblastx` for distant matches, if the file is small.
</details>

<details>
<summary><b>Why are the percentages computed on 1 million reads?</b></summary>

<br/>

Assembly memory grows with the number of reads. One million pairs per sample give stable percentages for the main groups, and the complete set of unclassified reads is still saved. Use `--subsample all` when you need rare groups.
</details>

<details>
<summary><b>How do I get only the unclassified reads?</b></summary>

<br/>

```console
unclassified-meta extract --input-dir reads -o results
```

The FASTQ files are in `results/unclassified_reads/`.
</details>

<details>
<summary><b>How do I redo only the tables and figures?</b></summary>

<br/>

Run the same command again. Finished steps are skipped, and the tables, figures and report are written again.
</details>

<details>
<summary><b>A virus is reported at 80 % identity. Is it that virus?</b></summary>

<br/>

It is a relative of that virus. The name is the closest reference in RefSeq, not an identification of the species. Look at `blastn_identity` in `tables/reference_by_sample.tsv` and at the contigs themselves before naming a species.
</details>

<details>
<summary><b>Most reads are "unclassified" or "not assembled" after the run. Why?</b></summary>

<br/>

`not_assembled` reads did not join a contig of 300 bp or more: they come from sequences with low coverage, or are low-quality reads. `unclassified` contigs match none of the references. A Kraken2 database or a Centrifuger index for the contigs (`--kraken2-db`, `--centrifuger-db`), your own virus set (`--extra-virus-fasta`), organelle genomes (`--organelle`) or more reads (`--subsample all`) can reduce both.
</details>

<details>
<summary><b>Can I compare groups of samples?</b></summary>

<br/>

Yes. Build a panel from the finished run, count all reads of every sample and test with ANCOM-BC2: see [Differential abundance](Differential-abundance.md).
</details>

Still stuck? Open an issue at <https://github.com/wyim-pgl/unclassified_meta/issues> with the command you ran and the last lines of `results/logs/pipeline.log`.
