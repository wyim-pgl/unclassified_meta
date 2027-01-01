"""Local end-to-end benchmark runner: Baseline classifiers vs unclassified_meta recovery."""
from __future__ import annotations

import argparse
import os
import shutil
import sys
import tempfile
from pathlib import Path
from typing import Any

import pandas as pd

from . import adapters, generate_mock, plot_benchmark, score_benchmark


OUTDIR_MARKER = ".um_benchmark_outdir"


def _supports_mkfifo(folder: Path) -> bool:
    probe = folder / f".mkfifo_probe_{os.getpid()}"
    try:
        os.mkfifo(probe)
        probe.unlink(missing_ok=True)
        return True
    except OSError:
        probe.unlink(missing_ok=True)
        return False


def _cli_cmd(*args: str | Path) -> list[str]:
    return [sys.executable, "-m", "unclassified_meta.cli", *[str(a) for a in args]]


def _sum_resources(records: list[dict[str, Any]]) -> dict[str, Any]:
    if not records:
        return {"wall_s": float("nan"), "cpu_s": float("nan"), "peak_rss_mb": float("nan")}
    return {
        "wall_s": round(sum(float(r["wall_s"]) for r in records), 4),
        "cpu_s": round(sum(float(r["cpu_s"]) for r in records), 4),
        "peak_rss_mb": round(max(float(r["peak_rss_mb"]) for r in records), 3),
    }


def _kreport_has_lineage(reports: dict[str, Path], name: str) -> bool:
    needle = name.strip().lower()
    for p in reports.values():
        for line in Path(p).read_text().splitlines():
            cols = line.split("\t")
            if len(cols) >= 6 and cols[-1].strip().lower() == needle:
                return True
    return False


def run_local_benchmark(
    outdir: str | Path,
    *,
    mock_dir: str | Path | None = None,
    n_groups: int = 2,
    replicates: int = 2,
    depth: float = 1.0,
    seed: int = 42,
    threads: int = 1,
    mode: str = "dna",
    tracks: tuple[str, ...] = ("kraken2", "cfr"),
    imputations: int = 5,
    min_score: int = 0,
    min_hitlen: int = 0,
    panel_min_cover: float = 0.25,
    include_divergent_strains: bool = False,
    panel_taxonomy_window_bp: int = 0,
    panel_taxonomy_window_step: int = 0,
    include_joint_em: bool = False,
    make_plots: bool = True,
) -> dict[str, Any]:
    """Run baseline classifiers and unclassified_meta recovery on a mock community and score all methods."""
    out = Path(outdir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    # the run replaces folders and TSVs in `out`: only in an empty folder or one an earlier run claimed
    marker = out / OUTDIR_MARKER
    if not marker.is_file() and any(out.iterdir()):
        raise ValueError(f"{out} is not empty and was not written by an earlier benchmark run (no {OUTDIR_MARKER}); "
                         "give an empty or new output folder")
    marker.write_text("written by benchmarks.metagenomics_eval.run_benchmark; its outputs here are replaced by a rerun\n")

    # MEGAHIT requires POSIX FIFOs (os.mkfifo), which fail on WSL2 9p/CIFS mounts.
    # When `out` does not support FIFOs, run heavy intermediate work in a FIFO-capable tempdir and copy results back.
    if _supports_mkfifo(out):
        return _run_local_benchmark_in_dir(
            out, out, mock_dir=mock_dir, n_groups=n_groups, replicates=replicates, depth=depth,
            seed=seed, threads=threads, mode=mode, tracks=tracks, imputations=imputations,
            min_score=min_score, min_hitlen=min_hitlen, panel_min_cover=panel_min_cover,
            include_divergent_strains=include_divergent_strains,
            panel_taxonomy_window_bp=panel_taxonomy_window_bp,
            panel_taxonomy_window_step=panel_taxonomy_window_step,
            include_joint_em=include_joint_em,
            make_plots=make_plots,
        )

    with tempfile.TemporaryDirectory(prefix="um_bench_") as tmp_work:
        work_root = Path(tmp_work).resolve()
        res = _run_local_benchmark_in_dir(
            work_root, out, mock_dir=mock_dir, n_groups=n_groups, replicates=replicates, depth=depth,
            seed=seed, threads=threads, mode=mode, tracks=tracks, imputations=imputations,
            min_score=min_score, min_hitlen=min_hitlen, panel_min_cover=panel_min_cover,
            include_divergent_strains=include_divergent_strains,
            panel_taxonomy_window_bp=panel_taxonomy_window_bp,
            panel_taxonomy_window_step=panel_taxonomy_window_step,
            include_joint_em=include_joint_em,
            make_plots=make_plots,
        )
        # Sync key outputs (results, lightweight mock truth/tables, samplesheets) to `out`
        for sub in ("results", "kraken2_out", "cfr_out", "baseline_cfr_lca", "baseline_cfr_em"):
            src = work_root / sub
            dst = out / sub
            if src.exists():
                if dst.exists():
                    shutil.rmtree(dst)
                shutil.copytree(src, dst)
        for f in work_root.glob("*.tsv"):
            txt = f.read_text().replace(str(work_root), str(out))
            (out / f.name).write_text(txt)
        if mock_dir is None and (work_root / "mock_data").exists():
            md_dst = out / "mock_data"
            if md_dst.exists():
                shutil.rmtree(md_dst)
            shutil.copytree(work_root / "mock_data", md_dst)
            for rel_meta in (
                *md_dst.glob("samplesheet.*.tsv"),
                md_dst / "reports.cfr.tsv",
                md_dst / "truth_genomes" / "mock_manifest.json",
            ):
                if rel_meta.is_file():
                    rel_meta.write_text(rel_meta.read_text().replace(str(work_root), str(out)))
        for um_sub in ("um_kraken2", "um_cfr"):
            src_um = work_root / um_sub
            if src_um.exists():
                dst_um = out / um_sub
                dst_um.mkdir(parents=True, exist_ok=True)
                for leaf in ("taxa", "ptx", "ptx_work", "panel/features.tsv", "quant/counts.tsv", "quant/ledger.tsv", "run/tables"):
                    s_leaf = src_um / leaf
                    d_leaf = dst_um / leaf
                    if s_leaf.is_dir():
                        if d_leaf.exists():
                            shutil.rmtree(d_leaf)
                        shutil.copytree(s_leaf, d_leaf)
                    elif s_leaf.is_file():
                        d_leaf.parent.mkdir(parents=True, exist_ok=True)
                        shutil.copy2(s_leaf, d_leaf)
        res["outdir"] = str(out)
        res["results_dir"] = str(out / "results")
        res["plots"] = [str(out / "results" / "figures" / Path(p).name) for p in res["plots"]]
        return res


def _run_local_benchmark_in_dir(
    work_out: Path,
    final_out: Path,
    *,
    mock_dir: str | Path | None = None,
    n_groups: int = 2,
    replicates: int = 2,
    depth: float = 1.0,
    seed: int = 42,
    threads: int = 1,
    mode: str = "dna",
    tracks: tuple[str, ...] = ("kraken2", "cfr"),
    imputations: int = 5,
    min_score: int = 0,
    min_hitlen: int = 0,
    panel_min_cover: float = 0.25,
    include_divergent_strains: bool = False,
    panel_taxonomy_window_bp: int = 0,
    panel_taxonomy_window_step: int = 0,
    include_joint_em: bool = False,
    make_plots: bool = True,
) -> dict[str, Any]:
    out = work_out
    m_dir = Path(mock_dir).resolve() if mock_dir else (out / "mock_data")
    resource_rows: list[dict[str, Any]] = []

    def _run_step(method: str, step: str, cmd: list[str], extra_env: dict[str, str] | None = None) -> dict[str, Any]:
        res = score_benchmark.measure_command(cmd, env=extra_env)
        rec = {
            "method": method,
            "step": step,
            "wall_s": res["wall_s"],
            "cpu_s": res["cpu_s"],
            "peak_rss_mb": res["peak_rss_mb"],
        }
        resource_rows.append(rec)
        return rec

    # Step 1: Generate mock dataset (without running kraken2 inside generate_mock so we time kraken2 explicitly)
    if not tracks or set(tracks) - {"kraken2", "cfr"}:
        raise ValueError(f"Expected tracks kraken2 and/or cfr, got {tracks!r}")
    need_k2 = "kraken2" in tracks
    need_cfr = "cfr" in tracks
    if need_k2 and shutil.which("kraken2") is None:
        raise FileNotFoundError("Requested Kraken2 track requires kraken2 on PATH")
    if not (m_dir / "truth.tsv").exists():
        if need_k2 and shutil.which("kraken2-build") is None:
            raise FileNotFoundError("Creating a mock Kraken2 database requires kraken2-build on PATH")
        generate_mock.generate_mock_dataset(
            m_dir,
            n_groups=n_groups,
            replicates=replicates,
            depth=depth,
            seed=seed,
            build_k2_db=need_k2,
            run_k2=False,
            emit_cfr=False,
            threads=threads,
            include_divergent_strains=include_divergent_strains,
        )

    truth_ctx = adapters.load_truth_context(m_dir / "truth.tsv")
    raw_sheet = pd.read_csv(m_dir / "samplesheet.raw.tsv", sep="\t", dtype=str)
    profiles: list[adapters.MethodProfile] = []

    # Step 2: Track A — Kraken2 baseline + unclassified_meta recovery
    if need_k2:
        db = m_dir / "kraken2_db"
        for name in ("hash.k2d", "opts.k2d", "taxo.k2d"):
            if not (db / name).is_file():
                raise FileNotFoundError(f"Requested Kraken2 track requires an indexed mock database: missing {db / name}")
        k2_dir = out / "kraken2_out"
        k2_dir.mkdir(exist_ok=True)
        k2_reports: dict[str, Path] = {}
        k2_per_reads: dict[str, Path] = {}
        k2_recs: list[dict[str, Any]] = []
        k2_sheet_rows = []
        for row in raw_sheet.itertuples(index=False):
            k_out = k2_dir / f"{row.sample}.kraken2"
            k_rep = k2_dir / f"{row.sample}.kreport"
            k2_recs.append(
                _run_step(
                    "kraken2_baseline",
                    f"kraken2_{row.sample}",
                    [
                        "kraken2", "--db", str(m_dir / "kraken2_db"), "--threads", str(threads),
                        "--paired", "--output", str(k_out), "--report", str(k_rep),
                        str(row.r1), str(row.r2),
                    ],
                )
            )
            k2_reports[row.sample] = k_rep
            k2_per_reads[row.sample] = k_out
            k2_sheet_rows.append({
                "sample": row.sample, "r1": row.r1, "r2": row.r2,
                "classifier_output": str(k_out), "classifier": "kraken2",
            })
        k2_sheet = out / "samplesheet.kraken2.tsv"
        pd.DataFrame(k2_sheet_rows).to_csv(k2_sheet, sep="\t", index=False)

        k2_prof = adapters.parse_kraken2_reports(
            k2_reports, rank="S", per_read_outputs=k2_per_reads,
            truth_ctx=truth_ctx, method_name="kraken2_baseline",
        )
        k2_prof.resources = _sum_resources(k2_recs)
        profiles.append(k2_prof)

        # Optional Bracken if installed on PATH
        if shutil.which("bracken") and (m_dir / "kraken2_db" / "database150mers.kmer_distrib").exists():
            brk_dir = out / "bracken_out"
            brk_dir.mkdir(exist_ok=True)
            brk_files: dict[str, Path] = {}
            brk_recs = list(k2_recs)
            for s, rep_p in k2_reports.items():
                bo = brk_dir / f"{s}.S.bracken"
                brk_recs.append(
                    _run_step(
                        "bracken_baseline",
                        f"bracken_{s}",
                        ["bracken", "-d", str(m_dir / "kraken2_db"), "-i", str(rep_p), "-o", str(bo), "-r", "150", "-l", "S"],
                    )
                )
                brk_files[s] = bo
            brk_prof = adapters.parse_bracken(brk_files, rank="S", truth_ctx=truth_ctx, method_name="bracken_baseline")
            brk_prof.resources = _sum_resources(brk_recs)
            profiles.append(brk_prof)

        # unclassified_meta recovery on Kraken2 unclassified reads
        um_k2 = out / "um_kraken2"
        um_k2_recs = list(k2_recs)
        um_k2_recs.append(_run_step(
            "unclassified_meta_kraken2", "run",
            _cli_cmd(
                "run", "--samples", k2_sheet, "--refs", m_dir / "refs",
                "--host", f"testhost={m_dir / 'host.fa'}", "--mode", mode,
                "--subsample", "all", "-t", str(threads), "--memory", "4", "-o", um_k2 / "run",
            ),
        ))
        um_k2_recs.append(_run_step(
            "unclassified_meta_kraken2", "panel-build",
            _cli_cmd(
                "panel-build", "--run", um_k2 / "run", "-o", um_k2 / "panel",
                "--categories", "virus,bacteria,unclassified", "-t", str(threads),
            ),
        ))
        um_k2_recs.append(_run_step(
            "unclassified_meta_kraken2", "panel-quant",
            _cli_cmd(
                "panel-quant", "--panel", um_k2 / "panel",
                "--input-dir", um_k2 / "run" / "unclassified_reads",
                "--reads-scope", "unclassified",
                "--ambiguous", "em", "--imputations", str(imputations),
                "-t", str(threads), "-o", um_k2 / "quant",
            ),
        ))
        drop_k2 = [d for d in ("Viridiplantae", "Metazoa") if _kreport_has_lineage(k2_reports, d)]
        tt_k2_cmd = _cli_cmd(
            "taxa-table", "--input-dir", k2_dir, "--suffix", ".kreport", "--report-format", "kraken2",
            "--namespace", "mock_k2", "--rank", "S",
            *(["--drop-lineage", ",".join(drop_k2)] if drop_k2 else []),
            "--merge-panel", um_k2 / "quant" / "counts.tsv",
            "-o", um_k2 / "taxa",
        )
        um_k2_recs.append(_run_step("unclassified_meta_kraken2", "taxa-table", tt_k2_cmd))
        um_k2_prof = adapters.parse_unclassified_meta(
            um_k2 / "taxa" / "merged",
            panel_dir=um_k2 / "panel",
            run_dir=um_k2 / "run",
            rank="S",
            truth_ctx=truth_ctx,
            method_name="unclassified_meta_kraken2",
        )
        um_k2_prof.resources = _sum_resources(um_k2_recs)
        profiles.append(um_k2_prof)

    # Step 3: Track B — Centrifuger-format k-mer classifier (LCA, Even-Split, EM-only, EM + Panel + Panel-Taxonomy)
    if need_cfr:
        cfr_dir = out / "cfr_out"
        cfr_dir.mkdir(exist_ok=True)
        matcher = generate_mock.KmerMatcher(m_dir / "db_split" / "core_db.fa", k=25)
        cfr_reports: dict[str, Path] = {}
        cfr_sheet_rows = []
        cfr_rep_rows = []

        import time
        t0 = time.monotonic()
        for row in raw_sheet.itertuples(index=False):
            c_out = cfr_dir / f"{row.sample}.cfr.tsv"
            generate_mock.kmer_classify_fastq_to_cfr(matcher, Path(row.r1), Path(row.r2), c_out)
            cfr_reports[row.sample] = c_out
            cfr_sheet_rows.append({
                "sample": row.sample, "r1": row.r1, "r2": row.r2,
                "classifier_output": str(c_out), "classifier": "centrifuger",
            })
            cfr_rep_rows.append({"sample": row.sample, "report": str(c_out)})
        cfr_classify_wall = round(time.monotonic() - t0, 4)
        cfr_base_rec = {"method": "cfr_kmer_pass", "step": "classify", "wall_s": cfr_classify_wall,
                        "cpu_s": cfr_classify_wall, "peak_rss_mb": float("nan")}
        resource_rows.append(cfr_base_rec)

        cfr_sheet = out / "samplesheet.cfr.tsv"
        cfr_rep_tsv = out / "reports.cfr.tsv"
        pd.DataFrame(cfr_sheet_rows).to_csv(cfr_sheet, sep="\t", index=False)
        pd.DataFrame(cfr_rep_rows).to_csv(cfr_rep_tsv, sep="\t", index=False)

        nodes_p = m_dir / "taxonomy" / "nodes.dmp"
        names_p = m_dir / "taxonomy" / "names.dmp"

        # 3a. Centrifuger LCA baseline (via taxa-table --per-read --assign lca)
        lca_dir = out / "baseline_cfr_lca"
        lca_rec = _run_step(
            "mock_kmer_lca", "taxa-table-lca",
            _cli_cmd(
                "taxa-table", "--reports", cfr_rep_tsv, "--per-read",
                "--nodes", nodes_p, "--names", names_p,
                "--taxonomy-name", "mock_cfr", "--rank", "S",
                "--min-score", str(min_score), "--min-hitlen", str(min_hitlen),
                "--drop-lineage", "Viridiplantae,Metazoa", "--assign", "lca", "-o", lca_dir,
            ),
        )
        # Parse with read_assignments for read-level held-out & decoy FPR
        lca_prof = adapters.parse_centrifuger_per_read(
            cfr_reports, nodes_p, names_p, rank="S",
            drop_lineage=("Viridiplantae", "Metazoa"), mode="lca",
            min_score=min_score, min_hitlen=min_hitlen,
            truth_ctx=truth_ctx, method_name="mock_kmer_lca",
        )
        lca_prof.resources = _sum_resources([{"wall_s": cfr_classify_wall, "cpu_s": cfr_classify_wall, "peak_rss_mb": 0.0}, lca_rec])
        profiles.append(lca_prof)

        # 3b. Centrifuger even-split baseline
        even_prof = adapters.parse_centrifuger_per_read(
            cfr_reports, nodes_p, names_p, rank="S",
            drop_lineage=("Viridiplantae", "Metazoa"), mode="even_split",
            min_score=min_score, min_hitlen=min_hitlen,
            truth_ctx=truth_ctx, method_name="mock_kmer_even_split",
        )
        even_prof.resources = {"wall_s": cfr_classify_wall, "cpu_s": cfr_classify_wall, "peak_rss_mb": float("nan")}
        profiles.append(even_prof)

        # 3c. Centrifuger EM-only (ablation: core read EM without assembly recovery)
        em_only_dir = out / "baseline_cfr_em"
        em_only_rec = _run_step(
            "mock_kmer_em_only", "taxa-table-em",
            _cli_cmd(
                "taxa-table", "--reports", cfr_rep_tsv, "--per-read",
                "--nodes", nodes_p, "--names", names_p,
                "--taxonomy-name", "mock_cfr", "--rank", "S",
                "--min-score", str(min_score), "--min-hitlen", str(min_hitlen),
                "--drop-lineage", "Viridiplantae,Metazoa", "--assign", "em",
                "--imputations", str(imputations), "-o", em_only_dir,
            ),
        )
        em_only_prof = adapters.parse_unclassified_meta(
            em_only_dir, rank="S", truth_ctx=truth_ctx, method_name="mock_kmer_em_only",
        )
        em_only_prof.resources = _sum_resources([{"wall_s": cfr_classify_wall, "cpu_s": cfr_classify_wall, "peak_rss_mb": 0.0}, em_only_rec])
        profiles.append(em_only_prof)

        # 3d. Full unclassified_meta recovery (run -> panel-build -> panel-quant EM -> panel-taxonomy -> taxa-table --merge-panel --panel-taxonomy)
        um_cfr = out / "um_cfr"
        um_cfr_recs = [{"wall_s": cfr_classify_wall, "cpu_s": cfr_classify_wall, "peak_rss_mb": 0.0}]
        um_cfr_recs.append(_run_step(
            "unclassified_meta_mock_kmer_em", "run",
            _cli_cmd(
                "run", "--samples", cfr_sheet, "--refs", m_dir / "refs",
                "--host", f"testhost={m_dir / 'host.fa'}", "--mode", mode,
                "--subsample", "all", "--min-score", str(min_score), "--min-hitlen", str(min_hitlen),
                "-t", str(threads), "--memory", "4", "-o", um_cfr / "run",
            ),
        ))
        um_cfr_recs.append(_run_step(
            "unclassified_meta_mock_kmer_em", "panel-build",
            _cli_cmd(
                "panel-build", "--run", um_cfr / "run", "-o", um_cfr / "panel",
                "--categories", "virus,bacteria,unclassified", "-t", str(threads),
            ),
        ))
        um_cfr_recs.append(_run_step(
            "unclassified_meta_mock_kmer_em", "panel-quant",
            _cli_cmd(
                "panel-quant", "--panel", um_cfr / "panel",
                "--input-dir", um_cfr / "run" / "unclassified_reads",
                "--reads-scope", "unclassified",
                "--ambiguous", "em", "--imputations", str(imputations),
                "-t", str(threads), "-o", um_cfr / "quant",
            ),
        ))
        ptx_work = um_cfr / "ptx_work"
        ptx_work.mkdir(exist_ok=True)
        panel_targets_fa = ptx_work / "panel_targets.fa"
        um_cfr_recs.append(_run_step(
            "unclassified_meta_mock_kmer_em", "panel-taxonomy-write",
            _cli_cmd(
                "panel-taxonomy", "--panel", um_cfr / "panel", "--write-fasta", panel_targets_fa,
                *(["--window-bp", str(panel_taxonomy_window_bp)] if panel_taxonomy_window_bp > 0 else []),
                *(["--window-step", str(panel_taxonomy_window_step)] if panel_taxonomy_window_bp > 0 and panel_taxonomy_window_step > 0 else []),
            ),
        ))
        panel_targets_cfr = ptx_work / "panel_targets.cfr.tsv"
        generate_mock.kmer_classify_fasta_to_cfr(matcher, panel_targets_fa, panel_targets_cfr)
        um_cfr_recs.append(_run_step(
            "unclassified_meta_mock_kmer_em", "panel-taxonomy-build",
            _cli_cmd(
                "panel-taxonomy", "--panel", um_cfr / "panel",
                "--classified", panel_targets_cfr,
                "--nodes", nodes_p, "--names", names_p,
                "--min-score", str(min_score), "--min-hitlen", str(min_hitlen),
                *(["--min-cover", str(panel_min_cover)] if panel_min_cover > 0 else []),
                *(["--window-bp", str(panel_taxonomy_window_bp)] if panel_taxonomy_window_bp > 0 else []),
                *(["--window-step", str(panel_taxonomy_window_step)] if panel_taxonomy_window_bp > 0 and panel_taxonomy_window_step > 0 else []),
                "-o", um_cfr / "ptx",
            ),
        ))
        um_cfr_recs.append(_run_step(
            "unclassified_meta_mock_kmer_em", "taxa-table-merge",
            _cli_cmd(
                "taxa-table", "--reports", cfr_rep_tsv, "--per-read",
                "--nodes", nodes_p, "--names", names_p,
                "--taxonomy-name", "mock_cfr", "--rank", "S",
                "--min-score", str(min_score), "--min-hitlen", str(min_hitlen),
                "--drop-lineage", "Viridiplantae,Metazoa",
                "--assign", "em", "--imputations", str(imputations),
                "--merge-panel", um_cfr / "quant" / "counts.tsv",
                "--panel-taxonomy", um_cfr / "ptx" / "panel_taxonomy.tsv",
                "-o", um_cfr / "taxa",
            ),
        ))
        um_cfr_prof = adapters.parse_unclassified_meta(
            um_cfr / "taxa" / "merged",
            panel_dir=um_cfr / "panel",
            run_dir=um_cfr / "run",
            rank="S",
            truth_ctx=truth_ctx,
            method_name="unclassified_meta_mock_kmer_em",
        )
        um_cfr_prof.resources = _sum_resources(um_cfr_recs)
        profiles.append(um_cfr_prof)

        if include_joint_em or include_divergent_strains:
            jem_recs = list(um_cfr_recs[:-1])
            jem_recs.append(_run_step(
                "unclassified_meta_joint_em", "taxa-table-joint-em",
                _cli_cmd(
                    "taxa-table", "--reports", cfr_rep_tsv, "--per-read",
                    "--nodes", nodes_p, "--names", names_p,
                    "--taxonomy-name", "mock_cfr", "--rank", "S",
                    "--min-score", str(min_score), "--min-hitlen", str(min_hitlen),
                    "--drop-lineage", "Viridiplantae,Metazoa",
                    "--assign", "em", "--merge-mode", "joint-em",
                    "--imputations", str(imputations),
                    "--merge-panel", um_cfr / "quant" / "counts.tsv",
                    "--panel-taxonomy", um_cfr / "ptx" / "panel_taxonomy.tsv",
                    "-o", um_cfr / "taxa_joint_em",
                ),
            ))
            jem_prof = adapters.parse_unclassified_meta(
                um_cfr / "taxa_joint_em" / "merged",
                panel_dir=um_cfr / "panel",
                run_dir=um_cfr / "run",
                rank="S",
                truth_ctx=truth_ctx,
                method_name="unclassified_meta_joint_em",
            )
            jem_prof.resources = _sum_resources(jem_recs)
            profiles.append(jem_prof)

    # Step 4: Score & plot
    results_dir = out / "results"
    summary_df, per_sample_df, per_taxon_df = score_benchmark.score_multiple(
        profiles,
        truth_ctx,
        truth_decoys_tsv=m_dir / "truth_decoys.tsv",
        min_count=1.0,
        outdir=results_dir,
        step_resources=resource_rows,
    )

    plot_paths: list[Path] = []
    if make_plots and not summary_df.empty:
        plot_paths = plot_benchmark.generate_all_plots(results_dir)

    return {
        "outdir": str(out),
        "results_dir": str(results_dir),
        "summary": summary_df,
        "per_sample": per_sample_df,
        "per_taxon": per_taxon_df,
        "plots": [str(p) for p in plot_paths],
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", required=True, help="Output directory for benchmark runs and scores")
    ap.add_argument("--mock-dir", default=None, help="Existing mock_data directory (optional)")
    ap.add_argument("--n-groups", type=int, default=2)
    ap.add_argument("--replicates", type=int, default=2)
    ap.add_argument("--depth", type=float, default=1.0)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("-t", "--threads", type=int, default=1)
    ap.add_argument("--mode", choices=["dna", "rna"], default="dna")
    ap.add_argument("--tracks", default="kraken2,cfr", help="Comma-separated tracks: kraken2, cfr")
    ap.add_argument("--imputations", type=int, default=5)
    ap.add_argument("--min-score", type=int, default=0)
    ap.add_argument("--min-hitlen", type=int, default=0)
    ap.add_argument("--panel-min-cover", type=float, default=0.25,
                    help="Minimum fraction of panel contig length covered by classified hit (--min-cover; default 0.25)")
    ap.add_argument("--include-divergent-strains", action="store_true",
                    help="Include same-species divergent-strain taxa (~94%% ANI) when generating mock data")
    ap.add_argument("--panel-taxonomy-window-bp", type=int, default=0,
                    help="Optional sliding-window length in bp for panel-taxonomy (default 0)")
    ap.add_argument("--panel-taxonomy-window-step", type=int, default=0,
                    help="Optional sliding-window step in bp for panel-taxonomy (default 0)")
    ap.add_argument("--include-joint-em", action="store_true",
                    help="Also run and score the unified joint-EM merge arm (unclassified_meta_joint_em)")
    ap.add_argument("--skip-plots", action="store_true")
    args = ap.parse_args(argv)

    tracks = tuple(x.strip() for x in args.tracks.split(",") if x.strip())
    res = run_local_benchmark(
        args.outdir,
        mock_dir=args.mock_dir,
        n_groups=args.n_groups,
        replicates=args.replicates,
        depth=args.depth,
        seed=args.seed,
        threads=args.threads,
        mode=args.mode,
        tracks=tracks,
        imputations=args.imputations,
        min_score=args.min_score,
        min_hitlen=args.min_hitlen,
        panel_min_cover=args.panel_min_cover,
        include_divergent_strains=args.include_divergent_strains,
        panel_taxonomy_window_bp=args.panel_taxonomy_window_bp,
        panel_taxonomy_window_step=args.panel_taxonomy_window_step,
        include_joint_em=args.include_joint_em,
        make_plots=not args.skip_plots,
    )
    print((Path(res["results_dir"]) / "benchmark_report.md").read_text())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
