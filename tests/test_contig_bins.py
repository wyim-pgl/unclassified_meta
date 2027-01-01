"""Tests for unsupervised multi-evidence contig binning (`contig_bins.py`) and `panel-build --contig-bins`."""
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from unclassified_meta import contig_bins, manifest, panel
from unclassified_meta.io_utils import write_fasta

CONTIG_CATEGORY_COLS = [
    "contig",
    "length",
    "category",
    "layer",
    "method",
    "best_hit",
    "best_hit_title",
    "identity",
]


def _markov_genome(seed: int, length: int, gc: float) -> str:
    """Deterministic synthetic genome with homogeneous target `gc` and organism-specific motif k-mer signature."""
    rng = np.random.default_rng(seed)
    word_len = 8
    n_gc = int(round(word_len * gc))
    n_at = word_len - n_gc
    vocab = []
    for _ in range(6):
        word = list(rng.choice(["C", "G"], size=n_gc)) + list(rng.choice(["A", "T"], size=n_at))
        rng.shuffle(word)
        vocab.append("".join(word))
    weights = rng.dirichlet(np.ones(len(vocab)) * 3.0)
    n_words = (length // word_len) + 2
    picked = rng.choice(len(vocab), size=n_words, p=weights)
    return "".join(vocab[i] for i in picked)[:length]


def _write_sealed_run(
    run_dir: Path,
    fasta_records: list[tuple[str, str]],
    category_rows: list[tuple],
    counts_by_contig: dict[str, list[int]],
    samples: list[str],
    refs_used: dict | None = None,
) -> Path:
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "contigs").mkdir(exist_ok=True)
    (run_dir / "tables").mkdir(exist_ok=True)
    cfa = run_dir / "contigs" / "contigs.fa"
    write_fasta(fasta_records, cfa)
    ctab = run_dir / "tables" / "contig_category.tsv"
    pd.DataFrame(category_rows, columns=CONTIG_CATEGORY_COLS).to_csv(ctab, sep="\t", index=False)
    cc = run_dir / "tables" / "contig_counts.tsv"
    count_rows = [{"contig": c, **dict(zip(samples, counts_by_contig[c]))} for c, _ in fasta_records]
    pd.DataFrame(count_rows).to_csv(cc, sep="\t", index=False)
    ru = run_dir / "references.used.json"
    ru.write_text(json.dumps(refs_used or {"refs_version": "RefSeq release 999", "references": {}}, indent=2) + "\n")
    manifest.begin(run_dir, "run")
    manifest.seal(
        run_dir,
        ["contigs/contigs.fa", "tables/contig_category.tsv", "tables/contig_counts.tsv", "references.used.json"],
        {"step": "run"},
    )
    return run_dir


def test_add_arguments_strictly_forbids_metadata_and_group_labels():
    ap = argparse.ArgumentParser(prog="contig-bin")
    contig_bins.add_arguments(ap)
    parsed = ap.parse_args(["--run", "some_run", "-o", "out_bins", "--bam", "a.sam", "--bam", "b.bam"])
    assert parsed.run == "some_run"
    assert parsed.outdir == "out_bins"
    assert parsed.bam == ["a.sam", "b.bam"]
    for forbidden in (["--run", "r", "--metadata", "meta.tsv"], ["--run", "r", "--group", "condition"]):
        with pytest.raises(SystemExit):
            ap.parse_args(forbidden)


def test_fragmented_novel_genomes_recover_two_bins_even_under_identical_sample_abundance(tmp_path):
    """Genome X (GC ~62%, 5 x 800 bp fragments) and Genome Y (GC ~38%, 4 x 800 bp fragments) must never merge
    into one bin even when both organisms share the exact same sample-level abundance trajectory across 10 samples."""
    gx = _markov_genome(101, 7000, gc=0.62)
    gy = _markov_genome(202, 6000, gc=0.38)
    samples = [f"S{i:02d}" for i in range(1, 11)]
    shared_profile = [0, 5, 12, 30, 80, 140, 210, 60, 18, 4]

    fasta_records: list[tuple[str, str]] = []
    cat_rows: list[tuple] = []
    counts: dict[str, list[int]] = {}
    x_names = [f"x_frag_{i}" for i in range(1, 6)]
    y_names = [f"y_frag_{i}" for i in range(1, 5)]

    for i, name in enumerate(x_names):
        seq = gx[i * 1100 : i * 1100 + 800]
        fasta_records.append((name, seq))
        cat_rows.append((name, len(seq), "unclassified", "", "-", "", "", ""))
        counts[name] = [int(round(v * (1.0 + 0.03 * (i - 2)))) for v in shared_profile]

    for i, name in enumerate(y_names):
        seq = gy[i * 1100 : i * 1100 + 800]
        fasta_records.append((name, seq))
        cat_rows.append((name, len(seq), "unclassified", "", "-", "", "", ""))
        # Identical abundance trajectory across all 10 samples!
        counts[name] = [int(round(v * (1.0 + 0.02 * (i - 1.5)))) for v in shared_profile]

    # Short fragment (< 500 bp default) must remain unbinned (bin_id == "")
    short_seq = gx[6000:6350]
    fasta_records.append(("short_unbinned", short_seq))
    cat_rows.append(("short_unbinned", len(short_seq), "unclassified", "", "-", "", "", ""))
    counts["short_unbinned"] = list(shared_profile)

    run_dir = _write_sealed_run(tmp_path / "run", fasta_records, cat_rows, counts, samples)
    out_tsv = contig_bins.run_contig_bin(run_dir, tmp_path / "bins")
    assert out_tsv == tmp_path / "bins" / "contig_bins.tsv"

    rec = manifest.verify(
        tmp_path / "bins",
        required=("contig_bins.tsv", "bin_summary.tsv", "split_diagnosis.tsv"),
        what="contig bins",
    )
    assert rec["inputs"]["contig_category.tsv"]["sha256"] == manifest.sha256(run_dir / "tables" / "contig_category.tsv")
    assert rec["inputs"]["contigs.fa"]["sha256"] == manifest.sha256(run_dir / "contigs" / "contigs.fa")
    assert rec["inputs"]["contig_counts.tsv"]["sha256"] == manifest.sha256(run_dir / "tables" / "contig_counts.tsv")

    mapping, rec2 = contig_bins.read_contig_bins(out_tsv)
    assert rec2["artifacts"] == rec["artifacts"]
    assert {mapping[c] for c in x_names} == {"bin_0001"}
    assert {mapping[c] for c in y_names} == {"bin_0002"}
    assert "short_unbinned" not in mapping

    cb_df = pd.read_csv(out_tsv, sep="\t", keep_default_na=False).set_index("contig")
    assert list(cb_df.index) == [r[0] for r in fasta_records]
    assert cb_df.loc["short_unbinned", "bin_id"] == ""
    assert int(cb_df.loc["x_frag_1", "n_contigs_in_bin"]) == 5
    assert int(cb_df.loc["x_frag_1", "bin_total_length"]) == 4000
    assert int(cb_df.loc["y_frag_1", "n_contigs_in_bin"]) == 4
    assert int(cb_df.loc["y_frag_1", "bin_total_length"]) == 3200

    bs_df = pd.read_csv(tmp_path / "bins" / "bin_summary.tsv", sep="\t", keep_default_na=False).set_index("bin_id")
    assert list(bs_df.index) == ["bin_0001", "bin_0002"]
    assert int(bs_df.loc["bin_0001", "n_contigs"]) == 5
    assert int(bs_df.loc["bin_0002", "n_contigs"]) == 4
    assert set(bs_df.loc["bin_0001", "members"].split(",")) == set(x_names)
    assert set(bs_df.loc["bin_0002", "members"].split(",")) == set(y_names)


def test_anti_chaining_prevents_bridging_across_gc_diff_or_cov_corr_violations(tmp_path):
    """When A ~ B and B ~ C are individually edge-compatible, A and C must NEVER be chained into one bin
    if (A, C) violates either `max_gc_diff` or `min_cov_corr`."""
    samples = [f"S{i:02d}" for i in range(1, 11)]

    # Case 1: GC bridge A (0.46) ~ B (0.50) ~ C (0.54) with identical base sequence structure & identical coverage!
    # Build B at 50% GC (400 GC + 400 AT); mutate 32 AT->GC to get C (54% GC) and 32 GC->AT to get A (46% GC).
    # Then |GC(A)-GC(B)| = 0.04 <= 0.05, |GC(B)-GC(C)| = 0.04 <= 0.05, TNF(A,B)>0.98, TNF(B,C)>0.98,
    # YET |GC(A)-GC(C)| = 0.08 > 0.05!
    seq_b = list(_markov_genome(555, 800, gc=0.50))
    # Force exact 400 GC / 400 AT in seq_b so the 0.04 steps are exact literals
    gc_pos = [i for i, ch in enumerate(seq_b) if ch in "CG"]
    at_pos = [i for i, ch in enumerate(seq_b) if ch in "AT"]
    while len(gc_pos) > 400:
        p = gc_pos.pop()
        seq_b[p] = "A"
        at_pos.append(p)
    while len(gc_pos) < 400:
        p = at_pos.pop()
        seq_b[p] = "G"
        gc_pos.append(p)

    seq_a = list(seq_b)
    for p in gc_pos[:32]:  # 400 - 32 = 368 / 800 = 0.4600
        seq_a[p] = "A"
    seq_c = list(seq_b)
    for p in at_pos[:32]:  # 400 + 32 = 432 / 800 = 0.5400
        seq_c[p] = "G"

    # Case 2: Coverage bridge D ~ E ~ F with identical sequence composition (GC 0.60, TNF ~ 1.0),
    # where r(D, E) >= 0.90 and r(E, F) >= 0.90, YET r(D, F) < 0.90!
    g_cov = _markov_genome(777, 3000, gc=0.60)
    seq_d, seq_e, seq_f = g_cov[0:800], g_cov[900:1700], g_cov[1800:2600]
    # Construct log1p(RPK) profiles across 10 samples so r(D, E) ~ 0.969 >= 0.90, r(E, F) ~ 0.963 >= 0.90,
    # while r(D, F) ~ 0.868 < 0.90!
    prof_d = [2, 8, 25, 80, 200, 180, 60, 20, 6, 2]
    prof_f = [4, 18, 60, 160, 140, 50, 150, 90, 20, 3]
    prof_e = [
        int(round(np.expm1(0.5 * (np.log1p(d / 0.8) + np.log1p(f / 0.8))) * 0.8))
        for d, f in zip(prof_d, prof_f)
    ]

    shared_prof = [3, 8, 18, 40, 95, 160, 220, 75, 25, 6]
    records = [
        ("gc_A", "".join(seq_a)),
        ("gc_B", "".join(seq_b)),
        ("gc_C", "".join(seq_c)),
        ("cov_D", seq_d),
        ("cov_E", seq_e),
        ("cov_F", seq_f),
    ]
    cat_rows = [(name, len(seq), "unclassified", "", "-", "", "", "") for name, seq in records]
    counts = {
        "gc_A": shared_prof,
        "gc_B": shared_prof,
        "gc_C": shared_prof,
        "cov_D": prof_d,
        "cov_E": prof_e,
        "cov_F": prof_f,
    }
    run_dir = _write_sealed_run(tmp_path / "run_chain", records, cat_rows, counts, samples)
    out_tsv = contig_bins.run_contig_bin(run_dir, tmp_path / "bins_chain")
    mapping, _ = contig_bins.read_contig_bins(out_tsv)

    # Neither {gc_A, gc_C} nor {cov_D, cov_F} may ever share a bin_id!
    assert not (
        "gc_A" in mapping and "gc_C" in mapping and mapping["gc_A"] == mapping["gc_C"]
    ), f"GC anti-chaining violated: {mapping}"
    assert not (
        "cov_D" in mapping and "cov_F" in mapping and mapping["cov_D"] == mapping["cov_F"]
    ), f"Coverage anti-chaining violated: {mapping}"
    # Yet one valid pair in each triad DID form a 2-contig bin!
    bs = pd.read_csv(tmp_path / "bins_chain" / "bin_summary.tsv", sep="\t", keep_default_na=False)
    assert (bs["gc_span"].astype(float) <= 0.05 + 1e-9).all()
    assert (bs["min_pair_cov_corr"].astype(float) >= 0.90 - 1e-9).all()
    assert int((bs["n_contigs"].astype(int) == 2).sum()) == 2


def _sam_record(qname: str, flag: int, rname: str, pos1: int, mapq: int, cigar: str, rnext: str, pnext1: int, seq_len: int = 150) -> str:
    seq = "A" * seq_len
    qual = "I" * seq_len
    return f"{qname}\t{flag}\t{rname}\t{pos1}\t{mapq}\t{cigar}\t{rnext}\t{pnext1}\t0\t{seq}\t{qual}\n"


def test_small_n_guard_blocks_coabundance_only_merges_but_pe_mate_bridges_rescue_scaffold(tmp_path):
    """When N = 4 < 6, perfect co-abundance alone must NOT merge contigs; adding >= 3 high-MAPQ terminal PE mate
    bridges via --bam (.sam and .bam) merges composition-compatible fragments while rejecting bad MAPQ/end-dist/GC."""
    gx = _markov_genome(303, 7000, gc=0.58)
    gy = _markov_genome(404, 4000, gc=0.34)
    samples = ["S1", "S2", "S3", "S4"]  # N = 4 < 6!
    prof = [10, 40, 120, 280]

    records = [
        ("x_left", gx[0:800]),
        ("x_mid", gx[1000:1800]),
        ("x_right", gx[2000:2800]),
        ("x_long_unbridged", gx[2900:6500]),  # 3600 bp contig: internal reads at pos 1800 (>1000 bp from ends) must be ignored!
        ("y_other_gc", gy[0:800]),
    ]
    cat_rows = [(name, len(seq), "unclassified", "", "-", "", "", "") for name, seq in records]
    counts = {name: list(prof) for name, _ in records}
    run_dir = _write_sealed_run(tmp_path / "run_n4", records, cat_rows, counts, samples)

    # 1. Without --bam: N = 4 < 6 -> 0 bins!
    out_no_bam = contig_bins.run_contig_bin(run_dir, tmp_path / "bins_no_bam")
    map_no_bam, _ = contig_bins.read_contig_bins(out_no_bam)
    assert map_no_bam == {}
    bs_no_bam = pd.read_csv(tmp_path / "bins_no_bam" / "bin_summary.tsv", sep="\t", keep_default_na=False)
    assert len(bs_no_bam) == 0

    # 2. Build a SAM file with:
    # - 4 valid high-MAPQ pairs bridging x_left (near 3' end pos 620) <-> x_mid (near 5' start pos 30)
    # - 3 valid high-MAPQ pairs bridging x_mid (near 3' end pos 630) <-> x_right (near 5' start pos 25)
    # - 5 LOW-MAPQ (mapq=4 < 10) pairs between x_left and x_long_unbridged -> must be ignored!
    # - 4 INTERNAL (pos=1800 on 3600 bp x_long_unbridged, >1000 bp from both ends) high-MAPQ pairs -> must be ignored!
    # - 5 valid terminal high-MAPQ pairs between x_left (GC ~0.58) and y_other_gc (GC ~0.34) -> GC/TNF must block!
    sam_lines = ["@HD\tVN:1.6\tSO:unsorted\n"]
    for name, seq in records:
        sam_lines.append(f"@SQ\tSN:{name}\tLN:{len(seq)}\n")
    for k in range(1, 5):
        sam_lines.append(_sam_record(f"pair_lm_{k}/1", 0x1 | 0x40, "x_left", 620 + k, 42, "150M", "x_mid", 30 + k))
        sam_lines.append(_sam_record(f"pair_lm_{k}/2", 0x1 | 0x80 | 0x10, "x_mid", 30 + k, 40, "150M", "x_left", 620 + k))
    for k in range(1, 4):
        sam_lines.append(_sam_record(f"pair_mr_{k}", 0x1 | 0x40, "x_mid", 630 + k, 35, "150M", "x_right", 25 + k))
        sam_lines.append(_sam_record(f"pair_mr_{k}", 0x1 | 0x80 | 0x10, "x_right", 25 + k, 38, "150M", "x_mid", 630 + k))
    for k in range(1, 6):
        sam_lines.append(_sam_record(f"lowq_{k}", 0x1 | 0x40, "x_left", 620, 4, "150M", "x_long_unbridged", 40))
        sam_lines.append(_sam_record(f"lowq_{k}", 0x1 | 0x80 | 0x10, "x_long_unbridged", 40, 4, "150M", "x_left", 620))
    for k in range(1, 5):
        sam_lines.append(_sam_record(f"internal_{k}", 0x1 | 0x40, "x_left", 620, 42, "150M", "x_long_unbridged", 1800))
        sam_lines.append(_sam_record(f"internal_{k}", 0x1 | 0x80 | 0x10, "x_long_unbridged", 1800, 42, "150M", "x_left", 620))
    for k in range(1, 6):
        sam_lines.append(_sam_record(f"chim_{k}", 0x1 | 0x40, "x_left", 610 + k, 42, "150M", "y_other_gc", 20 + k))
        sam_lines.append(_sam_record(f"chim_{k}", 0x1 | 0x80 | 0x10, "y_other_gc", 20 + k, 42, "150M", "x_left", 610 + k))

    sam_path = tmp_path / "bridges.sam"
    sam_path.write_text("".join(sam_lines))

    out_sam = contig_bins.run_contig_bin(run_dir, tmp_path / "bins_sam", bam=[sam_path])
    map_sam, _ = contig_bins.read_contig_bins(out_sam)
    assert map_sam == {"x_left": "bin_0001", "x_mid": "bin_0001", "x_right": "bin_0001"}
    bs_sam = pd.read_csv(tmp_path / "bins_sam" / "bin_summary.tsv", sep="\t", keep_default_na=False).set_index("bin_id")
    assert int(bs_sam.loc["bin_0001", "total_mate_links"]) == 7

    # Also test binary .bam streaming via samtools view when samtools is available
    if shutil.which("samtools") is not None:
        bam_path = tmp_path / "bridges.bam"
        subprocess.run(["samtools", "view", "-bS", "-o", str(bam_path), str(sam_path)], check=True)
        out_bam = contig_bins.run_contig_bin(run_dir, tmp_path / "bins_bam", bam=[bam_path])
        map_bam, _ = contig_bins.read_contig_bins(out_bam)
        assert map_bam == {"x_left": "bin_0001", "x_mid": "bin_0001", "x_right": "bin_0001"}


def test_split_diagnosis_detects_multi_accession_potexvirus_and_protein_like_plus_unmatched_splits(tmp_path):
    """Issue #5 2d & #33: `split_diagnosis.tsv` flags single organisms split across distinct
    reference accessions (e.g. CVX vs PitVX) or across `protein_like` + `unmatched`, without flagging same-bin pairs."""
    g_potex = _markov_genome(808, 4500, gc=0.52)
    g_umbra = _markov_genome(909, 3000, gc=0.43)
    g_other = _markov_genome(999, 2000, gc=0.66)
    samples = [f"S{i:02d}" for i in range(1, 11)]
    potex_prof = [2, 10, 45, 110, 260, 190, 80, 30, 12, 0]
    umbra_prof = [90, 180, 240, 60, 15, 4, 0, 8, 35, 120]
    other_prof = [5, 5, 60, 10, 8, 12, 200, 150, 5, 2]

    records = [
        ("potex_cvx_1", g_potex[0:900]),
        ("potex_cvx_2", g_potex[1100:2000]),
        ("potex_pitvx_1", g_potex[2200:3100]),
        ("umbra_prot", g_umbra[0:900]),
        ("umbra_unmatched", g_umbra[1200:2100]),
        ("unrelated_virus", g_other[0:900]),
    ]
    cat_rows = [
        ("potex_cvx_1", 900, "virus", "virus", "blastn", "NC_001658.2", "NC_001658.2 Cactus virus X, complete genome", 86.5),
        ("potex_cvx_2", 900, "virus", "virus", "blastn", "NC_001658.2", "NC_001658.2 Cactus virus X, complete genome", 87.1),
        ("potex_pitvx_1", 900, "virus", "virus", "blastn", "NC_007448.1", "NC_007448.1 Pitaya virus X, complete genome", 85.4),
        ("umbra_prot", 900, "virus", "virus", "diamond_blastx", "YP_009999.1", "RdRp [Opuntia umbra-like virus]", 54.0),
        ("umbra_unmatched", 900, "unclassified", "", "-", "", "", ""),
        ("unrelated_virus", 900, "virus", "virus", "blastn", "NC_999999.1", "NC_999999.1 Other virus, complete genome", 96.0),
    ]
    counts = {
        "potex_cvx_1": potex_prof,
        "potex_cvx_2": [v + (1 if v else 0) for v in potex_prof],
        "potex_pitvx_1": [int(round(v * 0.97)) for v in potex_prof],
        "umbra_prot": umbra_prof,
        "umbra_unmatched": [int(round(v * 1.03)) for v in umbra_prof],
        "unrelated_virus": other_prof,
    }
    run_dir = _write_sealed_run(tmp_path / "run_split", records, cat_rows, counts, samples)
    contig_bins.run_contig_bin(run_dir, tmp_path / "bins_split")

    sd = pd.read_csv(tmp_path / "bins_split" / "split_diagnosis.tsv", sep="\t", keep_default_na=False)
    pairs = {frozenset((r.contig_a, r.contig_b)): r for r in sd.itertuples(index=False)}

    # Same-accession pair (potex_cvx_1, potex_cvx_2) already lands in one default panel-build bin -> NOT a split!
    assert frozenset(("potex_cvx_1", "potex_cvx_2")) not in pairs
    # Cross-accession potexvirus pairs ARE flagged as multi_reference_hit splits in one split_group!
    assert frozenset(("potex_cvx_1", "potex_pitvx_1")) in pairs
    assert frozenset(("potex_cvx_2", "potex_pitvx_1")) in pairs
    r_potex = pairs[frozenset(("potex_cvx_1", "potex_pitvx_1"))]
    assert r_potex.split_kind == "multi_reference_hit"
    assert r_potex.split_group == pairs[frozenset(("potex_cvx_2", "potex_pitvx_1"))].split_group

    # protein_like + unmatched pair IS flagged as anchored_vs_unmatched!
    assert frozenset(("umbra_prot", "umbra_unmatched")) in pairs
    r_umbra = pairs[frozenset(("umbra_prot", "umbra_unmatched"))]
    assert r_umbra.split_kind == "anchored_vs_unmatched"
    assert r_umbra.split_group != r_potex.split_group
    # Unrelated virus is not paired with anything
    assert all("unrelated_virus" not in p for p in pairs)

    # With --include-protein-like, umbra_prot + umbra_unmatched can also bin together when requested
    out_inc = contig_bins.run_contig_bin(run_dir, tmp_path / "bins_inc_prot", include_protein_like=True)
    map_inc, _ = contig_bins.read_contig_bins(out_inc)
    assert map_inc == {"umbra_prot": "bin_0001", "umbra_unmatched": "bin_0001"}

    # Lumped incompatible contigs placed into the SAME default panel row (e.g. same [Organism] protein_like bin
    # despite wildly incompatible GC 0.30 vs 0.68 and low TNF similarity) are flagged as `lumped_incompatible`!
    g_lo = _markov_genome(111, 2000, gc=0.30)
    g_hi = _markov_genome(222, 2000, gc=0.68)
    lump_recs = [("lump_a", g_lo[:900]), ("lump_b", g_hi[:900])]
    lump_cats = [
        ("lump_a", 900, "virus", "virus", "diamond_blastx", "YP_1.1", "RdRp [Same organism virus]", 55.0),
        ("lump_b", 900, "virus", "virus", "diamond_blastx", "YP_2.1", "Coat [Same organism virus]", 53.0),
    ]
    lump_run = _write_sealed_run(
        tmp_path / "run_lump", lump_recs, lump_cats, {"lump_a": potex_prof, "lump_b": other_prof}, samples
    )
    contig_bins.run_contig_bin(lump_run, tmp_path / "bins_lump")
    sd_lump = pd.read_csv(tmp_path / "bins_lump" / "split_diagnosis.tsv", sep="\t", keep_default_na=False)
    assert len(sd_lump) == 1
    assert sd_lump.loc[0, "split_kind"] == "lumped_incompatible"
    assert sd_lump.loc[0, "split_group"].startswith("lump_")


def test_read_contig_bins_enforces_manifest_seal_and_schema(tmp_path):
    tsv = tmp_path / "contig_bins.tsv"
    tsv.write_text("contig\tbin_id\nc1\tbin_0001\nc2\t\n")
    with pytest.raises(manifest.ManifestError):
        contig_bins.read_contig_bins(tsv)
    manifest.seal(tmp_path, ["contig_bins.tsv"], {"step": "contig-bin"})
    mapping, _ = contig_bins.read_contig_bins(tsv)
    assert mapping == {"c1": "bin_0001"}
    # Tampering after seal must be rejected
    tsv.write_text("contig\tbin_id\nc1\tbin_9999\nc2\t\n")
    with pytest.raises(manifest.ManifestError):
        contig_bins.read_contig_bins(tsv)


def test_define_features_merges_binned_unmatched_contigs_and_preserves_fallback():
    rows = [
        ("u1", 800, "unclassified", "", "-", "", "", ""),
        ("u2", 850, "unclassified", "", "-", "", "", ""),
        ("u3", 750, "unclassified", "", "-", "", "", ""),
        ("u_free", 600, "unclassified", "", "-", "", "", ""),
        ("v1", 1200, "virus", "virus", "blastn", "NC_1.1", "NC_1.1 Test virus 1, complete genome", 98.0),
    ]
    df = pd.DataFrame(rows, columns=CONTIG_CATEGORY_COLS)
    ns = {"virus": "refseq_viral_r999", "virus_protein": "refseq_viral_protein_r999", "protein": "protein_ref_unversioned"}
    clusters = {"u1": 1, "u2": 2, "u3": 3, "u_free": 4}

    # Baseline with contig_bins=None
    feats_base, c2f_base = panel.define_features(df, None, {"virus", "unclassified"}, ns, clusters=clusters)
    assert c2f_base["u1"] == "denovo|cluster_0001|unmatched"
    assert c2f_base["u_free"] == "denovo|cluster_0004|unmatched"

    # With contig_bins (including a protein_like contig co-binned via --include-protein-like)
    rows_inc = [
        *rows,
        ("p_umbra", 900, "virus", "virus", "diamond_blastx", "YP_1.1", "RdRp [Umbra-like virus]", 52.0),
    ]
    df_inc = pd.DataFrame(rows_inc, columns=CONTIG_CATEGORY_COLS)
    cb_map = {"u1": "bin_0001", "u2": "bin_0001", "u3": "bin_0001", "p_umbra": "bin_0001"}
    feats_bin, c2f_bin = panel.define_features(
        df_inc, None, {"virus", "unclassified"}, ns, clusters=clusters, contig_bins=cb_map
    )
    assert c2f_bin["u1"] == c2f_bin["u2"] == c2f_bin["u3"] == c2f_bin["p_umbra"] == "denovo|bin_0001|unmatched"
    assert c2f_bin["u_free"] == "denovo|cluster_0004|unmatched"
    assert c2f_bin["v1"] == "refseq_viral_r999|NC_1.1|same"

    f = feats_bin.set_index("feature_id")
    assert f.loc["denovo|bin_0001|unmatched", "label"] == "unmatched sequence bin 0001"
    assert int(f.loc["denovo|bin_0001|unmatched", "n_contigs"]) == 4
    assert int(f.loc["denovo|bin_0001|unmatched", "total_length"]) == 3300


@pytest.mark.skipif(
    any(shutil.which(t) is None for t in ("bowtie2-build", "seqkit", "blastn", "makeblastdb")),
    reason="panel-build external tools not on PATH",
)
def test_build_panel_integrates_contig_bins_records_provenance_and_rejects_mismatched_run(tmp_path):
    gx = _markov_genome(303, 5500, gc=0.61)
    gy = _markov_genome(222, 3000, gc=0.39)
    samples = [f"S{i:02d}" for i in range(1, 11)]
    prof_x = [4, 15, 45, 120, 240, 190, 70, 25, 10, 2]
    prof_u = [80, 20, 5, 0, 2, 10, 40, 90, 130, 60]

    records = [
        ("x1", gx[0:800]),
        ("x2", gx[1100:1900]),
        ("x3", gx[2200:3000]),
        ("u_solo", gy[0:700]),
    ]
    cat_rows = [(name, len(seq), "unclassified", "", "-", "", "", "") for name, seq in records]
    counts = {
        "x1": prof_x,
        "x2": [v + 1 for v in prof_x],
        "x3": [max(0, v - 1) for v in prof_x],
        "u_solo": prof_u,
    }
    run_dir = _write_sealed_run(tmp_path / "run_panel", records, cat_rows, counts, samples)
    bins_tsv = contig_bins.run_contig_bin(run_dir, tmp_path / "cb_out")

    # 1. Baseline build_panel with contig_bins=None
    p_default = panel.build_panel(
        run_dir,
        tmp_path / "panel_default",
        ["unclassified"],
        [],
        None,
        None,
        None,
        add_reference_genomes=False,
        other_contig_decoy=False,
        threads=2,
        use_run_hosts=False,
        use_run_rrna=False,
    )
    f_def = pd.read_csv(p_default / "features.tsv", sep="\t", keep_default_na=False)
    assert len(f_def) == 4
    prov_def = json.loads((p_default / "provenance.json").read_text())
    assert "contig_bins" not in prov_def["inputs"]
    assert "contig_bins" not in prov_def["parameters"]

    # 2. build_panel with contig_bins=bins_tsv merges x1,x2,x3 into denovo|bin_0001|unmatched and keeps u_solo fallback
    p_binned = panel.build_panel(
        run_dir,
        tmp_path / "panel_binned",
        ["unclassified"],
        [],
        None,
        None,
        None,
        add_reference_genomes=False,
        other_contig_decoy=False,
        threads=2,
        use_run_hosts=False,
        use_run_rrna=False,
        contig_bins=bins_tsv,
    )
    prov_bin = panel.verify_panel(p_binned)
    assert prov_bin["inputs"]["contig_bins"]["sha256"] == manifest.sha256(bins_tsv)
    assert prov_bin["inputs"]["contig_bins"]["path"] == str(bins_tsv.resolve())

    f_bin = pd.read_csv(p_binned / "features.tsv", sep="\t", keep_default_na=False).set_index("feature_id")
    assert set(f_bin.index) == {"denovo|bin_0001|unmatched", "denovo|cluster_0001|unmatched"}
    assert int(f_bin.loc["denovo|bin_0001|unmatched", "n_contigs"]) == 3
    assert int(f_bin.loc["denovo|bin_0001|unmatched", "total_length"]) == 2400
    assert f_bin.loc["denovo|bin_0001|unmatched", "label"] == "unmatched sequence bin 0001"

    s2f = pd.read_csv(p_binned / "seq2feature.tsv", sep="\t", keep_default_na=False).set_index("sequence")
    for cname in ("x1", "x2", "x3"):
        assert s2f.loc[f"contig|{cname}", "feature_or_decoy"] == "denovo|bin_0001|unmatched"
    assert s2f.loc["contig|u_solo", "feature_or_decoy"] == "denovo|cluster_0001|unmatched"

    # 3. Rejects contig_bins.tsv generated from a different contig_category.tsv!
    other_records = [("x1", gx[0:800]), ("x2", gx[1100:1900])]
    other_cats = [("x1", 800, "unclassified", "", "-", "", "", ""), ("x2", 800, "unclassified", "", "-", "", "", "")]
    other_counts = {"x1": prof_x, "x2": prof_x}
    other_run = _write_sealed_run(tmp_path / "other_run", other_records, other_cats, other_counts, samples)
    other_bins = contig_bins.run_contig_bin(other_run, tmp_path / "other_cb")
    with pytest.raises(ValueError, match="another contig table"):
        panel.build_panel(
            run_dir,
            tmp_path / "panel_mismatch",
            ["unclassified"],
            [],
            None,
            None,
            None,
            add_reference_genomes=False,
            other_contig_decoy=False,
            threads=2,
            use_run_hosts=False,
            use_run_rrna=False,
            contig_bins=other_bins,
        )

    # 4. Rejects sealed contig_bins.tsv with matching contig_category.tsv sha256 if it names an unknown contig
    bad_dir = tmp_path / "bad_unknown_cb"
    bad_dir.mkdir()
    bad_tsv = bad_dir / "contig_bins.tsv"
    bad_tsv.write_text("contig\tbin_id\nghost_contig\tbin_0001\n")
    manifest.seal(
        bad_dir,
        ["contig_bins.tsv"],
        {
            "step": "contig-bin",
            "inputs": {
                "contig_category.tsv": {
                    "sha256": manifest.sha256(run_dir / "tables" / "contig_category.tsv"),
                }
            },
        },
    )
    with pytest.raises(ValueError, match="not in"):
        panel.build_panel(
            run_dir,
            tmp_path / "panel_unknown",
            ["unclassified"],
            [],
            None,
            None,
            None,
            add_reference_genomes=False,
            other_contig_decoy=False,
            threads=2,
            use_run_hosts=False,
            use_run_rrna=False,
            contig_bins=bad_tsv,
        )


def test_contig_bin_additional_guards_ambiguous_bases_same_gc_separation_and_low_read_guard(tmp_path):
    """Verify:
    1. Two distinct genomes with the EXACT SAME GC (~62.5%) and identical sample coverage still separate by TNF!
    2. Ambiguous non-ACGT bases ('N') are ignored when computing GC and canonical 4-mers.
    3. Low-coverage contigs (< min_total_reads or < 2 non-zero samples) are never merged by co-abundance alone.
    4. Conflicting nucleotide best_hit accessions are never merged even when forced into eligibility.
    """
    g1 = _markov_genome(303, 4000, gc=0.62)
    g2 = _markov_genome(777, 4000, gc=0.62)
    samples = [f"S{i:02d}" for i in range(1, 11)]
    prof = [3, 12, 35, 95, 190, 210, 80, 25, 8, 1]

    records = [
        ("g1_a", g1[0:800]),
        ("g1_b_with_Ns", "NNNNN" + g1[1000:1400] + "NNNNNN" + g1[1400:1800] + "NNN"),
        ("g2_a", g2[0:800]),
        ("g2_b", g2[1000:1800]),
        ("low_reads_1", g1[2000:2800]),
        ("low_reads_2", g1[2900:3700]),
        ("conflict_hit_1", g1[0:800]),
        ("conflict_hit_2", g1[1000:1800]),
    ]
    cat_rows = [
        ("g1_a", len(records[0][1]), "unclassified", "", "-", "", "", ""),
        ("g1_b_with_Ns", len(records[1][1]), "unclassified", "", "-", "unmatched", "", ""),
        ("g2_a", len(records[2][1]), "unclassified", "", "-", "", "", ""),
        ("g2_b", len(records[3][1]), "unclassified", "", "-", "", "", ""),
        ("low_reads_1", len(records[4][1]), "unclassified", "", "-", "", "", ""),
        ("low_reads_2", len(records[5][1]), "unclassified", "", "-", "", "", ""),
        ("conflict_hit_1", 800, "unclassified", "virus", "blastn", "NC_A.1", "Virus A", 91.0),
        ("conflict_hit_2", 800, "unclassified", "virus", "blastn", "NC_B.1", "Virus B", 91.0),
    ]
    counts = {
        "g1_a": prof,
        "g1_b_with_Ns": [v + 1 for v in prof],
        "g2_a": prof,
        "g2_b": [v + 1 for v in prof],
        # < 20 total reads across samples -> co-abundance guard must prevent merging!
        "low_reads_1": [0, 1, 2, 3, 4, 3, 1, 0, 0, 0],
        "low_reads_2": [0, 1, 2, 3, 4, 3, 1, 0, 0, 0],
        "conflict_hit_1": [0, 200, 10, 0, 5, 80, 10, 190, 60, 2],
        "conflict_hit_2": [0, 202, 11, 0, 5, 81, 10, 192, 59, 2],
    }
    run_dir = _write_sealed_run(tmp_path / "run_extra", records, cat_rows, counts, samples)
    out_tsv = contig_bins.run_contig_bin(run_dir, tmp_path / "bins_extra")
    mapping, _ = contig_bins.read_contig_bins(out_tsv)

    assert mapping.get("g1_a") == mapping.get("g1_b_with_Ns")
    assert mapping.get("g2_a") == mapping.get("g2_b")
    assert mapping["g1_a"] != mapping["g2_a"]
    assert "low_reads_1" not in mapping and "low_reads_2" not in mapping
    assert "conflict_hit_1" not in mapping and "conflict_hit_2" not in mapping


@pytest.mark.skipif(
    any(shutil.which(t) is None for t in ("bowtie2-build", "seqkit", "blastn", "makeblastdb")),
    reason="panel-build external tools not on PATH",
)
def test_cli_contig_bin_and_panel_build_contig_bins_e2e(tmp_path):
    """Top-level CLI `contig-bin` -> `panel-build --contig-bins` works end-to-end and guards against overlap."""
    from unclassified_meta import cli

    gx = _markov_genome(303, 4500, gc=0.60)
    samples = [f"S{i:02d}" for i in range(1, 9)]
    prof_x = [5, 20, 60, 140, 210, 90, 30, 10]
    records = [("c_a", gx[0:850]), ("c_b", gx[1100:1950])]
    cat_rows = [(n, len(s), "unclassified", "", "-", "", "", "") for n, s in records]
    counts = {"c_a": prof_x, "c_b": [v + 1 for v in prof_x]}
    run_dir = _write_sealed_run(tmp_path / "run_cli", records, cat_rows, counts, samples)

    # Overlap with run_dir refused by CLI _guard
    assert cli.main(["contig-bin", "--run", str(run_dir), "-o", str(run_dir)]) != 0

    cb_dir = tmp_path / "cb_cli"
    assert cli.main(["contig-bin", "--run", str(run_dir), "-o", str(cb_dir)]) == 0
    manifest.verify(cb_dir, required=("contig_bins.tsv", "bin_summary.tsv", "split_diagnosis.tsv"))

    pb_dir = tmp_path / "pb_cli"
    assert cli.main([
        "panel-build", "--run", str(run_dir), "--categories", "unclassified",
        "--no-reference-genomes", "--no-host-decoy", "--no-rrna-decoy", "--no-other-contig-decoy",
        "--contig-bins", str(cb_dir), "-t", "2", "-o", str(pb_dir),
    ]) == 0
    f_df = pd.read_csv(pb_dir / "features.tsv", sep="\t", keep_default_na=False).set_index("feature_id")
    assert list(f_df.index) == ["denovo|bin_0001|unmatched"]
    assert int(f_df.loc["denovo|bin_0001|unmatched", "n_contigs"]) == 2






