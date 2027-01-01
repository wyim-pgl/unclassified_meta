"""TDD suite for benchmarks/domain_repro/unhit_and_merge_audit.py (Issues #32 Step 1, #5 2d & 3c)."""
from __future__ import annotations

import pandas as pd
import pytest

from unclassified_meta import io_utils, manifest

from benchmarks.domain_repro import unhit_and_merge_audit as audit


def _make_sealed_run(
    run_dir,
    *,
    contigs: list[tuple[str, str, str, str]],
    contig_counts: dict[str, list[int]],
    samples: list[tuple[str, int, int]],
):
    """Build a sealed `unclassified-meta run` fixture directory.

    contigs: [(contig_id, sequence, category, best_hit), ...]
    contig_counts: {sample: [count_per_contig_in_order]}
    samples: [(sample, total_reads, unclassified_reads), ...]
    """
    run_dir.mkdir(parents=True, exist_ok=True)
    manifest.begin(run_dir, "run")
    (run_dir / "contigs").mkdir(parents=True, exist_ok=True)
    (run_dir / "tables").mkdir(parents=True, exist_ok=True)

    io_utils.write_fasta([(cid, seq) for cid, seq, _, _ in contigs], run_dir / "contigs" / "contigs.fa")

    cat_rows = []
    for cid, seq, cat, hit in contigs:
        cat_rows.append({
            "contig": cid,
            "length": len(seq),
            "category": cat,
            "layer": "-" if cat == "unclassified" else cat,
            "method": "-" if cat == "unclassified" else "blastn",
            "best_hit": hit,
            "best_hit_title": "" if not hit else f"{hit} reference sequence",
            "identity": "" if not hit else 97.5,
            "cover": "" if not hit else 0.95,
            "circular_overlap_bp": 0,
            "circular_unit_len": 0,
            "short_contig": len(seq) < 1000,
            "protein_only": False,
            "reliability_note": "short<1kb" if len(seq) < 1000 else "",
        })
    pd.DataFrame(cat_rows).to_csv(run_dir / "tables" / "contig_category.tsv", sep="\t", index=False)

    cc_df = pd.DataFrame({"contig": [c[0] for c in contigs]})
    for s_name, _, _ in samples:
        cc_df[s_name] = contig_counts[s_name]
    cc_df.to_csv(run_dir / "tables" / "contig_counts.tsv", sep="\t", index=False)

    in_rows = []
    for s_name, tot, uncls in samples:
        in_rows.append({
            "sample": s_name,
            "paired": True,
            "classifier": "centrifuger",
            "total_reads": tot,
            "classified_reads": tot - uncls,
            "low_score_reads": 0,
            "no_hit_reads": uncls,
            "unclassified_reads": uncls,
            "reads_used": uncls,
        })
    pd.DataFrame(in_rows).to_csv(run_dir / "tables" / "input_summary.tsv", sep="\t", index=False)

    manifest.seal(
        run_dir,
        [
            "contigs/contigs.fa",
            "tables/contig_category.tsv",
            "tables/contig_counts.tsv",
            "tables/input_summary.tsv",
        ],
        {"step": "run"},
    )
    return run_dir


def _all_frame_stop_pad(repeats: int) -> str:
    """18-bp cassette with stop codons in all 3 forward frames and all 3 reverse-complement frames.

    Forward:  TAA TAG TGA TTA CTA TCA
      +0: TAA (stop), TAG (stop), TGA (stop), TTA, CTA, TCA
      +1: AAT, AGT, GAT, TAC, TAT, CA... (wait: use explicit 3-frame stops!)
    Let's construct an exact 6-frame stop blocker:
      Forward frames 0, 1, 2 have TAA at offsets 0, 4, 8:
        offset 0: TAA (0..3)
        offset 1: A TAA -> index 1..4 if seq[0]='A', seq[1:4]='TAA':
        Wait: "TAA" (0..3, frame 0) + "A" + "TAA" (4..7, frame 1!) + "A" + "TAA" (8..11, frame 2!) = "TAAATAAATAA" (11 bp)
      And reverse complement of "TAAATAAATAA" is "TTATTTATTTA":
        Put "TTATTTATTTA" right after "A" -> "TAAATAAATAATTATTTATTTA" (22 bp? Check revcomp frames!).
    """
    # Forward block "TAAATAAATAAG" (12 bp, multiple of 3!):
    #   frame 0: TAA (0..3) -> stop!
    #   frame 1: AAA (1..4), TAA (4..7) -> stop!
    #   frame 2: AAT (2..5), AAA (5..8), TAA (8..11) -> stop!
    # Reverse complement block "CTTATTTATTTA" (12 bp, revcomp is "TAAATAAATAAG"!):
    #   In reverse complement of full 24-bp unit "TAAATAAATAAGCTTATTTATTTA",
    #   the sequence is identical to itself (palindrome: revcomp("TAAATAAATAAGCTTATTTATTTA") == "TAAATAAATAAGCTTATTTATTTA"),
    #   so frames -1, -2, -3 ALSO hit TAA within 12 bp!
    return "TAAATAAATAAGCTTATTTATTTA" * repeats


def test_unhit_census_quantifies_contigs_reads_6frame_orfs_and_gate_decision(tmp_path):
    """Issue #32 Step 1: unhit-census computes unhit contig counts, bands, N50, read shares, 6-frame ORFs, and gate."""
    blocker = _all_frame_stop_pad(4)  # 96 bp, stops every 24 bp in all 6 frames -> max accidental ORF < 10 aa
    # Construct an unhit contig >= 1000 bp with ONE intentional 70-aa ORF (ATG + 69 GCT + TAA = 213 bp):
    # Check frames inside (ATG + 69*GCT + TAA):
    # Let's use (ATG + 69 * "GCT" + "TAA"): wait, in other frames "GCT" repeats have no stops for 69 aa!
    # Instead, use codons without stops in frame 0 that DO contain stops in all other 5 frames!
    # Consider repeating codon pair "TTAGAC" (Leu-Asp, 6 bp):
    #   +0: TTA GAC (Leu, Asp) - NO stop!
    #   +1: TAG ACT -> TAG is STOP every 6 bp!
    #   +2: AGA CTT -> no stop yet; add "TCAGAC" (Ser-Asp, 6 bp):
    #       In "TTAGACTCAGAC" (12 bp = 4 aa: Leu-Asp-Ser-Asp):
    #       +0: TTA GAC TCA GAC (L, D, S, D) -> NO stop!
    #       +1: TAG ACT CAG AC. -> TAG (stop at +1)!
    #       +2: AGA CTC AGA C.. -> wait, need a stop at +2: use "GCATGA" -> +2 has TGA? No, TGA is +0!
    #       To put TAA at +2: "..TA A." -> e.g. "GTTAAC" (Val-Asn, 6 bp):
    #         +0: GTT AAC (V, N) -> NO stop!
    #         +1: TTA AC. -> revcomp of TTA is TAA (stop on - strand!)
    #         +2: TAA C.. -> TAA is STOP at +2!
    #         revcomp("GTTAAC") == "GTTAAC" (palindrome!):
    #         -0: GTT AAC (V, N) -> wait, -0 has no stop yet!
    #         Add "CTAGAC" (Leu-Asp, 6 bp):
    #         +0: CTA GAC (L, D) -> NO stop!
    #         +1: TAG AC. -> TAG is STOP at +1!
    #         revcomp("CTAGAC") == "GTCTAG":
    #         On revcomp "GTCTAG":
    #           offset 0: GTC TAG -> TAG is STOP!
    #         What about remaining revcomp frames?
    #           Combine 18-bp motif M = "GTTAACCTAGACTCAGAC" (6 aa in +0: V-N-L-D-S-D):
    #             +0: GTT AAC CTA GAC TCA GAC (no stop)
    #             +1: TTA ACC TAG ACT CAG AC (TAG stop!)
    #             +2: TAA CCT AGA CTC AGA C. (TAA stop!)
    #             revcomp(M) = "GTCTGAGTCTAGGTTAAC" (18 bp, multiple of 3!):
    #             -0: GTC TGA GTC TAG GTT AAC (TGA and TAG stops!)
    #             -1: TCT GAG TCT AGG TTA AC. -> add "TTAAAC" (Leu-Asn): revcomp("TTAAAC") = "GTTTAA" (-0 GTT TAA stop;
    #                 in revcomp offset 1: "TTTAA." no; for revcomp offset 1 stop we want revcomp[1:4] == "TAA",
    #                 so forward has "TTA" ending at len-1, i.e. forward "..TT A." = +1 has TTA! In M, forward[1:4] IS "TTA",
    #                 so revcomp[14:17] IS "TAA", which is offset 14 % 3 == 2 (-2 frame STOP!).
    #                 For revcomp offset 1 (index % 3 == 1, e.g. revcomp[1:4] == "TGA"), forward needs "TCA" at [14:17],
    #                 i.e. forward index 14 (+2 frame) = "TCA": in "GACTCA" (Asp-Ser, 6 bp), forward[0:6] = GAC TCA,
    #                 forward[2:5] = CTC, forward[3:6] = TCA (that's +0!). For forward[1:4] = "TCA", use "ATCAGA" (Ile-Arg):
    #                 +0: ATC AGA (I, R — no stop!)
    #                 revcomp("ATCAGA") = "TCTGAT": offset 2 is TGA; try "GTCAGA" -> "TCTGAC";
    #                 try forward[2:5] == "TCA" -> "GGTCAAC.." wait: 6-bp "ACTCAG"? +0 ACT CAG (T, Q — no stop!):
    #                 forward[2:5] = "TCA", so revcomp("ACTCAG") = "CTGAGT", revcomp[1:4] = "TGA" -> STOP at -1!
    motif_8aa = "GTTAACCTAGACACTCAGAAAGAC"  # 24 bp = 8 aa in +0: GTT AAC CTA GAC ACT CAG AAA GAC (all sense!)
    # Verify:
    #   +0: GTT(V) AAC(N) CTA(L) GAC(D) ACT(T) CAG(Q) AAA(K) GAC(D) -> 8 sense codons
    #   +1: TTA, ACC, TAG(stop!)
    #   +2: TAA(stop!)
    #   revcomp (24 bp): GTC TTT CTG AGT GTC TAG GTT AAC
    #   -0 (offset 0): GTC, TTT, CTG, AGT, GTC, TAG(stop!)
    #   -1 (offset 1): TCT, TTC, TGA(stop!)
    #   -2 (offset 2): CTT, TCT, GAG, TGT, CTA, GGT, TAA(stop!)
    # Every single non-(+0) frame hits an in-frame stop codon every 24 bp (<= 8 aa)!
    orf_80aa = "ATG" + (motif_8aa * 10) + "TAA"  # 1 + 80 = 81 aa in +0 frame, < 10 aa in all other 5 frames!
    unhit_long = blocker + "TAA" + orf_80aa + blocker * 8  # 1113 bp (1000-2999 band), exact 81-aa stop-to-stop ORF
    unhit_short = blocker * 4  # 384 bp (<500 band), 0 ORFs >= 60 aa
    virus_contig = "ATG" + ("GCT" * 200) + "TAA"  # 606 bp classified virus contig (must NOT count in unhit ORFs!)

    run_hi = _make_sealed_run(
        tmp_path / "run_high",
        contigs=[
            ("c_virus_1", virus_contig, "virus", "NC_001234.1"),
            ("c_unhit_1", unhit_long, "unclassified", ""),
            ("c_unhit_2", unhit_short, "unclassified", ""),
        ],
        contig_counts={
            "s1": [400, 150, 50],
            "s2": [500, 200, 100],
        },
        samples=[
            ("s1", 10000, 2000),
            ("s2", 12000, 3000),
        ],
    )
    # Run 2: tiny unhit pool (below both 2.0% unhit read pct and 25 unhit contigs) -> stop_small_unhit_pool
    run_lo = _make_sealed_run(
        tmp_path / "run_low",
        contigs=[
            ("c_virus_only", virus_contig, "virus", "NC_001234.1"),
            ("c_unhit_tiny", unhit_short, "unclassified", ""),
        ],
        contig_counts={
            "s1": [990, 5],
            "s2": [995, 5],
        },
        samples=[
            ("s1", 20000, 5000),
            ("s2", 20000, 5000),
        ],
    )

    sha_hi_before = manifest.sha256(run_hi / "MANIFEST.json")
    sha_lo_before = manifest.sha256(run_lo / "MANIFEST.json")

    outdir = tmp_path / "census_out"
    rc = audit.main([
        "unhit-census",
        "--run", f"cohort_hi={run_hi}",
        "--run", f"cohort_lo={run_lo}",
        "--min-orf-aa", "60",
        "--min-unhit-read-pct", "2.0",
        "--min-unhit-contigs", "25",
        "-o", str(outdir),
    ])
    assert rc == 0

    # Output folder must be properly sealed
    rec = manifest.verify(outdir, required=("unhit_contig_census.tsv", "unhit_contigs_detail.tsv"))
    assert rec["step"] == "unhit-census"

    # Input manifests must remain completely untouched
    assert manifest.sha256(run_hi / "MANIFEST.json") == sha_hi_before
    assert manifest.sha256(run_lo / "MANIFEST.json") == sha_lo_before

    census = pd.read_csv(outdir / "unhit_contig_census.tsv", sep="\t", comment="#").set_index("run_label")
    assert list(census.index) == ["cohort_hi", "cohort_lo"]

    hi = census.loc["cohort_hi"]
    assert int(hi["total_contigs"]) == 3
    assert int(hi["total_assembled_bp"]) == len(virus_contig) + len(unhit_long) + len(unhit_short)
    assert int(hi["total_readback_fragments"]) == 1400
    assert int(hi["total_unclassified_reads"]) == 5000
    assert int(hi["unhit_contigs"]) == 2
    assert int(hi["unhit_bp"]) == len(unhit_long) + len(unhit_short)
    # N50 of [1110, 384]: total = 1494, half = 747 -> first contig 1110 >= 747 -> N50 = 1110
    assert int(hi["unhit_n50"]) == len(unhit_long)
    assert int(hi["unhit_lt_500"]) == 1
    assert int(hi["unhit_500_999"]) == 0
    assert int(hi["unhit_1000_2999"]) == 1
    assert int(hi["unhit_ge_3000"]) == 0
    assert int(hi["unhit_readback_fragments"]) == 500
    assert float(hi["unhit_share_of_assembled_pct"]) == pytest.approx(500.0 / 1400.0 * 100.0)
    assert float(hi["unhit_share_of_unclassified_pct"]) == pytest.approx(500.0 / 5000.0 * 100.0)  # 10.0% >= 2.0%
    assert int(hi["unhit_orfs_ge_min_aa"]) == 1
    assert hi["ml_layer_gate"] == "proceed_to_ml_evidence_eval"

    lo = census.loc["cohort_lo"]
    assert int(lo["unhit_contigs"]) == 1
    assert int(lo["unhit_readback_fragments"]) == 10
    assert float(lo["unhit_share_of_unclassified_pct"]) == pytest.approx(10.0 / 10000.0 * 100.0)  # 0.1% < 2.0%
    assert int(lo["unhit_orfs_ge_min_aa"]) == 0
    assert lo["ml_layer_gate"] == "stop_small_unhit_pool"

    detail = pd.read_csv(outdir / "unhit_contigs_detail.tsv", sep="\t", comment="#")
    assert len(detail) == 3
    d_long = detail[(detail["run_label"] == "cohort_hi") & (detail["contig"] == "c_unhit_1")].iloc[0]
    assert int(d_long["orfs_ge_min_aa"]) == 1
    assert int(d_long["max_orf_aa"]) == 81
    assert int(d_long["readback_fragments"]) == 350


# --- Slice 2: panel-split-audit (Issue #5 2d) ----------------------------------------------------------------------

CFR_HEADER = "readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n"


def _write_dmp_taxonomy(folder):
    """Write minimal NCBI-format nodes.dmp and names.dmp covering viral and bacterial test lineages."""
    folder.mkdir(parents=True, exist_ok=True)
    nodes = folder / "nodes.dmp"
    names = folder / "names.dmp"
    node_rows = [
        ("1", "1", "no rank"),
        ("10239", "1", "superkingdom"),
        ("2956065", "10239", "species"),
        ("3052762", "10239", "species"),
        ("12159", "10239", "species"),
        ("2", "1", "superkingdom"),
        ("135621", "2", "genus"),
        ("317", "135621", "species"),
    ]
    name_rows = [
        ("1", "root"),
        ("10239", "Viruses"),
        ("2956065", "Citrus yellow vein associated virus"),
        ("3052762", "Opuntia potexvirus A"),
        ("12159", "Citrus tristeza virus"),
        ("2", "Bacteria"),
        ("135621", "Pseudomonas"),
        ("317", "Pseudomonas syringae"),
    ]
    nodes.write_text("".join(f"{tid}\t|\t{par}\t|\t{rnk}\t|\n" for tid, par, rnk in node_rows))
    names.write_text("".join(f"{tid}\t|\t{nm}\t|\t\t|\tscientific name\t|\n" for tid, nm in name_rows))
    return nodes, names


def _make_sealed_panel_and_merged_taxa(tmp_path):
    """Build real sealed `panel`, `panel-taxonomy`, `taxa-table`, and `taxa-table --merge-panel` folders."""
    import hashlib
    import json
    from unclassified_meta import panel, panel_taxonomy as ptx, taxa

    nodes, names = _write_dmp_taxonomy(tmp_path / "tax")

    # 1. Sealed panel folder (panel.verify_panel compliant, zero external binary calls)
    panel_dir = tmp_path / "panel"
    (panel_dir / "index").mkdir(parents=True, exist_ok=True)
    seq_cyvav = "ACGT" * 700          # 2800 bp uncollapsed CYVaV-like contig (no hit in panel_targets.cfr.tsv)
    seq_chimera = "ACGT" * 1250       # 5000 bp chimeric contig (only 300 bp = 6% local hit to Opuntia potexvirus A)
    seq_opva_full = "TGCA" * 800      # 3200 bp genuine full-length contig (3000 bp = 93.75% hit to Opuntia potexvirus A)
    seq_denovo = "CGAT" * 150         # 600 bp unmatched de novo cluster

    io_utils.write_fasta(
        [
            ("contig|c_cyvav_like", seq_cyvav),
            ("contig|c_chimera_5kb", seq_chimera),
            ("contig|c_opva_full", seq_opva_full),
            ("contig|c_denovo_1", seq_denovo),
            ("decoy|host:host_plant|chr1", "AAAA" * 100),
        ],
        panel_dir / "panel.fa",
    )

    p_feats = pd.DataFrame([
        {
            "feature_id": "refseq_viral_r220|NC_CYVAV|like",
            "label": "Citrus yellow vein associated virus-like",
            "namespace": "refseq_viral_r220",
            "accession": "NC_CYVAV",
            "identity_class": "like",
            "n_sequences": 1,
            "total_length": len(seq_cyvav),
            "evidence": "blastn",
            "n_contigs": 1,
            "weighted_identity": 82.5,
            "identity_min": 82.5,
            "identity_max": 82.5,
            "mixed_identity": False,
            "reference_included": False,
            "best_hit_title": "NC_CYVAV Citrus yellow vein associated virus, complete genome",
            "parent_feature": "",
            "short_contigs_only": False,
            "circular_candidate": False,
        },
        {
            "feature_id": "refseq_viral_r220|NC_CVX_CHIM|like",
            "label": "Cactus virus X-like",
            "namespace": "refseq_viral_r220",
            "accession": "NC_CVX_CHIM",
            "identity_class": "like",
            "n_sequences": 1,
            "total_length": len(seq_chimera),
            "evidence": "blastn",
            "n_contigs": 1,
            "weighted_identity": 78.0,
            "identity_min": 74.0,
            "identity_max": 96.0,
            "mixed_identity": True,
            "reference_included": False,
            "best_hit_title": "NC_CVX_CHIM Cactus virus X, complete genome",
            "parent_feature": "",
            "short_contigs_only": False,
            "circular_candidate": False,
        },
        {
            "feature_id": "refseq_viral_r220|NC_OPVA|same",
            "label": "Opuntia potexvirus A",
            "namespace": "refseq_viral_r220",
            "accession": "NC_OPVA",
            "identity_class": "same",
            "n_sequences": 1,
            "total_length": len(seq_opva_full),
            "evidence": "blastn",
            "n_contigs": 1,
            "weighted_identity": 98.2,
            "identity_min": 98.2,
            "identity_max": 98.2,
            "mixed_identity": False,
            "reference_included": False,
            "best_hit_title": "NC_OPVA Opuntia potexvirus A, complete genome",
            "parent_feature": "",
            "short_contigs_only": False,
            "circular_candidate": False,
        },
        {
            "feature_id": "denovo|cluster_0001|unmatched",
            "label": "unmatched sequence cluster 0001",
            "namespace": "denovo",
            "accession": "cluster_0001",
            "identity_class": "unmatched",
            "n_sequences": 1,
            "total_length": len(seq_denovo),
            "evidence": "-",
            "n_contigs": 1,
            "weighted_identity": "",
            "identity_min": "",
            "identity_max": "",
            "mixed_identity": False,
            "reference_included": False,
            "best_hit_title": "",
            "parent_feature": "",
            "short_contigs_only": True,
            "circular_candidate": False,
        },
    ], columns=panel.FEATURE_COLUMNS)
    p_feats.to_csv(panel_dir / "features.tsv", sep="\t", index=False)

    s2f = pd.DataFrame([
        ("contig|c_cyvav_like", "refseq_viral_r220|NC_CYVAV|like", "target", "contig"),
        ("contig|c_chimera_5kb", "refseq_viral_r220|NC_CVX_CHIM|like", "target", "contig"),
        ("contig|c_opva_full", "refseq_viral_r220|NC_OPVA|same", "target", "contig"),
        ("contig|c_denovo_1", "denovo|cluster_0001|unmatched", "target", "contig"),
        ("decoy|host:host_plant|chr1", "__decoy__:host:host_plant", "decoy", "decoy"),
    ], columns=["sequence", "feature_or_decoy", "kind", "source"])
    s2f.to_csv(panel_dir / "seq2feature.tsv", sep="\t", index=False)
    pd.DataFrame([{"decoy": "__decoy__:host:host_plant", "source": "host_plant.fa", "n_sequences": 1, "total_length": 400}]).to_csv(
        panel_dir / "decoys.tsv", sep="\t", index=False
    )
    (panel_dir / "index" / "panel.1.bt2").write_bytes(b"BT2_SYNTHETIC_INDEX")

    arts = panel.artifact_identities(panel_dir)
    panel_id = hashlib.sha256(json.dumps(arts, sort_keys=True).encode()).hexdigest()[:32]
    (panel_dir / "provenance.json").write_text(json.dumps({
        "panel_id": panel_id,
        "artifacts": arts,
        "n_features": len(p_feats),
    }, indent=2) + "\n")
    assert panel.verify_panel(panel_dir)["panel_id"] == panel_id

    # 2. Write panel targets FASTA and synthetic Centrifuger calls (`panel_targets.cfr.tsv`)
    targets_fa = ptx.write_fasta(panel_dir, tmp_path / "panel_targets.fa")
    cfr_lines = [CFR_HEADER]
    for qid, seq in io_utils.read_fasta(targets_fa):
        sid = qid.split(":", 1)[1]
        if sid == "contig|c_chimera_5kb":
            # 300 bp hit on 5000 bp contig -> 6% cover (collapses at min_cover=0.0, drops at min_cover>=0.25)
            cfr_lines.append(f"{qid}\tNC_OPVA\t3052762\t900\t0\t300\t{len(seq)}\t1\n")
        elif sid == "contig|c_opva_full":
            # 3000 bp hit on 3200 bp contig -> 93.75% cover (stays assigned across 0.0..0.75)
            cfr_lines.append(f"{qid}\tNC_OPVA\t3052762\t8500\t0\t3000\t{len(seq)}\t1\n")
        else:
            cfr_lines.append(f"{qid}\tunclassified\t0\t0\t0\t0\t{len(seq)}\t1\n")
    panel_cfr = tmp_path / "panel_targets.cfr.tsv"
    panel_cfr.write_text("".join(cfr_lines))

    ptx_dir = tmp_path / "ptx_default"
    ptx_tsv = ptx.build(panel_dir, panel_cfr, nodes, names, ptx_dir, min_cover=0.0)

    # 3. Build real per-read `taxa-table` across 4 samples (s1..s4)
    # Per sample: classified reads for CYVaV (2956065), CTV (12159), OpVA (3052762), P. syringae (317) + unclassified reads
    sample_specs = {
        # sample: (cyvav_bg, ctv_bg, opva_bg, psyr_bg, panel_cyvav, panel_chim, panel_opva, panel_denovo, panel_unmapped)
        "s1": (0, 50, 10, 20, 0, 5, 2, 1, 12),
        "s2": (30, 40, 15, 25, 10, 8, 3, 1, 8),
        "s3": (60, 10, 20, 30, 20, 12, 4, 2, 12),
        "s4": (120, 5, 25, 35, 40, 20, 6, 1, 13),
    }
    cfr_dir = tmp_path / "per_read_cfr"
    cfr_dir.mkdir()
    per_read_map = {}
    for s, sp in sample_specs.items():
        cyvav_bg, ctv_bg, opva_bg, psyr_bg, p_cyv, p_chm, p_opv, p_dnv, p_unm = sp
        n_uncls = p_cyv + p_chm + p_opv + p_dnv + p_unm
        rows = [CFR_HEADER]
        rid = 0
        for tid, cnt in (("2956065", cyvav_bg), ("12159", ctv_bg), ("3052762", opva_bg), ("317", psyr_bg)):
            for _ in range(cnt):
                rid += 1
                rows.append(f"r{rid}\tseq\t{tid}\t400\t0\t150\t150\t1\n")
        for _ in range(n_uncls):
            rid += 1
            rows.append(f"r{rid}\tunclassified\t0\t0\t0\t0\t150\t1\n")
        p_cfr = cfr_dir / f"{s}.cfr.tsv"
        p_cfr.write_text("".join(rows))
        per_read_map[s] = p_cfr

    taxa_dir = tmp_path / "taxa_bg"
    taxa.build_table_from_per_read(per_read_map, taxa_dir, nodes, names, rank="S", assign="lca")

    # 4. Sealed `panel-quant` folder counted on the unclassified reads (exact read reconciliation!)
    qdir = tmp_path / "panel_quant"
    qdir.mkdir()
    manifest.begin(qdir, "panel-quant", name="provenance.json")
    q_counts = pd.DataFrame(
        {
            s: [sample_specs[s][4], sample_specs[s][5], sample_specs[s][6], sample_specs[s][7]]
            for s in sample_specs
        },
        index=[
            "refseq_viral_r220|NC_CYVAV|like",
            "refseq_viral_r220|NC_CVX_CHIM|like",
            "refseq_viral_r220|NC_OPVA|same",
            "denovo|cluster_0001|unmatched",
        ],
    )
    q_counts.index.name = "feature_id"
    q_counts.to_csv(qdir / "counts.tsv", sep="\t")
    p_feats.to_csv(qdir / "features.tsv", sep="\t", index=False)

    q_led_rows = []
    for s, sp in sample_specs.items():
        assigned = sp[4] + sp[5] + sp[6] + sp[7]
        unmapped = sp[8]
        q_led_rows.append({
            "sample": s,
            "input_fragments": assigned + unmapped,
            "assigned_to_features": assigned,
            "unmapped": unmapped,
        })
    pd.DataFrame(q_led_rows).to_csv(qdir / "ledger.tsv", sep="\t", index=False)
    panel.write_quant_provenance(
        qdir,
        {
            "step": "panel-quant",
            "reads_scope": "unclassified",
            "ambiguous": "ledger",
            "panel": {"panel_id": panel_id, "path": str(panel_dir)},
        },
    )

    # 5. Run real `taxa.merge_with_panel(..., panel_taxonomy=ptx_tsv)`
    merged_dir = tmp_path / "merged_taxa"
    taxa.merge_with_panel(
        taxa_dir,
        qdir / "counts.tsv",
        qdir / "features.tsv",
        merged_dir,
        panel_taxonomy=ptx_tsv,
        nodes=nodes,
        names=names,
    )
    return panel_dir, merged_dir, panel_cfr, nodes, names


def test_panel_split_audit_detects_cyvav_dual_row_and_5kb_short_hit_chimera(tmp_path):
    """Issue #5 2d: detects CYVaV-like + CYVaV split representation and 5 kb 6%-cover chimeric collapse."""
    panel_dir, merged_dir, panel_cfr, nodes, names = _make_sealed_panel_and_merged_taxa(tmp_path)

    merged_sha_before = manifest.sha256(merged_dir / "MANIFEST.json")
    panel_sha_before = manifest.sha256(panel_dir / "provenance.json")

    outdir = tmp_path / "split_audit_out"
    rc = audit.main([
        "panel-split-audit",
        "--merged-taxa", str(merged_dir),
        "--panel", str(panel_dir),
        "--panel-classified", str(panel_cfr),
        "--nodes", str(nodes),
        "--names", str(names),
        "--cover-grid", "0.0,0.25,0.50,0.75",
        "-o", str(outdir),
    ])
    assert rc == 0

    rec = manifest.verify(
        outdir,
        required=("panel_split_candidates.tsv", "large_collapse_audit.tsv", "cover_sensitivity_grid.tsv"),
    )
    assert rec["step"] == "panel-split-audit"

    # Input folders must remain completely untouched
    assert manifest.sha256(merged_dir / "MANIFEST.json") == merged_sha_before
    assert manifest.sha256(panel_dir / "provenance.json") == panel_sha_before

    # 1. Check split candidate detection (CYVaV-like uncollapsed panel row vs CYVaV background species row)
    splits = pd.read_csv(outdir / "panel_split_candidates.tsv", sep="\t", comment="#")
    assert len(splits) == 1
    sp_row = splits.iloc[0]
    assert sp_row["panel_feature_id"] == "refseq_viral_r220|NC_CYVAV|like"
    assert sp_row["background_feature_id"] == "taxid|2956065|S"
    assert sp_row["background_label"] == "Citrus yellow vein associated virus"
    assert float(sp_row["panel_total_reads"]) == pytest.approx(70.0)       # 0 + 10 + 20 + 40
    assert float(sp_row["background_total_reads"]) == pytest.approx(210.0)  # 0 + 30 + 60 + 120
    assert float(sp_row["pearson_r"]) == pytest.approx(1.0, abs=1e-6)

    # 2. Check large_collapse_audit.tsv (>= 3000 bp or mixed_identity == True among collapsed features)
    large = pd.read_csv(outdir / "large_collapse_audit.tsv", sep="\t", comment="#").set_index("feature_id")
    assert set(large.index) == {
        "refseq_viral_r220|NC_CVX_CHIM|like",
        "refseq_viral_r220|NC_OPVA|same",
    }
    chim_large = large.loc["refseq_viral_r220|NC_CVX_CHIM|like"]
    assert int(chim_large["assembled_length_bp"]) == 5000
    assert bool(chim_large["mixed_identity"]) is True
    assert bool(chim_large["cover_sensitive"]) is True
    assert float(chim_large["first_drop_or_change_cover"]) == pytest.approx(0.25)

    opva_large = large.loc["refseq_viral_r220|NC_OPVA|same"]
    assert int(opva_large["assembled_length_bp"]) == 3200
    assert bool(opva_large["cover_sensitive"]) is False

    # 3. Check cover_sensitivity_grid.tsv pinpoints the 5 kb chimera (6% cover) dropping out at min_cover >= 0.25
    grid = pd.read_csv(outdir / "cover_sensitivity_grid.tsv", sep="\t", comment="#", dtype={"grid_taxid": str},
                       keep_default_na=False)
    chim_grid = grid[grid["feature_id"] == "refseq_viral_r220|NC_CVX_CHIM|like"].sort_values("min_cover")
    assert list(chim_grid["min_cover"].astype(float)) == [0.0, 0.25, 0.50, 0.75]

    c0 = chim_grid.iloc[0]
    assert c0["grid_status"] == "assigned"
    assert c0["grid_taxid"] == "3052762"
    assert float(c0["mean_hit_cover"]) == pytest.approx(0.06, abs=1e-4)
    assert str(c0["dropped_from_collapsed"]).lower() == "false"

    for idx in (1, 2, 3):
        cx = chim_grid.iloc[idx]
        assert cx["grid_status"] == "unclassified"
        assert cx["grid_taxid"] == ""
        assert str(cx["dropped_from_collapsed"]).lower() == "true"
        assert str(cx["chimera_suspect"]).lower() == "true"


# --- Slice 3: mi-dof-audit (Issue #5 3c) ---------------------------------------------------------------------------


def _make_sealed_da_imputations_dir(da_dir):
    """Build a sealed `da --imputations` directory with M=5 per-imputation ANCOM-BC2 fits + real `combine_imputations`."""
    import numpy as np
    from unclassified_meta import da, em

    da_dir.mkdir(parents=True, exist_ok=True)
    (da_dir / "imputations").mkdir(parents=True, exist_ok=True)
    manifest.begin(da_dir, "da")

    term = "conditionmacho"
    m_imp = 5
    fids = ["f_small_n", "f_high_fmi", "f_both", "f_well_powered", "f_untestable"]
    labels = [
        "Small-n identical feature",
        "High-FMI ambiguous taxon",
        "Small-n and high-FMI taxon",
        "Well-powered stable taxon",
        "Saturated untestable taxon",
    ]

    lfc_by_m = [
        # [f_small_n, f_high_fmi, f_both, f_well_powered, f_untestable]
        [1.80, 0.60, 0.60, 1.48, 3.20],
        [1.80, 1.00, 1.00, 1.49, 3.20],
        [1.80, 1.40, 1.40, 1.50, 3.20],
        [1.80, 1.80, 1.80, 1.51, 3.20],
        [1.80, 2.20, 2.20, 1.52, 3.20],
    ]
    se_vec = [0.45, 0.25, 0.25, 0.30, 0.40]
    true_dofs = [12.0, 45.0, 10.0, 45.0, None]  # None -> ANCOM-BC2 saturated dof=0 fill (p=1.0 with W != 0)

    imp_frames = []
    imp_rel_names = []
    for m_idx in range(m_imp):
        lfcs = np.asarray(lfc_by_m[m_idx], dtype=float)
        ses = np.asarray(se_vec, dtype=float)
        ws = lfcs / ses
        ps = []
        for w_val, dof_val in zip(ws, true_dofs):
            if dof_val is None:
                ps.append(1.0)
            else:
                ps.append(em.two_sided_p(float(w_val), float(dof_val)))
        ps_arr = np.asarray(ps, dtype=float)
        qs_arr = da.p_adjust(ps_arr, "BH")
        df_m = pd.DataFrame({
            "feature_id": fids,
            "label": labels,
            "identity_class": ["taxon"] * len(fids),
            "lfc_(Intercept)": 0.0,
            "se_(Intercept)": 0.5,
            f"lfc_{term}": lfcs,
            f"se_{term}": ses,
            f"W_{term}": ws,
            f"p_{term}": ps_arr,
            f"q_{term}": qs_arr,
            f"diff_{term}": ["TRUE" if q < 0.05 and d is not None else "FALSE" for q, d in zip(qs_arr, true_dofs)],
            f"passed_ss_{term}": ["TRUE"] * len(fids),
            f"diff_robust_{term}": ["TRUE" if q < 0.05 and d is not None else "FALSE" for q, d in zip(qs_arr, true_dofs)],
        })
        imp_frames.append(df_m)
        rel = f"imputations/ancombc2_results_{m_idx + 1:03d}.tsv"
        with open(da_dir / rel, "w", encoding="utf-8") as fh:
            fh.write("# ANCOM-BC2 synthetic imputation fit\n")
            df_m.to_csv(fh, sep="\t", index=False)
        imp_rel_names.append(rel)

    # Expected-count primary fit + real `da.combine_imputations`
    with open(da_dir / "ancombc2_results.tsv", "w", encoding="utf-8") as fh:
        fh.write("# ANCOM-BC2 primary expected-counts fit\n")
        imp_frames[2].to_csv(fh, sep="\t", index=False)

    combined, _ = da.combine_imputations(imp_frames, alpha=0.05, method="BH")
    with open(da_dir / "mi_results.tsv", "w", encoding="utf-8") as fh:
        fh.write("# ANCOM-BC2 pooled MI results\n")
        combined.to_csv(fh, sep="\t", index=False)

    manifest.seal(
        da_dir,
        ["ancombc2_results.tsv", "mi_results.tsv", *imp_rel_names],
        {"step": "da", "imputations": m_imp},
    )
    return da_dir, imp_frames, combined


def test_mi_dof_audit_separates_small_complete_dof_from_high_fmi_and_matches_rubin(tmp_path):
    """Issue #5 3c: recovers nu_com, U, B, r, FMI, Barnard-Rubin df, and small_df_cause, matching em.rubin to 1e-6."""
    from unclassified_meta import em

    da_dir, _, combined = _make_sealed_da_imputations_dir(tmp_path / "da_mi")
    da_sha_before = manifest.sha256(da_dir / "MANIFEST.json")

    outdir = tmp_path / "mi_dof_out"
    rc = audit.main([
        "mi-dof-audit",
        "--da-dir", str(da_dir),
        "-o", str(outdir),
    ])
    assert rc == 0

    rec = manifest.verify(outdir, required=("mi_dof_audit.tsv", "mi_dof_summary.tsv"))
    assert rec["step"] == "mi-dof-audit"
    assert manifest.sha256(da_dir / "MANIFEST.json") == da_sha_before

    df = pd.read_csv(outdir / "mi_dof_audit.tsv", sep="\t", comment="#").set_index("feature_id")
    mi = combined.set_index("feature_id")

    # 1. Small-n feature: nu_com = 12, FMI = 0 -> Barnard-Rubin ceiling 12 * 13 / 15 = 10.4
    r_sn = df.loc["f_small_n"]
    assert r_sn["status"] == "pooled"
    assert float(r_sn["nu_com_median"]) == pytest.approx(12.0, rel=1e-5)
    assert float(r_sn["fmi"]) == pytest.approx(0.0, abs=1e-12)
    assert float(r_sn["between_var_b"]) == pytest.approx(0.0, abs=1e-12)
    assert float(r_sn["within_var_u"]) == pytest.approx(0.45 ** 2, abs=1e-9)
    assert float(r_sn["nu_obs_ceiling_zero_fmi"]) == pytest.approx(12.0 * 13.0 / 15.0, rel=1e-5)
    assert float(r_sn["df_barnard_rubin"]) == pytest.approx(10.4, abs=1e-5)
    assert r_sn["small_df_cause"] == "small_complete_data_dof"
    assert bool(r_sn["agrees_with_mi_results"]) is True

    # 2. High-FMI feature: nu_com = 45, FMI > 0.6 -> high_assignment_uncertainty_fmi
    r_hi = df.loc["f_high_fmi"]
    est_hi = [[0.60, 1.00, 1.40, 1.80, 2.20]]
    se_hi = [[0.25] * 5]
    ref_rubin = em.rubin(est_hi, se_hi, df_complete=[45.0])
    assert float(r_hi["nu_com_median"]) == pytest.approx(45.0, rel=1e-5)
    assert float(r_hi["fmi"]) > 0.6
    assert float(r_hi["fmi"]) == pytest.approx(float(ref_rubin["fmi_between"][0]), abs=1e-6)
    assert float(r_hi["df_barnard_rubin"]) == pytest.approx(float(ref_rubin["df"][0]), abs=1e-5)
    assert float(r_hi["df_barnard_rubin"]) == pytest.approx(float(mi.loc["f_high_fmi", "df_conditionmacho"]), abs=1e-6)
    assert float(r_hi["p_pooled"]) == pytest.approx(float(ref_rubin["p"][0]), abs=1e-6)
    assert r_hi["small_df_cause"] == "high_assignment_uncertainty_fmi"
    assert bool(r_hi["agrees_with_mi_results"]) is True

    # 3. Both small-n (nu_com = 10) and high FMI (> 0.6)
    r_both = df.loc["f_both"]
    assert float(r_both["nu_com_median"]) == pytest.approx(10.0, rel=1e-5)
    assert float(r_both["fmi"]) > 0.6
    assert r_both["small_df_cause"] == "both_small_n_and_high_fmi"
    assert bool(r_both["agrees_with_mi_results"]) is True

    # 4. Well-powered feature (nu_com = 45, FMI ~ 0.0033)
    r_wp = df.loc["f_well_powered"]
    assert float(r_wp["fmi"]) < 0.01
    assert float(r_wp["df_barnard_rubin"]) > 35.0
    assert r_wp["small_df_cause"] == "well_powered"
    assert bool(r_wp["agrees_with_mi_results"]) is True

    # 5. Untestable saturated feature
    r_ut = df.loc["f_untestable"]
    assert r_ut["status"] == "untestable"
    assert int(r_ut["n_fits"]) == 0
    assert int(r_ut["n_untestable"]) == 5
    assert float(r_ut["p_pooled"]) == 1.0
    assert bool(r_ut["agrees_with_mi_results"]) is True

    # Summary table check
    summ = pd.read_csv(outdir / "mi_dof_summary.tsv", sep="\t", comment="#")
    assert len(summ) == 1
    srow = summ.iloc[0]
    assert srow["term"] == "conditionmacho"
    assert int(srow["n_features_total"]) == 5
    assert int(srow["n_pooled"]) == 4
    assert int(srow["n_untestable"]) == 1
    assert int(srow["n_small_complete_data_dof"]) == 1
    assert int(srow["n_high_assignment_uncertainty_fmi"]) == 1
    assert int(srow["n_both_small_n_and_high_fmi"]) == 1
    assert int(srow["n_well_powered"]) == 1
    assert bool(srow["all_agree_with_mi_results"]) is True


# --- Slice 4: Seal safety, overlap refusal, stale cleanup, and edge cases ------------------------------------------


def test_unhit_census_atg_mode_contig_threshold_gate_and_overlap_refusal(tmp_path):
    """Verifies stop_to_stop vs atg_to_stop ORF counting, contig-count gate trigger, and overlap/tamper rejection."""
    motif_8aa = "GTTAACCTAGACACTCAGAAAGAC"  # 8 sense codons in +0, stops every <= 8 aa in all other 5 frames
    blocker = _all_frame_stop_pad(2)
    # Contig A: 5'-truncated 64-aa sense run WITHOUT any ATG codon, terminated by TAA -> 1 stop-to-stop ORF, 0 ATG ORFs
    no_atg_64aa = (motif_8aa * 8) + "TAA" + blocker * 4
    # Contig B: ATG + 64-aa sense run + TAA -> 1 stop-to-stop ORF AND 1 ATG..stop ORF
    with_atg_65aa = blocker + "TAA" + "ATG" + (motif_8aa * 8) + "TAA" + blocker * 3
    # Contig C: >= 3000 bp unhit contig of pure stop blockers (0 ORFs >= 60 aa, tests >=3000 band)
    huge_noncoding = _all_frame_stop_pad(130)  # 3120 bp >= 3000

    run_dir = _make_sealed_run(
        tmp_path / "run_modes",
        contigs=[
            ("c_no_atg", no_atg_64aa, "unclassified", ""),
            ("c_with_atg", with_atg_65aa, "unclassified", ""),
            ("c_3kb_nc", huge_noncoding, "unclassified", ""),
        ],
        contig_counts={"s1": [2, 2, 2]},
        samples=[("s1", 50000, 10000)],  # 6 / 10000 = 0.06% < 2.0%, but 3 contigs >= min_unhit_contigs=3!
    )

    # 1. Output-input overlap must be refused before modifying anything
    sha_before = manifest.sha256(run_dir / "MANIFEST.json")
    with pytest.raises(ValueError, match="overlaps input directory"):
        audit.run_unhit_census([("r1", run_dir)], run_dir / "nested_out")
    assert manifest.sha256(run_dir / "MANIFEST.json") == sha_before

    # 2. stop_to_stop finds 2 ORFs; gate triggers on contig count alone (3 >= 3 despite 0.06% < 2.0%)
    out_stop = tmp_path / "out_stop"
    audit.run_unhit_census(
        [("r1", run_dir)],
        out_stop,
        min_orf_aa=60,
        min_unhit_read_pct=2.0,
        min_unhit_contigs=3,
        orf_mode="stop_to_stop",
    )
    c_stop = pd.read_csv(out_stop / "unhit_contig_census.tsv", sep="\t", comment="#").iloc[0]
    assert int(c_stop["unhit_orfs_ge_min_aa"]) == 2
    assert int(c_stop["unhit_atg_orfs_ge_min_aa"]) == 1
    assert int(c_stop["unhit_ge_3000"]) == 1
    assert c_stop["ml_layer_gate"] == "proceed_to_ml_evidence_eval"
    assert c_stop["gate_reason"] == "meets_contig_threshold"

    # 3. atg_to_stop mode reports only the ATG-initiated ORF as unhit_orfs_ge_min_aa
    out_atg = tmp_path / "out_atg"
    audit.run_unhit_census(
        [("r1", run_dir)],
        out_atg,
        min_orf_aa=60,
        min_unhit_read_pct=2.0,
        min_unhit_contigs=5,
        orf_mode="atg_to_stop",
    )
    c_atg = pd.read_csv(out_atg / "unhit_contig_census.tsv", sep="\t", comment="#").iloc[0]
    assert int(c_atg["unhit_orfs_ge_min_aa"]) == 1
    assert c_atg["ml_layer_gate"] == "stop_small_unhit_pool"

    # 4. Tampering with a sealed run table after sealing raises ManifestError
    (run_dir / "tables" / "contig_counts.tsv").write_text("contig\ts1\nc_no_atg\t999\n")
    with pytest.raises(manifest.ManifestError):
        audit.run_unhit_census([("r1", run_dir)], tmp_path / "out_tampered")


def test_panel_split_audit_stale_cleanup_above_rank_match_and_bad_reconciliation(tmp_path):
    """Verifies stale cover_sensitivity_grid.tsv cleanup, above_rank + protein_like matching, and reconciliation check."""
    panel_dir, merged_dir, panel_cfr, nodes, names = _make_sealed_panel_and_merged_taxa(tmp_path)
    outdir = tmp_path / "split_rerun"

    # First run WITH --panel-classified writes cover_sensitivity_grid.tsv
    audit.run_panel_split_audit(
        merged_dir,
        panel_dir,
        outdir,
        panel_classified=panel_cfr,
        nodes=nodes,
        names=names,
    )
    assert (outdir / "cover_sensitivity_grid.tsv").is_file()
    user_note = outdir / "reviewer_note.txt"
    user_note.write_text("keep me\n")

    # Second run WITHOUT --panel-classified (only --nodes/--names) removes stale cover_sensitivity_grid.tsv
    # while keeping unrelated user files intact!
    written2 = audit.run_panel_split_audit(
        merged_dir,
        panel_dir,
        outdir,
        nodes=nodes,
        names=names,
    )
    assert "cover_sensitivity_grid.tsv" not in written2
    assert not (outdir / "cover_sensitivity_grid.tsv").exists()
    assert user_note.read_text() == "keep me\n"
    rec2 = manifest.verify(outdir, required=("panel_split_candidates.tsv", "large_collapse_audit.tsv"))
    assert "cover_sensitivity_grid.tsv" not in rec2["artifacts"]

    # Corrupt reconciliation status in a resealed copy of merged_dir -> must raise ValueError
    bad_merged = tmp_path / "bad_merged"
    import shutil
    shutil.copytree(merged_dir, bad_merged)
    rec_df = pd.read_csv(bad_merged / "reconciliation.tsv", sep="\t", dtype=str, keep_default_na=False)
    rec_df.loc[0, "status"] = "MISMATCH"
    rec_df.to_csv(bad_merged / "reconciliation.tsv", sep="\t", index=False)
    old_rec = manifest.verify(merged_dir)
    manifest.seal(bad_merged, list(old_rec["artifacts"].keys()), {"step": "taxa-table --merge-panel"})

    with pytest.raises(ValueError, match="reconciliation status != 'ok'"):
        audit.run_panel_split_audit(bad_merged, panel_dir, tmp_path / "bad_recon_out")


def test_mi_dof_audit_explicit_dof_column_and_disagreement_detection(tmp_path):
    """Verifies explicit dof_<term> support and rejection when mi_results.tsv disagrees with per-fit pooling."""
    import shutil

    da_dir, _, _ = _make_sealed_da_imputations_dir(tmp_path / "da_base")

    # 1. Copy and add explicit `dof_conditionmacho` column to each imputation fit
    da_exp = tmp_path / "da_explicit_dof"
    shutil.copytree(da_dir, da_exp)
    rec_orig = manifest.verify(da_dir)
    for rel in sorted(rec_orig["artifacts"]):
        if rel.startswith("imputations/ancombc2_results_"):
            p = da_exp / rel
            df_m = pd.read_csv(p, sep="\t", comment="#")
            df_m["dof_conditionmacho"] = [12.0, 45.0, 10.0, 45.0, 0.0]
            df_m.to_csv(p, sep="\t", index=False)
    manifest.seal(da_exp, list(rec_orig["artifacts"]), {"step": "da", "imputations": 5})

    out_exp = tmp_path / "mi_exp_out"
    audit.run_mi_dof_audit(da_exp, out_exp)
    adf = pd.read_csv(out_exp / "mi_dof_audit.tsv", sep="\t", comment="#").set_index("feature_id")
    assert adf.loc["f_small_n", "dof_source"] == "explicit_column"
    assert float(adf.loc["f_small_n", "nu_com_median"]) == pytest.approx(12.0)
    assert bool(adf["agrees_with_mi_results"].all()) is True

    # 2. Perturb `df_conditionmacho` in mi_results.tsv and reseal -> mi-dof-audit must catch numerical disagreement!
    da_bad = tmp_path / "da_bad_mi"
    shutil.copytree(da_dir, da_bad)
    mi_df = pd.read_csv(da_bad / "mi_results.tsv", sep="\t", comment="#")
    mi_df.loc[mi_df["feature_id"] == "f_small_n", "df_conditionmacho"] = 12.0  # wrong: omits Barnard-Rubin 10.4 cap!
    mi_df.to_csv(da_bad / "mi_results.tsv", sep="\t", index=False)
    manifest.seal(da_bad, list(rec_orig["artifacts"]), {"step": "da", "imputations": 5})

    with pytest.raises(ValueError, match="disagrees with recomputed Rubin/Barnard-Rubin"):
        audit.run_mi_dof_audit(da_bad, tmp_path / "mi_bad_out")


def test_panel_split_audit_protein_like_and_above_rank_genus_matches_plus_cli_subprocess(tmp_path):
    """Verifies protein_like and above_rank panel rows match genus/species background rows, plus standalone CLI execution."""
    import hashlib
    import json
    import subprocess
    import sys
    from unclassified_meta import panel, panel_taxonomy as ptx, taxa

    nodes, names = _write_dmp_taxonomy(tmp_path / "tax")

    panel_dir = tmp_path / "panel_bact"
    (panel_dir / "index").mkdir(parents=True, exist_ok=True)
    io_utils.write_fasta(
        [
            ("contig|c_prot", "ACGT" * 250),
            ("contig|c_genus", "TGCA" * 300),
        ],
        panel_dir / "panel.fa",
    )
    p_feats = pd.DataFrame([
        {
            "feature_id": "protein_ref_unversioned|org:Pseudomonas_fluorescens|protein_like",
            "label": "Pseudomonas fluorescens-like (protein only)",
            "namespace": "protein_ref_unversioned",
            "accession": "org:Pseudomonas_fluorescens",
            "identity_class": "protein_like",
            "n_sequences": 1,
            "total_length": 1000,
            "evidence": "diamond_blastx (WP_001)",
            "n_contigs": 1,
            "weighted_identity": "",
            "identity_min": "",
            "identity_max": "",
            "mixed_identity": False,
            "reference_included": False,
            "best_hit_title": "WP_001 hypothetical protein [Pseudomonas fluorescens]",
            "parent_feature": "",
            "short_contigs_only": False,
            "circular_candidate": False,
        },
        {
            "feature_id": "centrifuger_taxid|taxid:135621|centrifuger",
            "label": "Unidentified gammaproteobacterium (Centrifuger contig assignment)",
            "namespace": "centrifuger_taxid",
            "accession": "taxid:135621",
            "identity_class": "centrifuger",
            "n_sequences": 1,
            "total_length": 1200,
            "evidence": "centrifuger",
            "n_contigs": 1,
            "weighted_identity": "",
            "identity_min": "",
            "identity_max": "",
            "mixed_identity": False,
            "reference_included": False,
            "best_hit_title": "Pseudomonas",
            "parent_feature": "",
            "short_contigs_only": False,
            "circular_candidate": False,
        },
    ], columns=panel.FEATURE_COLUMNS)
    p_feats.to_csv(panel_dir / "features.tsv", sep="\t", index=False)
    pd.DataFrame([
        ("contig|c_prot", "protein_ref_unversioned|org:Pseudomonas_fluorescens|protein_like", "target", "contig"),
        ("contig|c_genus", "centrifuger_taxid|taxid:135621|centrifuger", "target", "contig"),
    ], columns=["sequence", "feature_or_decoy", "kind", "source"]).to_csv(
        panel_dir / "seq2feature.tsv", sep="\t", index=False
    )
    pd.DataFrame(columns=["decoy", "source", "n_sequences", "total_length"]).to_csv(
        panel_dir / "decoys.tsv", sep="\t", index=False
    )
    (panel_dir / "index" / "panel.1.bt2").write_bytes(b"BT2")
    arts = panel.artifact_identities(panel_dir)
    panel_id = hashlib.sha256(json.dumps(arts, sort_keys=True).encode()).hexdigest()[:32]
    (panel_dir / "provenance.json").write_text(json.dumps({"panel_id": panel_id, "artifacts": arts}) + "\n")

    # c_genus gets genus taxID 135621 (Pseudomonas, above species rank S -> status == "above_rank" in collapsed.tsv!)
    tfa = ptx.write_fasta(panel_dir, tmp_path / "t.fa")
    cfr_lines = [CFR_HEADER]
    for qid, seq in io_utils.read_fasta(tfa):
        sid = qid.split(":", 1)[1]
        if sid == "contig|c_genus":
            cfr_lines.append(f"{qid}\tNZ_1\t135621\t700\t0\t900\t{len(seq)}\t1\n")
        else:
            cfr_lines.append(f"{qid}\tunclassified\t0\t0\t0\t0\t{len(seq)}\t1\n")
    pcfr = tmp_path / "p.cfr.tsv"
    pcfr.write_text("".join(cfr_lines))
    ptx_tsv = ptx.build(panel_dir, pcfr, nodes, names, tmp_path / "ptx_bact")

    cfr_dir = tmp_path / "reads_cfr"
    cfr_dir.mkdir()
    per_read = {}
    for idx, s in enumerate(("s1", "s2", "s3"), 1):
        lines = [CFR_HEADER]
        for r_i in range(idx * 10):
            lines.append(f"r_bg_{r_i}\tNZ_PS\t317\t400\t0\t150\t150\t1\n")
        for r_i in range(idx * 5):
            lines.append(f"r_un_{r_i}\tunclassified\t0\t0\t0\t0\t150\t1\n")
        fp = cfr_dir / f"{s}.cfr.tsv"
        fp.write_text("".join(lines))
        per_read[s] = fp

    tdir = tmp_path / "taxa_bact"
    taxa.build_table_from_per_read(per_read, tdir, nodes, names, rank="S")

    qdir = tmp_path / "q_bact"
    qdir.mkdir()
    manifest.begin(qdir, "panel-quant", name="provenance.json")
    qc = pd.DataFrame(
        {"s1": [2, 3], "s2": [4, 6], "s3": [6, 9]},
        index=[
            "protein_ref_unversioned|org:Pseudomonas_fluorescens|protein_like",
            "centrifuger_taxid|taxid:135621|centrifuger",
        ],
    )
    qc.index.name = "feature_id"
    qc.to_csv(qdir / "counts.tsv", sep="\t")
    p_feats.to_csv(qdir / "features.tsv", sep="\t", index=False)
    pd.DataFrame([
        {"sample": "s1", "input_fragments": 5, "assigned_to_features": 5},
        {"sample": "s2", "input_fragments": 10, "assigned_to_features": 10},
        {"sample": "s3", "input_fragments": 15, "assigned_to_features": 15},
    ]).to_csv(qdir / "ledger.tsv", sep="\t", index=False)
    panel.write_quant_provenance(qdir, {"reads_scope": "unclassified", "panel": {"panel_id": panel_id}})

    mdir = tmp_path / "merged_bact"
    taxa.merge_with_panel(tdir, qdir / "counts.tsv", qdir / "features.tsv", mdir, panel_taxonomy=ptx_tsv,
                          nodes=nodes, names=names)

    # Overlap checks for panel-split-audit
    with pytest.raises(ValueError, match="overlaps input directory"):
        audit.run_panel_split_audit(mdir, panel_dir, mdir)
    with pytest.raises(ValueError, match="overlaps input directory"):
        audit.run_panel_split_audit(mdir, panel_dir, panel_dir)

    # Execute as standalone script via subprocess
    outdir = tmp_path / "cli_subproc_out"
    proc = subprocess.run(
        [
            sys.executable,
            str(audit.__file__),
            "panel-split-audit",
            "--merged-taxa", str(mdir),
            "--panel", str(panel_dir),
            "--nodes", str(nodes),
            "--names", str(names),
            "-o", str(outdir),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "panel-split-audit:" in proc.stdout

    splits = pd.read_csv(outdir / "panel_split_candidates.tsv", sep="\t", comment="#").set_index("panel_feature_id")
    assert set(splits.index) == {
        "protein_ref_unversioned|org:Pseudomonas_fluorescens|protein_like",
        "centrifuger_taxid|taxid:135621|centrifuger",
    }
    assert splits.loc["protein_ref_unversioned|org:Pseudomonas_fluorescens|protein_like", "match_kind"] == "same_genus_lineage"
    assert splits.loc["centrifuger_taxid|taxid:135621|centrifuger", "collapse_status"] == "above_rank"
    assert splits.loc["centrifuger_taxid|taxid:135621|centrifuger", "match_kind"] == "above_rank_ancestor"
    assert float(splits.loc["centrifuger_taxid|taxid:135621|centrifuger", "pearson_r"]) == pytest.approx(1.0)


def test_unhit_census_uses_subsampled_reads_used_denominator_for_rna_runs(tmp_path):
    """When `run` subsamples reads (e.g. RNA 1M `reads_used` out of 5M `unclassified_reads`), `contig_counts.tsv`
    counts alignments of `reads_used`; `unhit_share_of_unclassified_pct` and `ml_layer_gate` must divide by
    `reads_used` (15,000 / 1,000,000 = 1.5% >= 1.0%) rather than deflating against 5,000,000 (0.3%)."""
    rdir = tmp_path / "rna_subsampled_run"
    (rdir / "contigs").mkdir(parents=True)
    (rdir / "tables").mkdir(parents=True)
    manifest.begin(rdir, "run")
    (rdir / "contigs" / "contigs.fa").write_text(">c_unhit\n" + ("ATG" + "GCT" * 110 + "TAA") + "\n")
    pd.DataFrame([{
        "contig": "c_unhit", "length": 336, "category": "unclassified",
        "layer": "", "method": "-", "best_hit": "", "best_hit_title": "", "identity": "",
    }]).to_csv(rdir / "tables" / "contig_category.tsv", sep="\t", index=False)
    pd.DataFrame([{"contig": "c_unhit", "s1": 15_000}]).to_csv(
        rdir / "tables" / "contig_counts.tsv", sep="\t", index=False
    )
    pd.DataFrame([{
        "sample": "s1", "total_reads": 8_000_000,
        "unclassified_reads": 5_000_000, "reads_used": 1_000_000,
    }]).to_csv(rdir / "tables" / "input_summary.tsv", sep="\t", index=False)
    manifest.seal(
        rdir,
        ["contigs/contigs.fa", "tables/contig_category.tsv", "tables/contig_counts.tsv", "tables/input_summary.tsv"],
        {"step": "run"},
    )

    out = tmp_path / "census_subsampled"
    audit.run_unhit_census([("osd_rna", rdir)], out, min_unhit_read_pct=1.0, min_unhit_contigs=50)
    df = pd.read_csv(out / "unhit_contig_census.tsv", sep="\t", comment="#")
    row = df.iloc[0]
    assert int(row["total_unclassified_reads"]) == 5_000_000
    assert int(row["total_pool_reads_used"]) == 1_000_000
    assert float(row["unhit_share_of_unclassified_pct"]) == pytest.approx(1.5, abs=1e-6)
    assert row["ml_layer_gate"] == "proceed_to_ml_evidence_eval"

