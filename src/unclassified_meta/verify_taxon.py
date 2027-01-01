"""Competitive BLASTN re-verification for target taxa against near-neighbor/host/organelle decoys.

Addresses cases where short conserved islands (e.g., 16S/rRNA, chloroplast, mitochondrion, or related sister taxa)
cause false read or contig assignments to a low-abundance target taxon (`unclassified-meta verify-taxon`).
"""
from __future__ import annotations

import logging
import os
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from . import classify, manifest
from .io_utils import make_staging_dir, open_text, read_fasta, refuse_overlap, remove_staging_dir, staged
from .runner import StepError, require, sh

log = logging.getLogger("unclassified_meta")

CLASSES = (
    "target_exclusive",
    "target_preferred",
    "ambiguous_tie",
    "competitor_preferred",
    "competitor_exclusive",
    "unaligned",
)
BLAST_FMT = "6 qseqid sseqid pident length qlen qstart qend evalue bitscore"
MAX_AUTO_TARGET_SEQS = 10000


@dataclass(frozen=True)
class SubjectHit:
    role: str
    group: str
    subject_id: str
    pident: float
    aligned_bp: int
    qlen: int
    cover: float
    evalue: float
    bitscore: float

    def supports(self, min_identity: float, min_cover: float, min_aligned_bp: int, max_evalue: float) -> bool:
        return (
            self.aligned_bp >= min_aligned_bp
            and self.pident >= min_identity
            and self.cover >= min_cover
            and self.evalue <= max_evalue
        )


def parse_named_refs(values, flag: str) -> list[tuple[str, Path]]:
    """Parse repeatable NAME=PATH reference arguments."""
    refs = []
    for raw in values or []:
        if "=" in raw:
            name, _, path = raw.partition("=")
        else:
            path = raw
            name = Path(raw).name.split(".")[0]
        name = name.strip()
        p = Path(path.strip())
        if not name:
            raise StepError(f"{flag}: missing name in {raw!r}")
        if not p.is_file():
            raise StepError(f"{flag} {name}: reference FASTA not found: {p}")
        refs.append((name, p))
    return refs


def _iter_queries(path: Path):
    """Yield (query_id, sequence) pairs from FASTA or FASTQ (plain or gzipped)."""
    with open_text(path) as fh:
        first = None
        for line in fh:
            if line.strip():
                first = line
                break
        if first is None:
            return
        mode = first[0]
        if mode == ">":
            for hdr, seq in read_fasta(path):
                qid = hdr.split()[0]
                if seq:
                    yield qid, seq
        elif mode == "@":
            lines = [first.rstrip("\r\n")]
            for raw in fh:
                lines.append(raw.rstrip("\r\n"))
                if len(lines) == 4:
                    hdr = lines[0][1:].split()[0]
                    seq = lines[1].strip()
                    if seq:
                        yield hdr, seq
                    lines = []
        else:
            raise StepError(f"{path}: expected FASTA ('>') or FASTQ ('@'), starts with {first[:20]!r}")


def stage_queries(query_paths: list[Path], out_fa: Path) -> dict[str, int]:
    """Write all query sequences to `out_fa` and return `{query_id: length}`."""
    q_lens: dict[str, int] = {}
    seen: Counter[str] = Counter()
    with staged(out_fa) as tmp, open(tmp, "w") as fo:
        for qp in query_paths:
            if not qp.is_file():
                raise StepError(f"--query not found: {qp}")
            for qid, seq in _iter_queries(qp):
                n = seen[qid]
                seen[qid] += 1
                unique_id = qid if n == 0 else f"{qid}__dup{n}"
                q_lens[unique_id] = len(seq)
                fo.write(f">{unique_id}\n{seq}\n")
    if not q_lens:
        raise StepError("no query sequences found in --query input(s)")
    return q_lens


def _write_role_refs(role: str, items: list[tuple[str, Path]], fo,
                     start_idx: int = 0) -> tuple[dict[str, tuple[str, str, str]], int, int]:
    """Write FASTA records for one role with synthetic IDs; return `(mapping, next_idx, total_bp)`."""
    mapping: dict[str, tuple[str, str, str]] = {}
    idx = start_idx
    total_bp = 0
    for group, path in items:
        count = 0
        for hdr, seq in read_fasta(path):
            if not seq:
                continue
            idx += 1
            count += 1
            total_bp += len(seq)
            sid = f"r{idx:07d}"
            mapping[sid] = (role, group, hdr.split()[0])
            fo.write(f">{sid}\n{seq}\n")
        if count == 0:
            raise StepError(f"{role} reference {group!r} ({path}) holds no FASTA sequences")
    return mapping, idx, total_bp


def stage_role_refs(role: str, items: list[tuple[str, Path]], out_fa: Path,
                    start_idx: int = 0) -> tuple[dict[str, tuple[str, str, str]], int, int]:
    """Stage FASTA records for a single role (`'target'` or `'competitor'`)."""
    with staged(out_fa) as tmp, open(tmp, "w") as fo:
        return _write_role_refs(role, items, fo, start_idx=start_idx)


def parse_competitive_blast(blast_tsv: Path, q_lens: dict[str, int],
                            ref_map: dict[str, tuple[str, str, str]]) -> dict[str, list[SubjectHit]]:
    """Aggregate HSPs per `(query_id, subject_id)` into `SubjectHit` records."""
    grouped: dict[tuple[str, str], list[tuple[float, int, int, int, float, float]]] = defaultdict(list)
    if Path(blast_tsv).is_file():
        with open(blast_tsv) as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 9:
                    continue
                qid, sid = parts[0], parts[1]
                if qid not in q_lens or sid not in ref_map:
                    continue
                grouped[(qid, sid)].append((
                    float(parts[2]),   # pident
                    int(parts[3]),     # length
                    int(parts[5]),     # qstart
                    int(parts[6]),     # qend
                    float(parts[7]),   # evalue
                    float(parts[8]),   # bitscore
                ))
    by_query: dict[str, list[SubjectHit]] = defaultdict(list)
    for (qid, sid), hsps in grouped.items():
        qlen = q_lens[qid]
        role, group, orig_id = ref_map[sid]
        aligned_bp = classify.merged_cover([(h[2], h[3]) for h in hsps])
        tot_hsp_len = sum(h[1] for h in hsps)
        w_pident = sum(h[0] * h[1] for h in hsps) / tot_hsp_len if tot_hsp_len else 0.0
        min_ev = min(h[4] for h in hsps)
        max_bits = max(h[5] for h in hsps)
        by_query[qid].append(SubjectHit(
            role=role,
            group=group,
            subject_id=orig_id,
            pident=w_pident,
            aligned_bp=aligned_bp,
            qlen=qlen,
            cover=aligned_bp / qlen if qlen else 0.0,
            evalue=min_ev,
            bitscore=max_bits,
        ))
    return by_query


def evaluate_competitive_hits(
    q_lens: dict[str, int],
    hits_by_query: dict[str, list[SubjectHit]],
    min_identity: float = 90.0,
    min_cover: float = 0.80,
    min_aligned_bp: int = 60,
    min_bitscore_diff: float = 10.0,
    max_evalue: float = 1e-10,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Classify each query by target vs competitor BLAST support and bitscore margin."""
    rows = []
    key = lambda h: (h.bitscore, h.cover, h.pident)
    for qid, qlen in q_lens.items():
        hs = hits_by_query.get(qid, [])
        t_all = [h for h in hs if h.role == "target" and h.evalue <= max_evalue]
        c_all = [h for h in hs if h.role == "competitor" and h.evalue <= max_evalue]
        t_sup = [h for h in t_all if h.supports(min_identity, min_cover, min_aligned_bp, max_evalue)]
        c_sup = [h for h in c_all if h.supports(min_identity, min_cover, min_aligned_bp, max_evalue)]

        best_t = max(t_sup, key=key, default=None) or max(t_all, key=key, default=None)
        best_c = max(c_sup, key=key, default=None) or max(c_all, key=key, default=None)

        if not t_sup and not c_sup:
            cls = "unaligned"
        elif not t_sup and c_sup:
            cls = "competitor_exclusive"
        elif t_sup and not c_all:
            cls = "target_exclusive"
        else:
            bt = max(t_sup, key=key)
            bc = max(c_all, key=key)
            bc_sup = max(c_sup, key=key, default=None)
            if min_bitscore_diff <= 0 and abs(bt.bitscore - bc.bitscore) <= 1e-9:
                cls = "ambiguous_tie"
            elif bt.bitscore >= bc.bitscore + min_bitscore_diff:
                cls = "target_preferred"
            elif bc_sup is not None and bc_sup.bitscore >= bt.bitscore + min_bitscore_diff:
                cls = "competitor_preferred"
            else:
                cls = "ambiguous_tie"

        margin = (best_t.bitscore - best_c.bitscore) if (best_t and best_c) else (
            best_t.bitscore if best_t else (-best_c.bitscore if best_c else float("nan"))
        )
        rows.append({
            "query_id": qid,
            "query_bp": qlen,
            "classification": cls,
            "best_target_group": best_t.group if best_t else "",
            "best_target_subject": best_t.subject_id if best_t else "",
            "target_identity": round(best_t.pident, 3) if best_t else float("nan"),
            "target_aligned_bp": best_t.aligned_bp if best_t else 0,
            "target_cover": round(best_t.cover, 4) if best_t else float("nan"),
            "target_bitscore": round(best_t.bitscore, 2) if best_t else float("nan"),
            "best_competitor_group": best_c.group if best_c else "",
            "best_competitor_subject": best_c.subject_id if best_c else "",
            "competitor_identity": round(best_c.pident, 3) if best_c else float("nan"),
            "competitor_aligned_bp": best_c.aligned_bp if best_c else 0,
            "competitor_cover": round(best_c.cover, 4) if best_c else float("nan"),
            "competitor_bitscore": round(best_c.bitscore, 2) if best_c else float("nan"),
            "bitscore_margin": round(margin, 2) if pd.notna(margin) else float("nan"),
        })

    hits_df = pd.DataFrame(rows)
    total = len(hits_df)
    counts = Counter(hits_df["classification"]) if total else Counter()
    target_sup_n = counts["target_exclusive"] + counts["target_preferred"]
    comp_exp_n = counts["competitor_exclusive"] + counts["competitor_preferred"]
    if target_sup_n > 0 and comp_exp_n == 0 and counts["ambiguous_tie"] == 0:
        verdict = "target_supported"
    elif comp_exp_n > 0 and target_sup_n == 0:
        verdict = "competitor_explained"
    elif target_sup_n > 0 and target_sup_n > comp_exp_n:
        verdict = "mixed_target_majority"
    elif comp_exp_n > 0 or counts["ambiguous_tie"] > 0:
        verdict = "competitor_confounded"
    else:
        verdict = "unresolved_unaligned"

    summ_rows = []
    for cls in CLASSES:
        n = int(counts.get(cls, 0))
        summ_rows.append({
            "category": cls,
            "queries": n,
            "fraction": round(n / total, 6) if total else 0.0,
            "total_queries": total,
            "target_supported_queries": target_sup_n,
            "competitor_explained_queries": comp_exp_n,
            "verdict": verdict,
        })
    return hits_df, pd.DataFrame(summ_rows)


def run_verify_taxon(
    query_paths: list[str | Path],
    targets: list[tuple[str, Path]],
    competitors: list[tuple[str, Path]],
    outdir: str | Path,
    min_identity: float = 90.0,
    min_cover: float = 0.80,
    min_aligned_bp: int = 60,
    min_bitscore_diff: float = 10.0,
    evalue: float = 1e-10,
    task: str = "blastn",
    threads: int = 4,
    max_target_seqs: int | None = None,
) -> Path:
    """Run competitive BLASTN verification and seal outputs under `outdir`."""
    require("makeblastdb", "blastn")
    if not targets:
        raise StepError("give at least one --target NAME=FASTA")
    if max_target_seqs is not None and int(max_target_seqs) < 1:
        raise StepError("--max-target-seqs must be >= 1")
    qpaths = [Path(p) for p in query_paths]
    all_inputs = [*qpaths, *(Path(p) for _, p in targets), *(Path(p) for _, p in (competitors or []))]
    outdir = Path(outdir)
    refuse_overlap(
        [outdir / "competitive_hits.tsv", outdir / "competitive_summary.tsv",
         outdir / "verify_taxon_report.md", outdir / manifest.NAME, outdir / manifest.MARKER],
        all_inputs,
        "verify-taxon",
    )
    manifest.verify_consumed(all_inputs, what="verify-taxon inputs")
    previous = manifest.previous_artifacts(outdir)
    manifest.begin(outdir, "verify-taxon")
    stage = make_staging_dir(outdir, "verify-taxon")
    try:
        q_fa = stage / "work/queries.fa"
        q_fa.parent.mkdir(parents=True, exist_ok=True)
        q_lens = stage_queries(qpaths, q_fa)

        # Search target and competitor DBs separately so tied subjects in one role never crowd out the other.
        t_fa = stage / "work/target_refs.fa"
        t_map, next_idx, t_bp = stage_role_refs("target", targets, t_fa, start_idx=0)
        role_specs: list[tuple[str, Path, dict[str, tuple[str, str, str]]]] = [("target", t_fa, t_map)]
        total_ref_bp = t_bp
        if competitors:
            c_fa = stage / "work/competitor_refs.fa"
            c_map, _, c_bp = stage_role_refs("competitor", competitors, c_fa, start_idx=next_idx)
            role_specs.append(("competitor", c_fa, c_map))
            total_ref_bp += c_bp

        hits_by_q: dict[str, list[SubjectHit]] = defaultdict(list)
        role_max_target_seqs: dict[str, int] = {}
        possibly_truncated = {"target": set(), "competitor": set()}
        for role, r_fa, r_map in role_specs:
            db_stem = stage / f"work/{role}_db"
            sh(["makeblastdb", "-in", str(r_fa), "-dbtype", "nucl", "-out", str(db_stem)])
            blast_out = stage / f"work/{role}_blastn.tsv"
            eff_max = (
                int(max_target_seqs)
                if max_target_seqs is not None
                else min(max(50, len(r_map) + 1), MAX_AUTO_TARGET_SEQS)
            )
            role_max_target_seqs[role] = eff_max
            cmd = [
                "blastn", "-task", task, "-query", str(q_fa), "-db", str(db_stem),
                "-evalue", str(evalue), "-num_threads", str(max(1, int(threads))),
                "-max_target_seqs", str(eff_max),
                "-outfmt", BLAST_FMT, "-out", str(blast_out),
            ]
            if competitors:
                # Pass combined DB length as -dbsize so target and competitor e-values share the same scale.
                cmd.extend(["-dbsize", str(max(1, total_ref_bp))])
            sh(cmd)
            role_hits = parse_competitive_blast(blast_out, q_lens, r_map)
            truncated_q = [qid for qid, hs in role_hits.items() if len(hs) >= eff_max] if eff_max < len(r_map) else []
            possibly_truncated[role].update(truncated_q)
            if truncated_q:
                max_seen = max(len(role_hits[q]) for q in truncated_q)
                log.warning(
                    "verify-taxon %s BLASTN reached max_target_seqs (%d hits >= %d) for %d quer%s "
                    "(e.g. %s); hits may be truncated — increase --max-target-seqs if needed",
                    role, max_seen, eff_max, len(truncated_q),
                    "y" if len(truncated_q) == 1 else "ies", ", ".join(truncated_q[:3]),
                )
            for qid, hs in role_hits.items():
                hits_by_q[qid].extend(hs)

        hits_df, summ_df = evaluate_competitive_hits(
            q_lens, hits_by_q,
            min_identity=min_identity,
            min_cover=min_cover,
            min_aligned_bp=min_aligned_bp,
            min_bitscore_diff=min_bitscore_diff,
            max_evalue=evalue,
        )
        n_capped = len(possibly_truncated["target"] | possibly_truncated["competitor"])
        for role, qids in possibly_truncated.items():
            hits_df[f"{role}_hits_possibly_truncated"] = hits_df["query_id"].isin(qids)
        summ_df["n_queries_possibly_truncated"] = n_capped
        hits_df.to_csv(stage / "competitive_hits.tsv", sep="\t", index=False, na_rep="NA")
        summ_df.to_csv(stage / "competitive_summary.tsv", sep="\t", index=False, na_rep="NA")
        verdict = summ_df["verdict"].iloc[0] if len(summ_df) else "unresolved_unaligned"
        lines = [
            "# Competitive taxon BLAST verification (`verify-taxon`)",
            "",
            f"- Queries: {len(q_lens)} from {len(qpaths)} file(s)",
            f"- Target references: {', '.join(n for n, _ in targets)}",
            f"- Competitor references: {', '.join(n for n, _ in competitors) or 'none'}",
            f"- Thresholds: task={task}, pident >= {min_identity}%, cover >= {min_cover}, "
            f"aligned_bp >= {min_aligned_bp}, bitscore margin >= {min_bitscore_diff}, evalue <= {evalue}, "
            f"max_target_seqs={'auto' if max_target_seqs is None else int(max_target_seqs)}",
            f"- Queries with hits possibly truncated: {n_capped}",
            f"- Verdict: **{verdict}**",
            "",
            "## Counts",
            "",
            "| category | queries | fraction |",
            "|---|---:|---:|",
            *[f"| {r['category']} | {int(r['queries'])} | {float(r['fraction']):.4f} |" for _, r in summ_df.iterrows()],
            "",
        ]
        (stage / "verify_taxon_report.md").write_text("\n".join(lines))

        artifacts = ["competitive_hits.tsv", "competitive_summary.tsv", "verify_taxon_report.md"]
        manifest.remove_stale(outdir, previous, artifacts)
        for name in artifacts:
            dst = outdir / name
            dst.parent.mkdir(parents=True, exist_ok=True)
            os.replace(stage / name, dst)
        record = {
            "step": "verify-taxon",
            "verdict": verdict,
            "total_queries": len(q_lens),
            "n_queries_possibly_truncated": n_capped,
            "targets": {n: str(p) for n, p in targets},
            "competitors": {n: str(p) for n, p in competitors},
            "thresholds": {
                "min_identity": min_identity,
                "min_cover": min_cover,
                "min_aligned_bp": min_aligned_bp,
                "min_bitscore_diff": min_bitscore_diff,
                "evalue": evalue,
                "task": task,
                "max_target_seqs": "auto" if max_target_seqs is None else int(max_target_seqs),
                "effective_max_target_seqs": role_max_target_seqs,
            },
            "inputs_sha256": {
                str(p): manifest.sha256(p)
                for p in [*qpaths, *(p for _, p in targets), *(p for _, p in competitors)]
            },
        }
        manifest.seal(outdir, artifacts, record)
    finally:
        remove_staging_dir(stage)
    return outdir / "competitive_summary.tsv"


def add_arguments(p) -> None:
    p.add_argument("--query", action="append", required=True, metavar="FASTA_OR_FASTQ",
                   help="query contigs or reads (FASTA or FASTQ, plain or .gz; repeatable)")
    p.add_argument("--target", action="append", required=True, metavar="NAME=FASTA",
                   help="target taxon nucleotide FASTA (repeatable)")
    p.add_argument("--competitor", action="append", default=[], metavar="NAME=FASTA",
                   help="competitor / decoy nucleotide FASTA, e.g. chloroplast, mitochondrion, sister species (repeatable)")
    p.add_argument("--min-identity", type=float, default=90.0)
    p.add_argument("--min-cover", type=float, default=0.80)
    p.add_argument("--min-aligned-bp", type=int, default=60)
    p.add_argument("--min-bitscore-diff", type=float, default=10.0)
    p.add_argument("--evalue", type=float, default=1e-10)
    p.add_argument("--task", choices=["blastn", "megablast", "dc-megablast"], default="blastn")
    p.add_argument("--max-target-seqs", type=int, default=None,
                   help="maximum BLASTN target sequences per query per role DB (default: auto >= subject count, min 50)")
    p.add_argument("-t", "--threads", type=int, default=4)
    p.add_argument("-o", "--outdir", default="verify_taxon")
