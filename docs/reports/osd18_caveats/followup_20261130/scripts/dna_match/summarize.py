"""Validate the matched recount and assemble the per-sample, per-genus comparisons."""
import csv
import gzip
from collections import Counter, defaultdict
from pathlib import Path
from unclassified_meta import manifest

W = Path("/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18")
ROOT = W / "caveat_followup_dna"
FILTERS = [(49, 0), (49, 25), (0, 25)]
TARGETS = {"5579", "5884"}


def rows(file):
    with file.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def output(file, table):
    with file.open("w") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(table[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)


def counts(folder, sample, filename="counts.tsv"):
    return {r["feature_id"].split("|")[1]: r[sample] for r in rows(folder / filename)}


def read_quant(path):
    names = {}
    parents = []
    values = {}
    with path.open() as fh:
        for line in fh:
            _, clade, direct, rank, tid, name = line.rstrip("\n").split("\t")
            depth = (len(name) - len(name.lstrip(" "))) // 2
            name = name.strip()
            parents[depth:] = [name]
            if rank == "G" and not {"Metazoa", "Viridiplantae"}.intersection(parents):
                assert tid not in values
                values[tid] = (int(clade), int(direct))
                names[tid] = name
    return values, names


def verify(folder, assign, fingerprints, verified):
    if folder in verified:
        return
    required = ["counts.tsv", "features.tsv", "ledger.tsv"] + (["unique_counts.tsv"] if assign == "em" else [])
    record = manifest.verify(folder, required=required)
    assert record["rank"] == "G" and record["assignment"] == assign
    assert set(record["dropped_lineages"]) == {"metazoa", "viridiplantae"}
    assert record["nodes_sha256"] == reference_nodes and record["names_sha256"] == reference_names
    fingerprints[str(folder / "MANIFEST.json")] = manifest.sha256(folder / "MANIFEST.json")
    verified.add(folder)


manifest.begin(ROOT, "osd18-dna-matched-filter-summary")
samples = {r["sample"]: r for r in rows(W / "meta_DNA.tsv")}
reports = {r["sample"]: Path(r["report"]) for r in rows(W / "reports_DNA.tsv")}
assert len(samples) == 18 and samples.keys() == reports.keys()
fingerprints = {}
with (ROOT / "reference.sha256").open() as fh:
    for line in fh:
        sha, f = line.rstrip().split("  ", 1)
        fingerprints[str(Path(f).resolve())] = sha
reference_nodes = fingerprints[str((W / "../osd_taxonomy/cfr_core_nt.nodes.dmp").resolve())]
reference_names = fingerprints[str((W / "../osd_taxonomy/cfr_core_nt.names.tsv").resolve())]
eli_matrix = {r["taxid"]: r for r in rows(ROOT / "eli_matrix.tsv")}
assert set(next(iter(eli_matrix.values()))) == {"taxid", *samples}
verified = set()
selected, transition, ledger_rows = [], [], []
full_file = ROOT / "dna_all_genus_matched_counts.tsv.gz"
full = gzip.open(full_file, "wt")
full_tsv = csv.writer(full, delimiter="\t", lineterminator="\n")
full_tsv.writerow(["sample", "plant", "condition", "taxid", "genus", "min_score", "min_hitlen",
                   "quant_clade", "quant_direct", "osd18_lca", "osd18_em_expected", "eli_tse_score49"])
for sample in sorted(samples, key=lambda name: int(name.split("_", 1)[0])):
    out = ROOT / "samples" / sample
    for key in ("archived_quant.sha256", "per_read.sha256"):
        sha, file = (out / key).read_text().strip().split("  ", 1)
        fingerprints[file] = sha
    evidence = {(int(r["min_score"]), int(r["min_hitlen"]), r["taxid"]): r
                for r in rows(out / "target_evidence.tsv")}
    transition.extend(rows(out / "target_transitions.tsv"))
    assert len(evidence) == 6
    for sc, hl in FILTERS:
        signature = f"{sc}_{hl}"
        qp = out / f"quant_{signature}.kreport"
        q, names = read_quant(qp)
        fingerprints[str(qp)] = manifest.sha256(qp)
        if (sc, hl) == (49, 0):
            archived = reports[sample].parent / "quant_minscore" / f"{sample}.quant.ms49.kreport"
            assert fingerprints[str(qp)] == fingerprints[str(archived)]
            for tid in set(eli_matrix) | set(q):
                expected = int(eli_matrix[tid][sample]) if tid in eli_matrix else 0
                assert q.get(tid, (0, 0))[0] == expected, (sample, tid, expected, q.get(tid))
        results = {}
        for assign in ["lca", "em"]:
            if (sc, hl) == (0, 25):
                folder = W / "DNA" / ("taxa_G_lca_ptx" if assign == "lca" else "taxa_G_em_v2")
            else:
                folder = out / f"{assign}_{signature}"
            verify(folder, assign, fingerprints, verified)
            results[assign] = counts(folder, sample)
            names.update({r["accession"]: r["label"] for r in rows(folder / "features.tsv")})
            led = next(r for r in rows(folder / "ledger.tsv") if r["sample"] == sample)
            assert Path(led["source"]) == reports[sample] and int(led["min_score"]) == sc and int(led["min_hitlen"]) == hl
            ledger_rows.append(led)
            if assign == "em":
                unique = counts(folder, sample, "unique_counts.tsv")
        for tid in sorted(set(q) | results["lca"].keys() | results["em"].keys(), key=int):
            clade, direct = q.get(tid, (0, 0))
            lca = int(results["lca"].get(tid, 0))
            em = results["em"].get(tid, "0")
            tse = int(eli_matrix[tid][sample]) if (sc, hl) == (49, 0) and tid in eli_matrix else ""
            full_tsv.writerow([sample, samples[sample]["plant"], samples[sample]["condition"], tid, names[tid],
                               sc, hl, clade, direct, lca, em, tse])
            if tid not in TARGETS:
                continue
            e = evidence[sc, hl, tid]
            assert abs(float(e["equal_split_before_rounding"]) - clade) <= 0.500000001
            assert lca == int(unique.get(tid, 0)) == int(e["target_only_fragments"])
            assert float(em) >= lca - 1e-6 and float(em) <= int(e["fragments_with_target"]) + 1e-6
            selected.append(dict(sample=sample, plant=samples[sample]["plant"], condition=samples[sample]["condition"],
                                 taxid=tid, genus=names[tid], min_score=sc, min_hitlen=hl,
                                 input_fragments=int(led["input_fragments"]), eli_tse_score49=tse,
                                 quant_clade=clade, quant_direct=direct, osd18_lca=lca, osd18_em_expected=em,
                                 genus_only_fragments=int(e["target_only_fragments"]),
                                 shared_with_other_taxa=int(e["shared_with_other_taxa"]),
                                 fragments_with_target=int(e["fragments_with_target"]),
                                 equal_split_before_rounding=e["equal_split_before_rounding"]))
full.close()
assert len(selected) == 108 and len(ledger_rows) == 108
assert len(set(r["input_fragments"] for r in selected)) <= 18
assert sum(r["input_fragments"] for r in selected if r["taxid"] == "5884" and r["min_hitlen"] == 0) == 18250584
output(ROOT / "dna_matched_filter_counts.tsv", selected)
output(ROOT / "dna_matched_filter_transitions.tsv", transition)
output(ROOT / "dna_matched_filter_ledger.tsv", ledger_rows)
agg = []
for tid in ["5579", "5884"]:
    for sc, hl in FILTERS:
        sub = [r for r in selected if (r["taxid"], r["min_score"], r["min_hitlen"]) == (tid, sc, hl)]
        assert len(sub) == 18
        record = dict(taxid=tid, genus=sub[0]["genus"], min_score=sc, min_hitlen=hl, samples=len(sub))
        for k in ["input_fragments", "quant_clade", "quant_direct", "osd18_lca", "genus_only_fragments",
                  "shared_with_other_taxa", "fragments_with_target"]:
            record[k] = sum(r[k] for r in sub)
        for k in ["osd18_em_expected", "equal_split_before_rounding"]:
            record[k] = f'{sum(float(r[k]) for r in sub):.6f}'
        agg.append(record)
output(ROOT / "dna_matched_filter_totals.tsv", agg)
output(ROOT / "dna_input_sha256.tsv",
       [dict(path=p, sha256=h) for p, h in sorted(fingerprints.items())])
print(f"Verified 18 full score-49 genus matrices, {len(verified)} OSD18 manifests, 108 focal rows.")

artifacts = sorted(p.name for p in ROOT.glob("dna_*") if p.is_file())
artifacts += ["eli_matrix.tsv", "reference.sha256", "recount.sbatch", "ambiguity.sbatch",
              "ambiguity.py", "export_matrix.R", "reference.sbatch", "summarize.py", "collect.sbatch"]
manifest.seal(ROOT, artifacts, {"step": "osd18-dna-matched-filter-summary",
                               "osd18_code_commit": (W / "../em_code_v2/COMMIT").read_text().strip(),
                               "reference_index": "cfr_core_nt_20251008",
                               "filters_score_and_length": FILTERS, "samples": 18})
manifest.verify(ROOT, required=artifacts)
