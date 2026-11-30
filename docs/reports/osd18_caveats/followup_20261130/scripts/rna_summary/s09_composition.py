"""OSD18 section 09 read composition. Run this file alone to rebuild the two composition tables."""
import hashlib
from io import BytesIO
from pathlib import Path

import pandas as pd
from unclassified_meta import manifest
from unclassified_meta.io_utils import folder_lock, staged


RUN_ROOT = Path("/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18")
TAX = {"Viridiplantae": "33090", "Metazoa": "33208", "Bacteria": "2", "Viruses": "10239",
       "Pseudomonas": "286", "Fungi": "4751", "Homo": "9605"}
KREPORT = "read_composition_kreport.tsv"
PER_READ = "rna_genus_composition_per_read_lca.tsv"
SEAL = "read_composition.provenance.json"


def parse_kreport(handle):
    kr = pd.read_csv(handle, sep="\t", header=None, usecols=[1, 4], dtype={1: "int64", 4: str})
    clade = kr.set_index(kr[4].str.strip(), verify_integrity=True)[1]
    if not {"0", "1"}.issubset(clade.index) or clade.lt(0).any():
        raise ValueError("kreport requires root and unclassified rows and nonnegative counts")
    return {
        "input_fragments": clade["0"] + clade["1"],
        "unclassified": clade["0"],
        **{name: clade.get(taxid, pd.NA) for name, taxid in TAX.items()},
        "root_classified": clade["1"],
        "kreport_taxonomy": "root_and_unclassified_only" if len(clade) == 2 else "includes_lower_taxa",
    }


def kreport_percentages(table):
    total = table.input_fragments.where(table.input_fragments > 0)
    for name in ["unclassified", *TAX]:
        table[name] = table[name].astype("Int64")
        table[name + "_pct"] = table[name] / total * 100
    table["pseudomonas_pct_of_bacteria"] = table.Pseudomonas / table.Bacteria.where(table.Bacteria > 0) * 100
    # Keep the historical columns in their original positions.
    for name in ["root_classified", "kreport_taxonomy"]:
        table[name] = table.pop(name)
    return table


def read_verified(path, hashes, expected=None):
    data = path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if expected is not None and digest != expected:
        raise ValueError(f"{path} differs from its verified manifest")
    hashes[str(path)] = digest
    return BytesIO(data)


def per_read_rna(root, rna, reports, hashes):
    folder = root / "RNA/taxa_G_lca_ptx"
    required = ["counts.tsv", "features.tsv", "ledger.tsv"]
    seal_path = folder / manifest.NAME
    digest = manifest.sha256(seal_path)
    seal = manifest.verify(folder, required=required)
    if digest != manifest.sha256(seal_path) or (seal["rank"], seal["assignment"]) != ("G", "lca"):
        raise ValueError(f"expected a stable genus LCA source at {folder}")
    hashes[str(seal_path)] = digest

    def table(name, key):
        source = read_verified(folder / name, hashes, seal["artifacts"][name])
        return pd.read_csv(source, sep="\t").set_index(key, verify_integrity=True)

    counts = table("counts.tsv", "feature_id")
    features = table("features.tsv", "feature_id")
    ledger = table("ledger.tsv", "sample")
    if set(rna.index) != set(counts.columns) or set(ledger.index) != set(rna.index):
        raise ValueError("RNA sample IDs differ between kreports, genus counts and ledger")
    if set(features.index) != set(counts.index) or not features["rank"].eq("G").all():
        raise ValueError("RNA feature IDs or ranks differ from the genus count table")
    ledger = ledger.loc[rna.index]
    if not (ledger.source.eq(reports.loc[rna.index, "report"]).all()
            and ledger.assignment.eq("lca").all()
            and counts.sum().reindex(rna.index).eq(ledger.kept_at_rank).all()
            and ledger.input_fragments.eq(rna.input_fragments).all()
            and ledger.unclassified.eq(rna.unclassified).all()):
        raise ValueError("RNA per-read source, counts or denominators disagree with the reports or ledger")

    lineage = features.lineage.str.split(";")
    out = rna[["condition", "plant", "input_fragments"]].copy()
    viral = counts.loc[lineage.map(lambda parts: "Viruses" in parts)].sum()
    bacterial = counts.loc[lineage.map(lambda parts: "Bacteria" in parts)].sum()
    n = out.input_fragments
    if (viral.add(bacterial).reindex(n.index) > n).any():
        raise ValueError("RNA genus fragments exceed input fragments")
    out["viral_genus_fragments"] = viral
    out["bacterial_genus_fragments"] = bacterial
    out["viral_pct_input"] = 100 * viral / n.where(n > 0)
    out["bacterial_pct_input"] = 100 * bacterial / n.where(n > 0)
    remainder = n - viral
    out["bacterial_pct_excluding_viral_genus_fragments"] = 100 * bacterial / remainder.where(remainder > 0)
    out["top_genus"] = counts.idxmax().map(features.label).where(counts.max() > 0)
    out["top_genus_fragments"] = counts.max()
    out["kreport_taxonomy"] = rna.kreport_taxonomy
    return out.reset_index()


def write_composition(root, output):
    root, output = Path(root), Path(output)
    hashes = {}
    rows = []
    for assay in ("DNA", "RNA"):
        def index(name):
            data = read_verified(root / f"{name}_{assay}.tsv", hashes)
            return pd.read_csv(data, sep="\t").set_index("sample", verify_integrity=True)

        reports = index("reports")
        meta = index("meta")
        if len(meta) != 18 or set(reports.index) != set(meta.index):
            raise ValueError(f"expected 18 matching {assay} samples in reports and metadata")
        for sample, source in reports["report"].items():
            if not source.endswith(".cfr.tsv"):
                raise ValueError(f"unrecognized classifier path for {sample}: {source}")
            path = Path(source.removesuffix(".cfr.tsv") + ".kreport")
            row = parse_kreport(read_verified(path, hashes))
            rows.append({"type": assay, "sample": sample, **meta.loc[sample, ["condition", "plant"]], **row})
        if assay == "RNA":
            rna_reports = reports
            rna_order = meta.index

    kreport = kreport_percentages(pd.DataFrame(rows))
    rna = kreport.loc[kreport.type == "RNA"].set_index("sample").loc[rna_order]
    per_read = per_read_rna(root, rna, rna_reports, hashes)
    record = {"step": "osd18-read-composition", "inputs_sha256": hashes,
              "producer_sha256": manifest.sha256(__file__),
              "kreport_missing": "NA for absent taxon rows or undefined percentages",
              "rna_source": "per-read genus LCA counts; percentages use the full input ledger unless labeled otherwise"}
    with folder_lock(output, "osd18-read-composition"):
        manifest.invalidate(output, SEAL)
        for name, table, fmt in [(KREPORT, kreport, None), (PER_READ, per_read, "%.6f")]:
            with staged(output / name) as tmp:
                table.to_csv(tmp, sep="\t", index=False, na_rep="NA", float_format=fmt)
        manifest.seal(output, [KREPORT, PER_READ], record, name=SEAL)
    return kreport, per_read


if __name__ == "__main__":
    write_composition(RUN_ROOT, RUN_ROOT / "phyto_bact/09_final")
