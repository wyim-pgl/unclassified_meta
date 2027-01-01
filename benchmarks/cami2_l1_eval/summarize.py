"""Rebuild the paired-sample CAMI II summary tables from archived numerical scores and pair totals."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
from pathlib import Path
from statistics import fmean
from typing import Sequence

SRC = Path(__file__).resolve().parent / "input"
METHODS = ("UM_LCA", "UM_background_em", "UM_posthoc_em", "UM_joint_em")
TITLES = {
    23: "Unclassified read pairs and panel assignments in the CAMI II marine and plant-associated communities.",
    24: "Absolute errors in genus and species abundance estimates for the same ten CAMI II samples.",
}


def require(test: bool, msg: str) -> None:
    if not test:
        raise ValueError(msg)


def read(name: str, input_dir: Path = SRC) -> list[dict[str, str]]:
    key = name + ".tsv"
    rec = json.loads((input_dir / "provenance.json").read_text(encoding="utf-8"))
    data = (input_dir / key).read_bytes()
    require(hashlib.sha256(data).hexdigest() == rec["artifacts"][key], key)
    return list(csv.DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t"))


def save(folder: Path, num: int, rows: list[list[object]], notes: list[str]) -> Path:
    filename = folder / f"Table_S{num}.tsv"
    with filename.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow([f"Table S{num}. " + TITLES[num]])
        w.writerows(rows)
        w.writerow([])
        for note in notes:
            w.writerow([note])
    return filename


def build(folder: Path, input_dir: Path = SRC) -> dict[str, Path]:
    """Verify sealed CAMI II inputs and regenerate Table_S23.tsv and Table_S24.tsv into ``folder``."""
    aliases = {
        (r["rank"], r["source_id"]): r["taxid"]
        for r in read("aliases", input_dir)
        if r["method"] == "truth"
    }
    require(len(aliases) == 14 and aliases["G", "1912503"] == "0", "unexpected taxon mapping")
    named: dict[tuple[str, str], Counter[str]] = defaultdict(Counter)
    total: Counter[tuple[str, str]] = Counter()
    excluded: Counter[tuple[str, str]] = Counter()
    for r in read("truth", input_dir):
        key = (r["sample"], r["rank"])
        amount = int(r["pairs"])
        total[key] += amount
        if r["status"] == "named":
            tid = aliases.get((key[1], r["taxid"]), r["taxid"])
            if tid == "0":
                excluded[key] += amount
            else:
                named[key][tid] += amount
    require(
        sum(excluded.values()) == 135076
        and all(k[0].startswith("marine") and k[1] == "G" for k in excluded),
        "unexpected rank exclusions",
    )
    estimates: dict[tuple[str, str, str], float] = {}
    for r in read("profiles", input_dir):
        key = (r["sample"], r["rank"])
        code = (*key, r["method"])
        require(
            code not in estimates
            and r["reference"] == "core_nt"
            and r["unit"] == "fragment"
            and r["view"] == "named"
            and r["method"] in METHODS,
            "profile mismatch",
        )
        require(
            int(r["input_fragments"]) == total[key]
            and int(r["truth_taxa"]) == len(named[key])
            and abs(float(r["truth_mass"]) * total[key] - sum(named[key].values())) < 1e-5,
            "incorrect denominator",
        )
        estimates[code] = float(r["l1"])
    require(len(estimates) == 80 and len(total) == 20, "incomplete profile grid")
    raw = read("balance", input_dir)
    require(len(raw) == 12, "unexpected sample or pool")
    pairs: list[list[object]] = [
        [
            "Community",
            "Sample",
            "Input pairs",
            "Unclassified pairs",
            "Unclassified (%)",
            "Panel weight (pairs)",
            "Panel share (%)",
        ]
    ]
    errors: list[list[object]] = [
        [
            "Community",
            "Sample",
            "Rank",
            "Named pairs",
            "Taxa",
            "LCA",
            "Background EM",
            "Post-hoc EM",
            "Joint EM",
        ]
    ]
    for domain, title in [("marine", "Marine"), ("plant", "Plant-associated")]:
        group = [r for r in raw if r["domain"] == domain and r["sample"] != "pooled"]
        group.sort(key=lambda r: r["sample"])
        require(
            [r["sample"] for r in group] == [domain + "_s" + str(i) for i in range(5)],
            "sample list",
        )
        (pool,) = [r for r in raw if r["domain"] == domain and r["sample"] == "pooled"]
        for field in ("total_pairs", "unclassified_pairs", "panel_pairs"):
            require(
                abs(sum(float(r[field]) for r in group) - float(pool[field])) < 1e-5,
                "pooled identity",
            )
        (identity,) = [
            r for r in read("identity", input_dir) if r["domain"] == domain and r["rank"] == "S"
        ]
        require(abs(float(identity["panel"]) - float(pool["panel_pairs"])) < 1e-5, "wrong panel mode")
        for r in group:
            sample = r["sample"]
            t, u, p = int(r["total_pairs"]), int(r["unclassified_pairs"]), float(r["panel_pairs"])
            require(t == total[sample, "S"] == total[sample, "G"] and 0 <= p <= u <= t, "pair ledger")
            pairs.append([title, sample, t, u, f"{100*u/t:.2f}", f"{p:.2f}", f"{100*p/u:.2f}"])
        for rank, label in [("G", "Genus"), ("S", "Species")]:
            vals = []
            for r in group:
                k = (r["sample"], rank)
                profile = [estimates[k[0], k[1], m] for m in METHODS]
                vals.append(profile)
                errors.append(
                    [
                        title,
                        k[0],
                        label,
                        sum(named[k].values()),
                        len(named[k]),
                        *(f"{v:.8f}" for v in profile),
                    ]
                )
            for j, m in enumerate(METHODS[:-1]):
                (row,) = [
                    r
                    for r in read("means", input_dir)
                    if (r["domain"], r["rank"], r["baseline"]) == (domain, rank, m)
                ]
                a = fmean(v[j] for v in vals)
                b = fmean(v[-1] for v in vals)
                better = sum(v[-1] < v[j] for v in vals)
                require(
                    abs(a - float(row["baseline_l1"])) < 1e-13
                    and abs(b - float(row["joint_l1"])) < 1e-13
                    and better == int(row["lower_l1"]),
                    "reference for effect changed",
                )
                print(domain, label, m, better, "of 5", f"{a:.9f}", f"{b:.9f}", f"{100*(b/a-1):+.6f}%")
    folder.mkdir(parents=True, exist_ok=True)
    out23 = save(
        folder,
        23,
        pairs,
        [
            "Each input pair was counted once. The unclassified percentage uses all input pairs as the denominator.",
            "Panel weight is the expected number of initially unclassified pairs assigned to panel features in the species-level joint model, including features without a species name.",
            "Panel share is the panel weight divided by the number of initially unclassified pairs. It does not measure correct species identification. Community percentages use the sums before rounding.",
        ],
    )
    out24 = save(
        folder,
        24,
        errors,
        [
            "Named pairs and taxa refer to the simulation truth after taxonomic identifier mapping. Marine genus counts exclude 135,076 pairs assigned to an identifier that now resolves above genus.",
            "L1 is the sum of absolute differences between predicted and true proportions across named taxa. Both proportions use all input pairs from the sample as the denominator. Lower values indicate less error.",
            "LCA, lowest common ancestor. EM, expectation maximization. Background EM uses the initial classifier alone. Post-hoc EM and Joint EM use the same panel and estimate contributions separately and jointly, respectively.",
            "Each community mean gives equal weight to five samples. All positive estimates contribute to L1.",
        ],
    )
    return {"Table_S23": out23, "Table_S24": out24}


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="Empty or target directory for regenerated TSV tables")
    build(parser.parse_args(argv).out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
