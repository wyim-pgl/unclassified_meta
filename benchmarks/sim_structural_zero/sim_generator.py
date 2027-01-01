"""Synthetic per-read (.cfr.tsv) data generator for structural-zero leakage, low-depth, and global-null simulations.

Produces Centrifuger-compatible per-read classification outputs alongside NCBI-format taxonomy files
(nodes.dmp, names.dmp), sample metadata (meta.tsv), report sheet (reports.tsv), ground-truth tables
(truth.tsv, origin.tsv, singleton.tsv), and generator provenance.

Regimes:
  - sz_leakage: Species truly present in Group A (control) and truly 0 in Group B (treated), sharing
    10%-70% ambiguous reads with sister species (both changing and unchanged sisters) in Group B.
    Includes both crossing components (non-dominated 0-taxa, reproducing EM fractional leakage)
    and laminar pairs (reproducing MI Dirichlet-prior leakage and even-split / Bracken leakage).
  - low_depth: All 50 species present in both groups across varying depths (5,000 / 20,000 / 200,000)
    and ambiguity levels (0.30-0.75) with changed and unchanged shared-read sisters.
  - global_null: All 50 species have true LFC = 0 across groups, including normal-abundance taxa,
    sparse low-abundance taxa paired with abundant sisters, and absent-in-both taxa sharing reads.
"""
from __future__ import annotations

import argparse
import collections
from dataclasses import asdict, dataclass
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

N_GENERA = 5
SPECIES_PER_GENUS = 10
N_SPECIES = N_GENERA * SPECIES_PER_GENUS
TAXID_OFFSET = 100
GENUS_OFFSET = 10
REGIMES = ("sz_leakage", "low_depth", "global_null")
HEADER = "readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n"


@dataclass(frozen=True)
class SimConfig:
    regime: str = "sz_leakage"
    depth: int = 20_000
    ambig_prob: float | None = None
    n_per_group: int = 6
    seed: int = 20261207
    effect_size: float = math.log(4.0)
    sigma_bio: float = 0.40
    sigma_mu: float = 0.85
    namespace: str = "sim"
    rank: str = "S"

    def validate(self) -> None:
        if self.regime not in REGIMES:
            raise ValueError(f"Unknown regime {self.regime!r}; expected one of {REGIMES}")
        if self.depth < 100:
            raise ValueError(f"depth must be >= 100, got {self.depth}")
        if self.n_per_group < 2:
            raise ValueError(f"n_per_group must be >= 2, got {self.n_per_group}")
        if self.ambig_prob is not None and not (0.0 <= self.ambig_prob <= 0.95):
            raise ValueError(f"ambig_prob must be in [0, 0.95], got {self.ambig_prob}")


def write_taxonomy(outdir: str | Path) -> tuple[Path, Path]:
    """Write synthetic nodes.dmp and names.dmp for 5 genera x 10 species."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rows = [(1, 1, "no rank", "root"), (2, 1, "superkingdom", "Synthetic domain")]
    for g in range(N_GENERA):
        gid = GENUS_OFFSET + g
        rows.append((gid, 2, "genus", f"Genus{g}"))
        for j in range(SPECIES_PER_GENUS):
            tid = TAXID_OFFSET + g * SPECIES_PER_GENUS + j
            rows.append((tid, gid, "species", f"Genus{g} species{j}"))
    nodes = outdir / "nodes.dmp"
    names = outdir / "names.dmp"
    nodes.write_text("".join(f"{t}\t|\t{p}\t|\t{r}\t|\t\t|\n" for t, p, r, _ in rows))
    names.write_text("".join(f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, _, _, n in rows))
    return nodes, names


def _component_id(g: int, j: int) -> str:
    if j < 4:
        return f"g{g}_quartet"
    if j < 6:
        return f"g{g}_pair45"
    if j < 8:
        return f"g{g}_pair67"
    return f"g{g}_unique{j}"


def _class_type(j: int) -> str:
    if j < 4:
        return "crossing_quartet"
    if j < 8:
        return "laminar_pair"
    return "unique"


def _candidate_sets(species_idx: int) -> tuple[list[tuple[int, ...]], list[float]]:
    """Conditional on a read being ambiguous, return (candidate species-index tuples, probabilities).

    Positions j=0..3 within a genus form a crossing quartet where every member shares reads with
    two neighbors and 3-way subsets, ensuring 0-count members are non-dominated in EM.
    Positions j=4,5 and j=6,7 form disjoint laminar pairs. Positions j=8,9 have unique reads only.
    """
    g = species_idx // SPECIES_PER_GENUS
    j = species_idx % SPECIES_PER_GENUS
    base = g * SPECIES_PER_GENUS
    if j == 0:
        sets = [(base + 0, base + 1), (base + 0, base + 2), (base + 0, base + 1, base + 2)]
    elif j == 1:
        sets = [(base + 0, base + 1), (base + 1, base + 3), (base + 0, base + 1, base + 3)]
    elif j == 2:
        sets = [(base + 0, base + 2), (base + 2, base + 3), (base + 0, base + 2, base + 3)]
    elif j == 3:
        sets = [(base + 1, base + 3), (base + 2, base + 3), (base + 1, base + 2, base + 3)]
    elif j in (4, 5):
        sets = [(base + 4, base + 5)]
    elif j in (6, 7):
        sets = [(base + 6, base + 7)]
    else:
        return [], []
    w = [1.0 / len(sets)] * len(sets)
    return sets, w


def _build_design(cfg: SimConfig, rng: np.random.Generator) -> pd.DataFrame:
    """Construct ground-truth parameters for all 50 species under the requested regime."""
    mu = np.clip(rng.normal(0.0, cfg.sigma_mu, N_SPECIES), -2.0, 2.0)
    beta = np.zeros(N_SPECIES, dtype=float)
    absent_control = np.zeros(N_SPECIES, dtype=bool)
    absent_treated = np.zeros(N_SPECIES, dtype=bool)
    prob_ambig = np.zeros(N_SPECIES, dtype=float)
    comp_ambig = np.zeros(N_SPECIES, dtype=float)

    eff = float(cfg.effect_size)

    if cfg.regime == "sz_leakage":
        # 5 genera span 10%-70% ambiguity unless overridden by cfg.ambig_prob
        genus_p = [0.10, 0.25, 0.40, 0.55, 0.70] if cfg.ambig_prob is None else [cfg.ambig_prob] * N_GENERA
        # Quartet j=0 & laminar pair j=4 are absent in treated (Group B); j=1/5/6/8 carry balanced +/- effects.
        q1_effects = {0: +eff, 2: -eff, 4: +eff}          # j=1 changing sister for g=0,2,4; unchanged for g=1,3
        p5_effects = {1: +eff, 3: -eff}                   # j=5 changing sister for g=1,3; unchanged for g=0,2,4
        p6_effects = {0: -eff, 1: -eff, 2: +eff, 3: +eff, 4: -eff}
        u8_effects = {0: +eff, 2: -eff}
        for g in range(N_GENERA):
            base = g * SPECIES_PER_GENUS
            pg = float(genus_p[g])
            for j in range(SPECIES_PER_GENUS):
                idx = base + j
                comp_ambig[idx] = pg if j < 8 else 0.0
                prob_ambig[idx] = pg if j < 8 else 0.0
                if j in (0, 4):
                    absent_treated[idx] = True
                    # Ensure true-zero species are reliably detected in control at low/moderate depths.
                    mu[idx] = float(np.clip(rng.normal(0.30, 0.45), -0.5, 1.5))
                elif j in (1, 2, 3, 5):
                    # Ensure sisters in treated emit substantial reads into shared classes.
                    mu[idx] = float(np.clip(rng.normal(0.20, 0.50), -0.6, 1.5))
            if g in q1_effects:
                beta[base + 1] = q1_effects[g]
            if g in p5_effects:
                beta[base + 5] = p5_effects[g]
            beta[base + 6] = p6_effects[g]
            if g in u8_effects:
                beta[base + 8] = u8_effects[g]

    elif cfg.regime == "low_depth":
        p_mid = 0.50 if cfg.ambig_prob is None else float(cfg.ambig_prob)
        q_offsets = [-0.15, -0.05, 0.05, 0.15]
        # Changed species cover all quartet positions (j=0..3), laminar pair (j=4), unequal pair (j=6), unique (j=8)
        q_changed = {0: (0, +eff), 1: (1, -eff), 2: (2, +eff), 3: (3, -eff), 4: (0, +eff)}
        p4_changed = {0: -eff, 2: +eff, 4: -eff}
        p6_changed = {1: +eff, 3: -eff}
        u8_changed = {0: +eff, 2: -eff}
        for g in range(N_GENERA):
            base = g * SPECIES_PER_GENUS
            for j in range(SPECIES_PER_GENUS):
                idx = base + j
                if j < 4:
                    comp_ambig[idx] = p_mid
                    prob_ambig[idx] = float(np.clip(p_mid + q_offsets[j], 0.05, 0.90))
                elif j < 6:
                    comp_ambig[idx] = p_mid
                    prob_ambig[idx] = p_mid
                elif j < 8:
                    comp_ambig[idx] = p_mid
                    prob_ambig[idx] = float(np.clip(p_mid + (0.10 if j == 6 else -0.10), 0.05, 0.90))
                else:
                    comp_ambig[idx] = 0.0
                    prob_ambig[idx] = 0.0
            qj, qval = q_changed[g]
            beta[base + qj] = qval
            if g in p4_changed:
                beta[base + 4] = p4_changed[g]
            if g in p6_changed:
                beta[base + 6] = p6_changed[g]
            if g in u8_changed:
                beta[base + 8] = u8_changed[g]

    else:  # global_null
        p_base = [0.30, 0.50, 0.70, 0.50, 0.60] if cfg.ambig_prob is None else [float(cfg.ambig_prob)] * N_GENERA
        q_offsets = [-0.10, -0.03, 0.03, 0.10]
        for g in range(N_GENERA):
            base = g * SPECIES_PER_GENUS
            pg = float(p_base[g])
            for j in range(SPECIES_PER_GENUS):
                idx = base + j
                if j < 4:
                    comp_ambig[idx] = pg
                    prob_ambig[idx] = float(np.clip(pg + q_offsets[j], 0.05, 0.90))
                elif j < 8:
                    comp_ambig[idx] = pg
                    prob_ambig[idx] = pg
                else:
                    comp_ambig[idx] = 0.0
                    prob_ambig[idx] = 0.0
            if g == 3:
                # Sparse low-abundance null taxa sharing reads with abundant unchanged sisters
                for j in (0, 2, 4, 6, 8):
                    mu[base + j] = float(np.clip(rng.normal(-2.5, 0.40), -3.5, -1.5))
                for j in (1, 3, 5):
                    mu[base + j] = float(np.clip(rng.normal(0.80, 0.40), 0.0, 1.8))
            elif g == 4:
                # Absent-in-both structural-zero taxa sharing reads with present unchanged sisters
                for j in (0, 4):
                    absent_control[base + j] = True
                    absent_treated[base + j] = True
                for j in (1, 2, 3, 5):
                    mu[base + j] = float(np.clip(rng.normal(0.30, 0.50), -0.5, 1.5))

    rows = []
    comp_map: dict[str, list[int]] = {}
    for idx in range(N_SPECIES):
        g = idx // SPECIES_PER_GENUS
        j = idx % SPECIES_PER_GENUS
        comp_map.setdefault(_component_id(g, j), []).append(idx)

    for idx in range(N_SPECIES):
        g = idx // SPECIES_PER_GENUS
        j = idx % SPECIES_PER_GENUS
        tid = TAXID_OFFSET + idx
        cid = _component_id(g, j)
        members = [m for m in comp_map[cid] if m != idx]
        is_sz = bool(absent_control[idx] or absent_treated[idx])
        shares_changed = any(beta[m] != 0.0 for m in members)
        shares_sz = any(absent_control[m] or absent_treated[m] for m in members)
        changed_sisters = [beta[m] for m in members if beta[m] != 0.0]
        changed_sister_lfc = float(changed_sisters[0]) if (not is_sz and beta[idx] == 0.0 and changed_sisters) else np.nan
        if absent_treated[idx] and not absent_control[idx]:
            role = "true_zero_leak"
            abs_groups = "treated"
            true_lfc = np.nan
        elif absent_control[idx] and absent_treated[idx]:
            role = "true_zero_both"
            abs_groups = "control,treated"
            true_lfc = 0.0
        elif beta[idx] != 0.0:
            role = "changed_present"
            abs_groups = ""
            true_lfc = float(beta[idx])
        elif j >= 8:
            role = "unchanged_unique"
            abs_groups = ""
            true_lfc = 0.0
        elif shares_changed:
            role = "unchanged_sister_of_changed"
            abs_groups = ""
            true_lfc = 0.0
        elif shares_sz:
            role = "unchanged_sister_of_sz"
            abs_groups = ""
            true_lfc = 0.0
        else:
            role = "unchanged_sister"
            abs_groups = ""
            true_lfc = 0.0

        rows.append({
            "feature_id": f"{cfg.namespace}|{tid}|{cfg.rank}",
            "taxid": tid,
            "genus_id": GENUS_OFFSET + g,
            "genus_idx": g,
            "species_idx": idx,
            "within_genus_idx": j,
            "class_type": _class_type(j),
            "component_id": cid,
            "role": role,
            "is_true_zero": is_sz,
            "absent_control": bool(absent_control[idx]),
            "absent_treated": bool(absent_treated[idx]),
            "absent_in_groups": abs_groups,
            "is_changed": bool((not is_sz) and (beta[idx] != 0.0)),
            "is_unchanged_sister": bool((not is_sz) and (beta[idx] == 0.0) and (j < 8)),
            "shares_with_changed": bool(shares_changed),
            "shares_with_true_zero": bool(shares_sz),
            "changed_sister_lfc": changed_sister_lfc,
            "baseline_log": float(mu[idx]),
            "true_lfc": true_lfc,
            "prob_ambig": float(prob_ambig[idx]),
            "component_ambig": float(comp_ambig[idx]),
            "depth": int(cfg.depth),
            "regime": cfg.regime,
            "seed": int(cfg.seed),
        })
    return pd.DataFrame(rows)


def generate_dataset(outdir: str | Path, cfg: SimConfig, taxonomy_dir: str | Path | None = None) -> dict:
    """Generate one synthetic dataset under `outdir` and return paths/summary metadata."""
    cfg.validate()
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    if taxonomy_dir is None:
        nodes_path, names_path = write_taxonomy(outdir / "taxonomy")
    else:
        tax_dir = Path(taxonomy_dir)
        nodes_path, names_path = tax_dir / "nodes.dmp", tax_dir / "names.dmp"
        if not (nodes_path.exists() and names_path.exists()):
            nodes_path, names_path = write_taxonomy(tax_dir)

    rng = np.random.default_rng(cfg.seed)
    truth = _build_design(cfg, rng)
    truth.to_csv(outdir / "truth.tsv", sep="\t", index=False)

    n_samples = 2 * cfg.n_per_group
    samples = [f"s{s:02d}" for s in range(n_samples)]
    groups = ["control"] * cfg.n_per_group + ["treated"] * cfg.n_per_group
    meta = pd.DataFrame({"sample": samples, "group": groups})
    meta.to_csv(outdir / "meta.tsv", sep="\t", index=False)

    mu = truth["baseline_log"].to_numpy(dtype=float)
    beta = truth["true_lfc"].fillna(0.0).to_numpy(dtype=float)
    abs_ctrl = truth["absent_control"].to_numpy(dtype=bool)
    abs_trt = truth["absent_treated"].to_numpy(dtype=bool)
    probs = truth["prob_ambig"].to_numpy(dtype=float)
    ids = list(truth["feature_id"])

    # Precompute candidate equivalence sets per species
    cands_cache = [_candidate_sets(i) for i in range(N_SPECIES)]

    origin_counts = {}
    singleton_counts = {}
    cfr_paths = {}

    for sample, group in zip(samples, groups):
        is_trt = group == "treated"
        absent = abs_trt if is_trt else abs_ctrl
        log_ab = mu + (beta if is_trt else 0.0) + rng.normal(0.0, cfg.sigma_bio, N_SPECIES)
        abundance = np.where(absent, 0.0, np.exp(log_ab))
        tot_ab = float(abundance.sum())
        if tot_ab <= 0:
            raise RuntimeError("All species have zero abundance in sample " + sample)
        origin = rng.multinomial(cfg.depth, abundance / tot_ab)
        amb = rng.binomial(origin, probs)
        singles = origin - amb
        origin_counts[sample] = origin
        singleton_counts[sample] = singles

        classes: collections.Counter[tuple[int, ...]] = collections.Counter()
        for i, n_amb in enumerate(amb):
            if singles[i]:
                classes[(i,)] += int(singles[i])
            if n_amb:
                sets, weights = cands_cache[i]
                draws = rng.multinomial(int(n_amb), weights)
                for cset, cnt in zip(sets, draws):
                    if cnt:
                        classes[cset] += int(cnt)

        cfr_path = outdir / f"{sample}.cfr.tsv"
        cfr_paths[sample] = cfr_path
        rid_idx = 0
        with cfr_path.open("w") as fh:
            fh.write(HEADER)
            for hits, n_reads in sorted(classes.items()):
                lines_tpl = "".join(
                    f"r{{}}\tref{TAXID_OFFSET + j}\t{TAXID_OFFSET + j}\t900\t0\t100\t100\t{len(hits)}\n"
                    for j in hits
                )
                for rid in range(rid_idx, rid_idx + n_reads):
                    fh.write(lines_tpl.format(*([rid] * len(hits))))
                rid_idx += n_reads
        if rid_idx != cfg.depth:
            raise AssertionError(f"Generated {rid_idx} reads != depth {cfg.depth} for {sample}")

    pd.DataFrame(origin_counts, index=ids).rename_axis("feature_id").to_csv(outdir / "origin.tsv", sep="\t")
    pd.DataFrame(singleton_counts, index=ids).rename_axis("feature_id").to_csv(outdir / "singleton.tsv", sep="\t")
    pd.DataFrame({"sample": samples, "report": [f"{s}.cfr.tsv" for s in samples]}).to_csv(
        outdir / "reports.tsv", sep="\t", index=False
    )

    info = {
        "config": asdict(cfg),
        "nodes": str(nodes_path),
        "names": str(names_path),
        "n_species": N_SPECIES,
        "n_samples": n_samples,
    }
    (outdir / "sim_config.json").write_text(json.dumps(info, indent=2) + "\n")
    return info


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Generate synthetic per-read datasets for simulation benchmarks.")
    p.add_argument("-o", "--outdir", required=True, type=Path)
    p.add_argument("--regime", choices=REGIMES, default="sz_leakage")
    p.add_argument("--depth", type=int, default=20_000)
    p.add_argument("--ambig-prob", type=float, default=None,
                   help="Override ambiguity probability (default: regime-specific gradient 0.10-0.70 or 0.50)")
    p.add_argument("--n-per-group", type=int, default=6)
    p.add_argument("--seed", type=int, default=20261207)
    p.add_argument("--effect-size", type=float, default=math.log(4.0))
    p.add_argument("--sigma-bio", type=float, default=0.40)
    p.add_argument("--taxonomy-dir", type=Path, default=None)
    args = p.parse_args(argv)
    cfg = SimConfig(
        regime=args.regime,
        depth=args.depth,
        ambig_prob=args.ambig_prob,
        n_per_group=args.n_per_group,
        seed=args.seed,
        effect_size=args.effect_size,
        sigma_bio=args.sigma_bio,
    )
    generate_dataset(args.outdir, cfg, taxonomy_dir=args.taxonomy_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
