"""Verification suite for benchmarks.cami2_l1_eval (CAMI II Table S23/S24 & alias mapping)."""
from __future__ import annotations

import csv
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from benchmarks.cami2_l1_eval import summarize


def _read_table_section(tsv_path: Path) -> pd.DataFrame:
    lines = tsv_path.read_text(encoding="utf-8").splitlines()
    # Skip title row (row 0) and stop at first blank line before footnotes
    body_lines: list[str] = []
    for ln in lines[1:]:
        if not ln.strip():
            break
        body_lines.append(ln)
    rows = list(csv.DictReader(body_lines, delimiter="\t"))
    return pd.DataFrame(rows)


def test_cami2_l1_eval_reproduces_tables_and_taxid_exclusions(tmp_path):
    out_dir = tmp_path / "regenerated"
    res = subprocess.run(
        [sys.executable, "-m", "benchmarks.cami2_l1_eval", str(out_dir)],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    assert "marine Genus UM_background_em 5 of 5" in res.stdout
    assert "plant Genus UM_background_em 5 of 5" in res.stdout
    assert "-0.019585%" in res.stdout
    assert "-0.950936%" in res.stdout

    t23 = _read_table_section(out_dir / "Table_S23.tsv")
    t24 = _read_table_section(out_dir / "Table_S24.tsv")
    assert len(t23) == 10
    assert len(t24) == 20

    # Verify community totals use the 5 individual rows without double-counting pooled rows
    for comm, exp_input, exp_uncl, exp_panel in [
        ("Marine", 83239833, 3307081, 582542.39),
        ("Plant-associated", 83099002, 13153188, 1181230.77),
    ]:
        sub = t23[t23["Community"] == comm]
        assert sub["Input pairs"].astype(int).sum() == exp_input
        assert sub["Unclassified pairs"].astype(int).sum() == exp_uncl
        assert sub["Panel weight (pairs)"].astype(float).sum() == pytest.approx(exp_panel, abs=0.02)

    # Verify marine genus named pairs exclude the 135,076 pairs mapped to taxid 1912503 -> 0
    mar_g = t24[(t24["Community"] == "Marine") & (t24["Rank"] == "Genus")]
    assert mar_g["Named pairs"].astype(int).sum() == 80333813

    # Verify paired comparisons: 10/10 genus reductions vs Background EM, 9/10 vs Post-hoc EM
    g_rows = t24[t24["Rank"] == "Genus"]
    assert (g_rows["Joint EM"].astype(float) < g_rows["Background EM"].astype(float)).sum() == 10
    assert (g_rows["Joint EM"].astype(float) < g_rows["Post-hoc EM"].astype(float)).sum() == 9


def test_cami2_l1_eval_rejects_tampered_inputs(tmp_path):
    in_copy = tmp_path / "input"
    shutil.copytree(summarize.SRC, in_copy)
    aliases_file = in_copy / "aliases.tsv"
    aliases_file.write_text(aliases_file.read_text(encoding="utf-8") + "truth\tS\t999999\t0\n", encoding="utf-8")
    with pytest.raises(ValueError, match="aliases.tsv"):
        summarize.build(tmp_path / "out", input_dir=in_copy)
