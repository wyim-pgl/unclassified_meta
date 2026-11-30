from io import BytesIO

import pandas as pd
import pytest

from s09_composition import parse_kreport, kreport_percentages

def report(*rows):
    return BytesIO("".join(f"0.00\t{n}\t0\t-\t{taxid}\ttaxon\n" for taxid, n in rows).encode())

def test_missing_clades_and_measured_zero():
    root_only = parse_kreport(report((0, 4), (1, 6)))
    has_detail = parse_kreport(report((0, 4), (1, 6), (2, 5), (10239, 0)))
    no_input = parse_kreport(report((0, 0), (1, 0), (2, 0), (286, 0)))
    table = kreport_percentages(pd.DataFrame([root_only, has_detail, no_input]))
    assert list(table.input_fragments) == [10, 10, 0]
    assert list(table.root_classified) == [6, 6, 0]
    assert list(table.unclassified) == [4, 4, 0]
    assert table.kreport_taxonomy.tolist()[:2] == ["root_and_unclassified_only", "includes_lower_taxa"]
    assert pd.isna(table.Viruses[0]) and pd.isna(table.Viruses_pct[0])
    assert table.Viruses[1] == 0 and table.Viruses_pct[1] == 0
    assert table.Bacteria_pct[1] == 50 and pd.isna(table.Homo[1])
    assert pd.isna(table.pseudomonas_pct_of_bacteria[2]) and pd.isna(table.unclassified_pct[2])

@pytest.mark.parametrize("rows", [[(0, 2)], [(1, 2)], [(0, 0), (1, 2), (1, 1)]])
def test_unusable_denominator_fails(rows):
    with pytest.raises(ValueError):
        parse_kreport(report(*rows))
