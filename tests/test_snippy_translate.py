import pandas as pd
import pytest

from snippy_run import translate_amino_acid, update_dataframe


@pytest.mark.parametrize("p, c, expected", [
    ("p.Thr105Ala", "", ["T105A"]),
    ("p.Gly229_Tyr230del", "", ["G229_Y230del"]),
    ("p.Trp50*", "", ["W50Stop"]),
    # snpEff también escribe el codón de parada como Ter: tiene que dar lo mismo que *
    ("p.Trp50Ter", "", ["W50Stop"]),
    ("p.Gln10Ter", "", ["Q10Stop"]),
    ("p.Gln142Ter", "", ["Q142Stop"]),
    # p.Ter142Ter es una parada que se mantiene (stop_retained), no una parada ganada
    ("p.Ter142Ter", "", ["Ter142Ter"]),
    ("p.Ter443ext*?", "", ["Ter443ext"]),
    ("p.Ter443ext", "", ["Ter443ext"]),
    # frameshift: se usa la notación c. (nt)
    ("p.Ala10fs", "c.28_35delGCCGGCCA", ["nt28_35del"]),
    ("p.Ala10fs", "c.28dupG", ["nt28dupG"]),
    # sustitución múltiple: solo primer y último cambio
    ("p.AlaGlyThr10ValGlySer", "", ["A10V", "T12S"]),
])
def test_translate_amino_acid(p, c, expected):
    assert translate_amino_acid(p, c) == expected


def test_update_dataframe_appends_and_creates_columns():
    df = pd.DataFrame(columns=["oprD"])
    update_dataframe(df, "s1", "oprD", "A1B")
    update_dataframe(df, "s1", "oprD", "C2D")
    update_dataframe(df, "s1", "ampD", "X")
    assert df.loc["s1", "oprD"] == "A1B, C2D"
    assert df.loc["s1", "ampD"] == "X"
