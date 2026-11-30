import pytest

from modules.blast_functions import get_differences


@pytest.mark.parametrize("hsps", [-1, {}, {"qseq": "A", "hseq": "A"}])
def test_invalid_hsps_returns_empty(hsps):
    assert get_differences(hsps, "x") == []


def test_nucleotide_insertion():
    hsps = {"qseq": "AC-GT", "hseq": "ACAGT", "midline": "|| ||"}
    assert get_differences(hsps, "x") == ["nt3ins1"]


def test_nucleotide_deletion():
    hsps = {"qseq": "ACAGT", "hseq": "AC-GT", "midline": "|| ||"}
    assert get_differences(hsps, "x") == ["nt3del1"]


def test_nucleotide_mode_ignores_substitutions():
    # Comportamiento actual: en modo nucleótido solo se reportan indels.
    hsps = {"qseq": "ACGT", "hseq": "ACTT", "midline": "|| |"}
    assert get_differences(hsps, "x") == []


def test_protein_substitution_and_stop():
    hsps = {"qseq": "MKLV", "hseq": "MRL*", "midline": "M L "}
    assert get_differences(hsps, "x", nucleotide_protein="protein") == ["K2R", "V4X"]


def test_protein_positions_use_query_from():
    hsps = {"qseq": "MKLV", "hseq": "MRLV", "midline": "M+LV", "query_from": 10}
    assert get_differences(hsps, "x", nucleotide_protein="protein") == ["K11R"]


def test_protein_insertion():
    hsps = {"qseq": "MK-LV", "hseq": "MKALV", "midline": "MK LV"}
    assert get_differences(hsps, "x", nucleotide_protein="protein") == ["K2insA"]
