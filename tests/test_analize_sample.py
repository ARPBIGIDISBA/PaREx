import pytest

from blast_json import blast_json, hsp
from modules.blast_functions import analize_sample

WT = "ATGAAACCC"


def test_nucleotide_wild_type(tmp_path):
    f = blast_json(tmp_path / "a.json", 9, [[hsp(WT, WT, "|" * 9)]])
    r = analize_sample(f, "PAO1", "nucleotide", cover_limit=0)
    assert (r["gaps"], r["identity"], r["differences"]) == (0, 100, [])


def test_nucleotide_picks_best_bitscore_across_contigs(tmp_path):
    f = blast_json(tmp_path / "a.json", 9, [
        [hsp(WT, "ATGAAAC-C", "||||||| |", bit_score=100)],
        [hsp(WT, WT, "|" * 9, bit_score=900)],
    ])
    r = analize_sample(f, "PAO1", "nucleotide", cover_limit=0)
    assert r["bit_score"] == 900 and r["differences"] == []


def test_nucleotide_deletion(tmp_path):
    f = blast_json(tmp_path / "a.json", 9, [[hsp(WT, "ATGA-ACCC", "|||| ||||")]])
    r = analize_sample(f, "PAO1", "nucleotide", cover_limit=0)
    assert r["differences"] == ["nt5del1"]


@pytest.mark.parametrize("mode", ["nucleotide", "protein"])
def test_no_hits_is_deleted_list(tmp_path, mode):
    f = blast_json(tmp_path / "a.json", 9, [])
    r = analize_sample(f, "PAO1", mode)
    assert r["differences"] == ["deleted"]
    assert (r["gaps"], r["bit_score"], r["identity"]) == (-1, -1, -1)


@pytest.mark.parametrize("mode", ["nucleotide", "protein"])
def test_below_cover_limit_is_deleted(tmp_path, mode):
    f = blast_json(tmp_path / "a.json", 100, [[hsp(WT, WT, "|" * 9)]])
    r = analize_sample(f, "PAO1", mode, cover_limit=90)
    assert r["differences"] == ["deleted"]


def test_protein_substitutions_and_stop(tmp_path):
    f = blast_json(tmp_path / "a.json", 5, [[hsp("MKLVA", "MRLV*", "M LV ")]], program="tblastn")
    r = analize_sample(f, "PDC-1", "protein", cover_limit=90)
    assert r["differences"] == ["K2R", "A5X"]
    assert r["name"] == "PDC-1" and r["gaps"] == 0
