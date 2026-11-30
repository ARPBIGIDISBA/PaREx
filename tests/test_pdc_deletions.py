import pytest

from PDC_run import _parse_del, _fmt_del, merge_deletions_preserve


@pytest.mark.parametrize("token, expected", [
    ("G229-", (229, 229, "G", "G")),
    ("G229-Y230del", (229, 230, "G", "Y")),
    ("Y230-G229del", (229, 230, "G", "Y")),  # rango invertido se normaliza
    (" G229- ", (229, 229, "G", "G")),
    ("T105A", None),
    ("nt28_35del", None),
    ("", None),
])
def test_parse_del(token, expected):
    assert _parse_del(token) == expected


def test_fmt_del():
    assert _fmt_del(229, 229, "G", "G") == "G229del"
    assert _fmt_del(229, 231, "G", "A") == "G229-A231del"


def test_merge_consecutive_and_keep_others_in_place():
    items = ["T5A", "G229-", "Y230-", "A231-", "L300P", "G400-", "Y402-"]
    assert merge_deletions_preserve(items) == [
        "T5A", "G229-A231del", "L300P", "G400del", "Y402del"]


def test_merge_overlapping_ranges():
    assert merge_deletions_preserve(["G229-Y230del", "Y230-", "V231-"]) == ["G229-V231del"]


def test_merge_does_not_mutate_input():
    items = ["G229-", "Y230-"]
    merge_deletions_preserve(items)
    assert items == ["G229-", "Y230-"]


def test_merge_empty():
    assert merge_deletions_preserve([]) == []
