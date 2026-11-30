import pytest

import resfinder_run


def region(name, aln=800, ref=800, identity=100.0, phenotypes=("amikacin",), qs=1, qe=800):
    return {
        "name": name, "alignment_length": aln, "ref_seq_length": ref, "identity": identity,
        "ref_start_pos": 1, "ref_end_pos": aln, "ref_id": f"{name}_1_X0000",
        "query_id": "NODE_1_length_1000_cov_10", "query_start_pos": qs, "query_end_pos": qe,
        "ref_acc": "X0000", "grade": 3, "phenotypes": list(phenotypes),
    }


@pytest.fixture
def intrinsic_db(tmp_path, monkeypatch):
    (tmp_path / "resfinder").mkdir()
    (tmp_path / "resfinder" / "INTRINSIC_PAER_GENES.txt").write_text(
        "# genes intrínsecos\nblaOXA-50\n\ncatB7\n")
    monkeypatch.setitem(resfinder_run.config, "DATABASE_PATH", str(tmp_path))


def rows(csv):
    return csv.strip().split("\n")[1:]


def test_full_vs_partial_and_decimal_comma(intrinsic_db):
    data = {"seq_regions": {
        "a": region("aac(6')-Ib", identity=99.5),
        "b": region("blaVIM-2", aln=700, ref=800, phenotypes=("meropenem",)),
    }}
    full, partial = resfinder_run.filter_output(data)
    assert full.startswith("name;identity;coverage;")
    assert [r.split(";")[0] for r in rows(full)] == ["aac(6')-Ib"]
    assert rows(full)[0].split(";")[1] == "99,5"  # decimales con coma (Excel ES)
    assert [r.split(";")[0] for r in rows(partial)] == ["blaVIM-2"]
    assert rows(partial)[0].split(";")[2] == "87,5"


def test_intrinsic_genes_are_ignored(intrinsic_db):
    data = {"seq_regions": {"a": region("blaOXA-50"), "b": region("catB7")}}
    full, partial = resfinder_run.filter_output(data)
    assert rows(full) == [] and rows(partial) == []


def test_crpP_always_full(intrinsic_db):
    full, _ = resfinder_run.filter_output({"seq_regions": {"a": region("crpP", aln=100, ref=200)}})
    assert [r.split(";")[0] for r in rows(full)] == ["crpP"]


def test_missing_intrinsic_file_filters_nothing(tmp_path, monkeypatch):
    monkeypatch.setitem(resfinder_run.config, "DATABASE_PATH", str(tmp_path))
    full, _ = resfinder_run.filter_output({"seq_regions": {"a": region("blaOXA-50")}})
    assert len(rows(full)) == 1
