import pandas as pd
import pytest

import resfinder_run
from generate_excel_run import (read_csv_results, process_resfinder_samples,
                                reorder_columns, rename_columns,
                                add_gene_absence_results, add_piuAD_results)
from test_resfinder_filter import region


# ---------- read_csv_results ----------

def test_read_csv_results(tmp_path):
    f = tmp_path / "r.csv"
    f.write_text("sample_name;PDC;PDC_REFERENCE;extra\nS01;T105A;PDC-3;x\n")
    df = read_csv_results(str(f), ["PDC", "PDC_REFERENCE"])
    assert df.index.name == "STRAIN ID"
    assert list(df.columns) == ["PDC", "PDC_REFERENCE"]
    assert df.loc["S01", "PDC"] == "T105A"
    assert list(read_csv_results(str(f), ["all"]).columns) == ["PDC", "PDC_REFERENCE", "extra"]


def test_read_csv_results_missing_or_bad(tmp_path):
    assert read_csv_results(str(tmp_path / "nope.csv"), ["all"]) is None
    f = tmp_path / "r.csv"
    f.write_text("otra;PDC\nS01;x\n")
    assert read_csv_results(str(f), ["PDC"]) is None
    f.write_text("sample_name;PDC\nS01;x\n")
    assert read_csv_results(str(f), ["NOEXISTE"]) is None


# ---------- process_resfinder_samples ----------

def write_sample(dirpath, sample, regions, monkeypatch, tmp_db):
    monkeypatch.setitem(resfinder_run.config, "DATABASE_PATH", str(tmp_db))
    full, _ = resfinder_run.filter_output({"seq_regions": dict(enumerate(regions))})
    (dirpath / f"{sample}.fullcoverage.csv").write_text(full)


def test_process_resfinder_classifies_by_phenotype(tmp_path, monkeypatch):
    write_sample(tmp_path, "S01", [
        region("aac(6')-Ib", identity=99.5, phenotypes=("amikacin", "tobramycin"), qs=1, qe=500),
        region("crpP", phenotypes=("ciprofloxacin",), qs=600, qe=800),
        region("blaVIM-2", phenotypes=("meropenem",), qs=900, qe=1700),
        region("sul1", phenotypes=("sulfamethoxazole",), qs=2000, qe=2800),
    ], monkeypatch, tmp_path / "db")
    df = process_resfinder_samples(str(tmp_path))
    assert df.loc["S01", "aminoglycoside"] == "aac(6')-Ib (99.50%)"
    assert df.loc["S01", "fluoroquinolones"] == "crpP (100.00%)"
    assert df.loc["S01", "beta"] == "blaVIM-2 (100.00%)"
    assert df.loc["S01", "other"] == "sul1 (100.00%)"


def test_process_resfinder_merges_same_hit(tmp_path, monkeypatch):
    # dos genes de la BD que casan en la misma región/identidad -> "A / B"
    write_sample(tmp_path, "S02", [
        region("blaOXA-2", phenotypes=("ampicillin",), qs=10, qe=800),
        region("blaOXA-21", phenotypes=("ampicillin",), qs=10, qe=800),
    ], monkeypatch, tmp_path / "db")
    df = process_resfinder_samples(str(tmp_path))
    assert df.loc["S02", "beta"] == "blaOXA-2 / blaOXA-21 (100.00%)"


def test_process_resfinder_empty_dir(tmp_path):
    assert process_resfinder_samples(str(tmp_path)) is None


# ---------- reorder / rename ----------

def test_reorder_columns():
    df = pd.DataFrame(columns=["A", "PDC", "PA4110_ampC", "B"])
    assert list(reorder_columns(df, ["PDC"], "PA4110_ampC").columns) == ["A", "PA4110_ampC", "PDC", "B"]
    # sin columna de referencia no se pierde ninguna columna (regresión: sin snippy desaparecían oprD/PDC)
    assert list(reorder_columns(df, ["PDC"], "NOPE").columns) == ["A", "PDC", "PA4110_ampC", "B"]


def test_rename_columns_order_and_names():
    df = pd.DataFrame(
        {"PDC": ["T105A"], "PDC_REFERENCE": ["PDC-3"], "PA4110_ampC": [""],
         "oprD": ["Q142X"], "oprD_REFERENCE": ["PAO1"], "_oprD": [""],
         "other": [""], "sequence_type": ["175"], "alleles": ["x"], "beta": [""]},
        index=pd.Index(["S01"], name="STRAIN ID"))
    out = rename_columns(df)
    assert out.index.name == "Isolate ID"
    assert list(out.columns) == [
        "ST", "MLST allelic profile", "Acquired beta-lactamases", "Other acquired resistance genes",
        "PA4110_ampC", "aminoacid substitutions (vs PDC-1)", "PDC variant (RefSeq protein ID)",
        "oprD", "oprD_reference-strain"]


# ---------- gene_absence / piuAD ----------

def test_rename_columns_without_snippy_keeps_oprD_and_PDC():
    df = pd.DataFrame({"oprD": ["x"], "oprD_REFERENCE": ["y"], "PDC": ["z"], "PDC_REFERENCE": ["w"],
                       "sequence_type": [1]}, index=pd.Index(["S01"], name="STRAIN ID"))
    assert list(rename_columns(df).columns) == [
        "ST", "oprD", "oprD_reference-strain",
        "aminoacid substitutions (vs PDC-1)", "PDC variant (RefSeq protein ID)"]


def test_add_gene_absence_renames_and_merges(tmp_path):
    f = tmp_path / "ga.csv"
    f.write_text("sample_name;PA2020;PA4522\nS01;ABSENT;\nS02;;ABSENT\n")
    combined = pd.DataFrame({"PA2020_mexZ": ["G195E", ""]}, index=["S01", "S02"])
    out = add_gene_absence_results(str(f), combined)
    assert out.loc["S01", "PA2020_mexZ"] == "ABSENT (G195E)"
    assert out.loc["S02", "PA4522_ampD"] == "ABSENT"


def test_add_gene_absence_missing_file(tmp_path):
    combined = pd.DataFrame({"x": [1]}, index=["S01"])
    assert add_gene_absence_results(str(tmp_path / "no.csv"), combined) is combined


def test_add_piuAD_replaces_PA4514_column(tmp_path):
    f = tmp_path / "piu.csv"
    f.write_text("sample_name;piuA/D;piuA/D_REFERENCE\nS01;piuD;PAO1\n")
    combined = pd.DataFrame({"A": ["a"], "PA4514_piuA": ["x"], "B": ["b"]}, index=["S01"])
    out = add_piuAD_results(str(f), combined)
    assert list(out.columns) == ["A", "piuA/D", "piuA/D_REFERENCE", "B"]
    assert out.loc["S01", "piuA/D"] == "piuD"


def test_add_piuAD_snippy_without_PA4514_is_noop(tmp_path):
    f = tmp_path / "piu.csv"
    f.write_text("sample_name;piuA/D;piuA/D_REFERENCE\nS01;piuD;PAO1\n")
    combined = pd.DataFrame({"A": ["a"]}, index=["S01"])
    assert list(add_piuAD_results(str(f), combined, snippy_run=True).columns) == ["A"]


def test_process_resfinder_gentamicin_only_goes_to_other(tmp_path, monkeypatch):
    # solo tobramicina/amikacina cuentan como aminoglucósido: la gentamicina no es activa frente a P. aeruginosa
    # (Carla, 2026-12-10)
    write_sample(tmp_path, "S03", [region("aac(3)-Ia", phenotypes=("gentamicin",))], monkeypatch, tmp_path / "db")
    df = process_resfinder_samples(str(tmp_path))
    assert df.loc["S03", "aminoglycoside"] == ""
    assert "aac(3)-Ia" in df.loc["S03", "other"]
