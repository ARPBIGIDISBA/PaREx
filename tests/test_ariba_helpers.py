"""ariba_run: write_csv, card_summary y concordance (resfinder del ensamblado frente a ARIBA de las lecturas)."""
import ariba_run


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def test_write_csv_decimal_comma_only_when_asked(tmp_path):
    f = tmp_path / "a.csv"
    ariba_run.write_csv(f, ["name", "identity"], [["blaVIM-2", 99.5], ["crpP", 100.0]], decimal_comma=True)
    assert f.read_text() == "name;identity\nblaVIM-2;99,5\ncrpP;100,0\n"
    ariba_run.write_csv(f, ["name", "identity"], [["Pseudomonas aeruginosa catB7", 99.5]], decimal_comma=False)
    assert f.read_text() == "name;identity\nPseudomonas aeruginosa catB7;99.5\n"   # se sobrescribe, no se añade


def test_card_summary_joins_multivalued_fields(tmp_path):
    header = ";".join(ariba_run.CARD_HEADER) + "\n"
    write(tmp_path / "S01.fullcoverage.csv", header +
          "OXA-50;3000;OXA beta-lactamase;cephalosporin | penam;antibiotic inactivation;99.6;100;789;30;r1;c1;\n"
          "MexA;3000;RND pump | MFP;fluoroquinolone | penam;antibiotic efflux;100.0;100;1152;40;r2;c2;\n")
    write(tmp_path / "S02.fullcoverage.csv", header)                     # sin genes
    write(tmp_path / "S03.partialcoverage.csv", header)                  # parcial: no entra
    df = ariba_run.card_summary(str(tmp_path))
    assert list(df.index) == ["S01", "S02"]
    assert df.loc["S01", "CARD_genes"] == "OXA-50 (99.6%), MexA (100.0%)"
    assert df.loc["S01", "CARD_drug_class"] == "cephalosporin, fluoroquinolone, penam"
    assert df.loc["S01", "CARD_gene_family"] == "MFP, OXA beta-lactamase, RND pump"
    # 4 grupos PaREx (aminoglucósidos, quinolonas, betalactamasas, otros), genes, familia, clase, mecanismo, mutaciones
    assert df.loc["S02"].tolist() == [""] * 9


def test_card_summary_without_files_is_none(tmp_path):
    assert ariba_run.card_summary(str(tmp_path)) is None


def test_concordance_statuses(tmp_path):
    res, ari = tmp_path / "res", tmp_path / "ari"
    write(res / "S01.fullcoverage.csv", "name;identity\nblaVIM-2;100,00\ncrpP;99,50\n")
    write(ari / "S01.fullcoverage.csv", "name;identity\nblaVIM-2;99,90\nsul1;100,00\n")
    write(res / "S02.fullcoverage.csv", "name;identity\naac(6')-Ib;100,00\n")   # S02 sin ARIBA
    write(ari / "S03.fullcoverage.csv", "name;identity\n")                       # S03 sin resfinder, sin genes
    df = ariba_run.concordance(str(res), str(ari))
    assert df.values.tolist() == [
        ["S01", "blaVIM-2", "both", "100,00", "99,90"],
        ["S01", "crpP", "only resfinder", "99,50", ""],
        ["S01", "sul1", "only ARIBA", "", "100,00"],
        ["S02", "", "only resfinder run", "", ""],
        ["S03", "", "only ARIBA run", "", ""],
    ]


def test_concordance_empty_dirs(tmp_path):
    df = ariba_run.concordance(str(tmp_path / "a"), str(tmp_path / "b"))
    assert df.empty and list(df.columns) == ["sample", "gene", "status", "resfinder_identity", "ariba_identity"]
