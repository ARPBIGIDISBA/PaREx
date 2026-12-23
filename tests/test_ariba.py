"""ARIBA: construcción de bases (ariba_prepare_db) y ejecución/resumen (ariba_run) con ARIBA simulado."""
import csv
import json
from pathlib import Path

import pandas as pd
import pytest

import ariba_prepare_db as prep
import ariba_run

# ------------------------------- ariba_prepare_db -------------------------------


def test_sanitize_and_collisions():
    used = set()
    assert prep.sanitize("aac(6')-Ib_1_M21682", used) == "aac_6__-Ib_1_M21682"
    assert prep.sanitize("aac(6')-Ib_1_M21682", used) == "aac_6__-Ib_1_M21682.2"
    assert prep.sanitize("aac[6']-Ib_1_M21682", used) == "aac_6__-Ib_1_M21682.3"
    assert prep.sanitize("blaOXA-50_1_AY306130", used) == "blaOXA-50_1_AY306130"


@pytest.fixture
def resfinder_src(tmp_path):
    src = tmp_path / "resfinder_db"
    src.mkdir()
    (src / "aminoglycoside.fsa").write_text(">aac(6')-Ib_1_M21682\nATGAAA\n>ant(2'')-Ia_1_X04555\nATGCCC\n")
    (src / "beta-lactam.fsa").write_text(">blaVIM-2_1_AF191564 extra text\nATG\nGGG\n>aac(6')-Ib_1_M21682\nATGAAA\n")
    (src / "all.fsa").write_text(">noseusa_1_X\nATG\n")
    (src / "phenotypes.txt").write_text(
        "Gene_accession no.\tClass\tPhenotype\tPMID\n"
        "aac(6')-Ib_1_M21682\tAminoglycoside\tAmikacin, Tobramycin\t1\n"
        "blaVIM-2_1_AF191564\tBeta-lactam\tMeropenem, Imipenem\t2\n")
    (src / "VERSION").write_text("2.4.0\n")
    return src


def test_resfinder_records(resfinder_src):
    recs = list(prep.resfinder_records(str(resfinder_src)))
    names = [r[0] for r in recs]
    assert names == ["aac(6')-Ib_1_M21682", "ant(2'')-Ia_1_X04555", "blaVIM-2_1_AF191564"]   # sin all.fsa ni duplicados
    by = {r[0]: r for r in recs}
    assert by["blaVIM-2_1_AF191564"][1] == "ATGGGG"
    assert by["aac(6')-Ib_1_M21682"][2] == {"gene": "aac(6')-Ib", "accession": "M21682",
                                            "phenotypes": "amikacin, tobramycin", "class": "Aminoglycoside"}
    assert by["ant(2'')-Ia_1_X04555"][2]["phenotypes"] == ""


def card_json(path):
    def model(name, aro, mtype, seqs, cats):
        return {"ARO_name": name, "ARO_accession": aro, "model_type": mtype,
                "ARO_category": {str(i): {"category_aro_class_name": c, "category_aro_name": n}
                                 for i, (c, n) in enumerate(cats)},
                "model_sequences": {"sequence": {sid: {"dna_sequence": {"sequence": s}} for sid, s in seqs.items()}}}
    data = {
        "_version": "3.2.9", "_comment": "x",
        "1": model("VIM-2", "3002271", "protein homolog model", {"100": "ATGAAA"},
                   [("AMR Gene Family", "VIM beta-lactamase"), ("Drug Class", "carbapenem"),
                    ("Drug Class", "penam"), ("Resistance Mechanism", "antibiotic inactivation")]),
        "2": model("gyrA T83I", "3003", "protein variant model", {"200": "ATG"}, []),
        "3": model("NoDNA", "4", "protein homolog model", {"300": ""}, []),
    }
    path.write_text(json.dumps(data))
    return path


def test_card_records(tmp_path):
    recs = list(prep.card_records(str(card_json(tmp_path / "card.json"))))
    assert len(recs) == 1
    name, seq, ann = recs[0]
    assert (name, seq) == ("VIM-2_ARO3002271_100", "ATGAAA")
    assert ann == {"gene": "VIM-2", "aro": "ARO:3002271", "gene_family": "VIM beta-lactamase",
                   "drug_class": "carbapenem | penam", "mechanism": "antibiotic inactivation",
                   "model_type": "protein homolog model"}
    assert prep.card_version(str(tmp_path / "card.json")) == "3.2.9"


def test_build_resfinder_without_prepareref(tmp_path, resfinder_src):
    out = tmp_path / "out"
    assert prep.build("resfinder", str(resfinder_src), str(out), prepareref=False)
    assert (out / "refs.fa").read_text().splitlines()[0] == ">aac_6__-Ib_1_M21682"
    assert (out / "refs.tsv").read_text().splitlines()[0] == "aac_6__-Ib_1_M21682\t1\t0\t.\t.\taac(6')-Ib"
    with open(out / "annotations.tsv", newline="") as f:
        ann = list(csv.DictReader(f, delimiter="\t"))
    assert list(ann[0]) == prep.ANNOTATION_FIELDS["resfinder"]
    assert ann[0]["source_name"] == "aac(6')-Ib_1_M21682"
    version = (out / "VERSION.txt").read_text()
    assert "source_version: 2.4.0" in version and "references: 3" in version
    assert not (out / "ariba_db").exists()


def test_build_prepareref_replaces_previous_db(tmp_path, resfinder_src, monkeypatch):
    out = tmp_path / "out"
    (out / "ariba_db").mkdir(parents=True)
    (out / "ariba_db" / "old").write_text("x")
    calls = []

    def fake(cmd, **kwargs):
        calls.append(cmd)
        assert not Path(cmd[-1]).exists()          # prepareref no acepta un directorio existente
        Path(cmd[-1]).mkdir()
        return True
    monkeypatch.setattr(prep, "execute_command", fake)
    assert prep.build("resfinder", str(resfinder_src), str(out), ariba_cmd=("docker", "ariba"))
    assert calls[0][:5] == ["docker", "ariba", "prepareref", "-f", str(out / "refs.fa")]
    assert calls[0][-1] == str(out / "ariba_db")


# ------------------------------- ariba_run: report -------------------------------

REPORT_COLS = ["ariba_ref_name", "ref_name", "gene", "var_only", "flag", "reads", "cluster", "ref_len",
               "ref_base_assembled", "pc_ident", "ctg", "ctg_len", "ctg_cov", "known_var", "var_type", "var_seq_type",
               "known_var_change", "has_known_var", "ref_ctg_change", "ref_ctg_effect"]


def report(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["#" + "\t".join(REPORT_COLS)]
    for r in rows:
        d = {"ariba_ref_name": r["ref_name"], "gene": "1", "var_only": "0", "flag": "27", "reads": "100",
             "ctg_len": "900", "ctg_cov": "35.1", "known_var": ".", **r}
        lines.append("\t".join(str(d.get(c, ".")) for c in REPORT_COLS))
    path.write_text("\n".join(lines) + "\n")
    return str(path)


def hit_row(ref, ref_len=800, assembled=800, ident="99.5", cluster="cl1", ctg="cl1.l15.c4.ctg.1", flag="27",
            change=".", seq_type="."):
    return {"ref_name": ref, "cluster": cluster, "ref_len": ref_len, "ref_base_assembled": assembled,
            "pc_ident": ident, "ctg": ctg, "flag": flag, "ref_ctg_change": change, "var_seq_type": seq_type}


def hit(ref_id, flag=27, identity=100.0, coverage=100.0, mutations=()):
    return {"ref_id": ref_id, "cluster": "c", "flag": flag, "ref_len": 800, "identity": identity, "coverage": coverage,
            "ctg": "k", "ctg_cov": "30", "mutations": list(mutations)}


def test_parse_report_keeps_variants_as_mutations(tmp_path):
    f = report(tmp_path / "report.tsv", [
        hit_row("refA", flag="539", change="P162A", seq_type="p"),     # una fila por variante: un hit con todas
        hit_row("refA", flag="539", change="G240S", seq_type="p"),
        hit_row("refA", flag="539", change="A12T", seq_type="n"),      # cambio de nucleótido: no es mutación traducida
        hit_row("refA", flag="539", change="P162A", seq_type="p"),     # repetida: una vez
        hit_row("refB", ref_len=1000, assembled=500, ident="98"),
        hit_row("refC", ident=".", flag="64"),                         # sin ensamblar: se ignora
        hit_row("refD", assembled="."),
    ])
    hits = {h["ref_id"]: h for h in ariba_run.parse_report(f)}
    assert set(hits) == {"refA", "refB", "refD"}
    assert hits["refA"]["mutations"] == ["P162A", "G240S"] and hits["refA"]["flag"] == 539
    assert hits["refA"]["coverage"] == 100 and hits["refA"]["identity"] == 99.5
    assert hits["refB"]["coverage"] == 50 and hits["refB"]["mutations"] == []
    assert hits["refD"]["coverage"] == 0


def test_parse_report_keeps_every_contig(tmp_path):
    # WS8 blaOXA-2: one reference over three contigs (flag 15, region assembled twice): no row is merged away
    f = report(tmp_path / "report.tsv", [
        hit_row("refA", ref_len=828, assembled=117, ctg="c.ctg.1", flag="15"),
        hit_row("refA", ref_len=828, assembled=828, ctg="c.ctg.2", flag="15"),
        hit_row("refA", ref_len=828, assembled=126, ctg="c.ctg.3", flag="15"),
    ])
    hits = ariba_run.parse_report(f)
    assert [(h["ctg"], round(h["coverage"])) for h in hits] == [("c.ctg.1", 14), ("c.ctg.2", 100), ("c.ctg.3", 15)]


def test_resfinder_rows_intrinsic_then_flag():
    hits = [hit("r1", flag=27), hit("r2", flag=539, mutations=["P162A"]), hit("r3", flag=15, coverage=100.0),
            hit("r4", flag=528, coverage=40.0), hit("r5", flag=27)]
    ann = {"r1": {"gene": "aac(6')-Ib", "accession": "M21682", "phenotypes": "amikacin"},
           "r2": {"gene": "blaGES-5"}, "r3": {"gene": "blaOXA-2"}, "r4": {"gene": "floR"}, "r5": {"gene": "blaOXA-50"}}
    complete, not_complete = ariba_run.resfinder_rows(hits, ann, {"blaOXA-50"}, {27, 539})
    assert [r[0] for r in complete] == ["aac(6')-Ib", "blaGES-5"]
    assert [r[0] for r in not_complete] == ["blaOXA-2", "floR"]       # 100 % cubierto pero flag no válido
    assert len(complete[0]) == len(ariba_run.RESFINDER_HEADER)
    row = dict(zip(ariba_run.RESFINDER_HEADER, complete[1]))
    assert row["flag"] == 539 and row["mutations"] == "P162A"
    assert complete[0][1] == "100.00" and complete[0][13] == "amikacin"


def test_flag_bits_of_default_valid_flags():
    # every provisional flag has assembled (1), one contig (2) and complete_gene (8)
    assert all(f & 1 and f & 2 and f & 8 for f in ariba_run.DEFAULT_VALID_FLAGS)


def test_card_rows_filters_by_gene_or_aro():
    ann = {"x": {"gene": "VIM-2", "aro": "ARO:3002271"}, "y": {"gene": "OXA-50", "aro": "ARO:3001396"}}
    hits = [hit("x"), hit("y")]
    assert [r[0] for r in ariba_run.card_rows(hits, ann, {"ARO:3001396"})[0]] == ["VIM-2"]
    assert [r[0] for r in ariba_run.card_rows(hits, ann, {"OXA-50"})[0]] == ["VIM-2"]
    row = dict(zip(ariba_run.CARD_HEADER, ariba_run.card_rows([hit("x", mutations=["A1B", "C2D"])], ann, set())[0][0]))
    assert row["mutations"] == "A1B C2D" and row["flag"] == 27


def test_parex_class_labels():
    full, partial = hit("x", flag=27, identity=100.0), hit("x", flag=539, identity=100.0)
    assert ariba_run.parex_class("BETA-LACTAMASES", full) == "beta"
    assert ariba_run.parex_class("AMINOGLUCOSIDOS", full) == "aminoglycoside"
    assert ariba_run.parex_class("Quinolones resistance genes", full) == "fluoroquinolones"
    assert ariba_run.parex_class("INTRINSECO", full) == "intrinsic"
    assert ariba_run.parex_class("Other", full) == ariba_run.parex_class("OTHER", full) == "other"
    assert ariba_run.parex_class("algo nuevo", full) == "other"
    rule = "aminoglucosidos/SOLO SI ID ESTA AL 100% (27)"
    assert ariba_run.parex_class(rule, full) == "aminoglycoside"
    assert ariba_run.parex_class(rule, partial) == "other"
    assert ariba_run.parex_class(rule, hit("x", flag=27, identity=99.6)) == "other"


def test_card_rows_classification(tmp_path):
    f = tmp_path / "class.tsv"
    f.write_text("\ufeffCLASIFICACION PAREX\tref_id\tgene\n"
                 "BETA-LACTAMASES\tx\tVIM-2\nINTRINSECO\ty\tPDC-1\nQuinolones resistance genes\tz\tQnrVC1\n",
                 encoding="utf-8")
    classification = ariba_run.read_classification(str(f))
    assert classification == {"x": "BETA-LACTAMASES", "y": "INTRINSECO", "z": "Quinolones resistance genes"}
    # z is the ariba-renamed ref of the annotation row with ref_id z-1
    ann = {"x": {"ref_id": "x", "gene": "VIM-2"}, "y": {"ref_id": "y", "gene": "PDC-1"},
           "z_1": {"ref_id": "z", "gene": "QnrVC1"}, "w": {"ref_id": "w", "gene": "sul1"}}
    complete, _ = ariba_run.card_rows([hit("x"), hit("y"), hit("z_1"), hit("w")], ann, set(),
                                      classification=classification)
    rows = [dict(zip(ariba_run.CARD_HEADER, r)) for r in complete]
    assert [(r["name"], r["parex_class"]) for r in rows] == [("VIM-2", "beta"), ("QnrVC1", "fluoroquinolones"),
                                                            ("sul1", "")]
    assert ariba_run.read_classification(str(tmp_path / "missing.tsv")) == {}


def test_read_intrinsic_inline_comments(tmp_path):
    f = tmp_path / "intr.txt"
    f.write_text("# cabecera\nMexA   # por nombre\n\nARO:3000377\n  # solo comentario\n")
    assert ariba_run.read_intrinsic(str(f)) == {"MexA", "ARO:3000377"}


def test_fetch_card_extracts_only_card_json(tmp_path):
    import tarfile
    src = tmp_path / "rel"
    src.mkdir()
    (src / "card.json").write_text('{"_version": "9.9.9"}')
    (src / "otro.txt").write_text("x")
    archive = tmp_path / "broadstreet.tar.bz2"
    with tarfile.open(archive, "w:bz2") as tar:
        tar.add(src / "card.json", arcname="./card.json")
        tar.add(src / "otro.txt", arcname="./otro.txt")
    out = prep.fetch_card(archive.as_uri(), str(tmp_path / "work"))
    assert Path(out).read_text() == '{"_version": "9.9.9"}'
    assert sorted(p.name for p in (tmp_path / "work").iterdir()) == ["card.json"]


def test_ensure_database_builds_once(tmp_path, monkeypatch):
    calls = []

    def fake_build(db, source, out_dir, ariba_cmd=("ariba",), source_label=None, **kw):
        calls.append((db, source, out_dir, source_label))
        (Path(out_dir) / "ariba_db").mkdir(parents=True)
        return True
    monkeypatch.setattr(prep, "build", fake_build)
    out = tmp_path / "dbs" / "resfinder"
    assert prep.ensure_database("resfinder", "/src/db_resfinder", str(out))
    assert (out / "ariba_db").is_dir() and not (tmp_path / "dbs" / "resfinder.building").exists()
    assert calls == [("resfinder", "/src/db_resfinder", str(out) + ".building", "/src/db_resfinder")]
    assert prep.ensure_database("resfinder", "/src/db_resfinder", str(out)) and len(calls) == 1   # ya existe


def test_ensure_database_failures_leave_nothing(tmp_path, monkeypatch):
    out = tmp_path / "dbs" / "card"
    assert not prep.ensure_database("card", None, str(out))                       # sin source
    assert not prep.ensure_database("resfinder", "https://x/y.tar.bz2", str(out))  # solo CARD se descarga

    def failing_build(db, source, out_dir, **kw):
        (Path(out_dir) / "ariba_db").mkdir(parents=True)                         # prepareref a medias
        return False
    monkeypatch.setattr(prep, "build", failing_build)
    assert not prep.ensure_database("card", "/src/card.json", str(out))
    assert not out.exists() and not (tmp_path / "dbs" / "card.building").exists()


# ------------------------------- ariba_run completo -------------------------------

@pytest.fixture
def ariba_project(tmp_path):
    db = tmp_path / "db"
    for name, ann in (("resfinder", "ref_id\tgene\taccession\tsource_name\tphenotypes\tclass\n"
                                    "r_vim\tblaVIM-2\tAF191564\tblaVIM-2_1_AF191564\tmeropenem\tBeta-lactam\n"
                                    "r_aac\taac(6')-Ib\tM21682\taac(6')-Ib_1_M21682\tamikacin, tobramycin\tAminoglycoside\n"
                                    "r_oxa\tblaOXA-50\tAY306130\tblaOXA-50_1_AY306130\t\tBeta-lactam\n"
                                    "r_aac2\taac(3)-Ia\tX15852\taac(3)-Ia_1_X15852\tgentamicin\tAminoglycoside\n"),
                      ("card", "ref_id\tgene\taro\tgene_family\tdrug_class\tmechanism\tmodel_type\tsource_name\n"
                               "c_vim\tVIM-2\tARO:3002271\tVIM beta-lactamase\tcarbapenem | penam\tantibiotic inactivation\tphm\tx\n")):
        (db / "ariba" / name / "ariba_db").mkdir(parents=True)
        (db / "ariba" / name / "annotations.tsv").write_text(ann)
        (db / "ariba" / name / "VERSION.txt").write_text(f"database: {name}\n")
    (db / "resfinder").mkdir(parents=True)
    (db / "resfinder" / "INTRINSIC_PAER_GENES.txt").write_text("blaOXA-50\n")
    (db / "ariba" / "card" / "CLASS.tsv").write_text("CLASIFICACION PAREX\tref_id\nBETA-LACTAMASES\tc_vim\n")

    proj = tmp_path / "proj" / "P"
    (proj / "ANALYSIS_P" / "FASTQ_Trimmomatic").mkdir(parents=True)
    (proj / "SAMPLES_LIST_P").write_text("S01\nS02\nS03\n")        # S03 sin reads recortados
    for s in ("S01", "S02"):
        for r in ("R1", "R2"):
            (proj / "ANALYSIS_P" / "FASTQ_Trimmomatic" / f"{s}_trim_{r}.fastq").write_text("@r\nA\n+\nI\n")
    # resultados de resfinder_run (ensamblado) para la concordancia
    rcsv = proj / "ANALYSIS_P" / "resfinder_results" / "csv_samples"
    rcsv.mkdir(parents=True)
    (rcsv / "S01.fullcoverage.csv").write_text("name;identity\nblaVIM-2;100\naac(3)-Ia;99,8\n")
    cfg = {"PROJECTS_PATH": str(tmp_path / "proj"), "DATABASE_PATH": str(db), "ARIBA_CMD": ["ariba"],
           "ARIBA_DATABASES_PATH": str(db / "ariba"), "ARIBA_OPTIONS": [], "VALID_FLAGS": [27, 539],
           "ARIBA_DATABASES": {"resfinder": {"path": "resfinder", "intrinsic": "resfinder/INTRINSIC_PAER_GENES.txt"},
                               "card": {"path": "card", "options": ["--nucmer_min_id", "90"],
                                        "classification": "ariba/card/CLASS.tsv"},
                               "off": {"path": "ariba/none", "enabled": False}}}
    return proj, cfg


def fake_ariba(calls):
    reports = {
        ("resfinder", "S01"): [hit_row("r_vim", ident="100.0"), hit_row("r_aac", cluster="cl2", ident="99.8"),
                               hit_row("r_oxa", cluster="cl3"),
                               hit_row("r_aac2", cluster="cl4", assembled=300, flag="528")],
        ("resfinder", "S02"): [hit_row("r_vim", assembled=400)],
        ("card", "S01"): [hit_row("c_vim", ident="100.0")],
        ("card", "S02"): [],
    }

    def fake(cmd, **kwargs):
        calls.append(cmd)
        out = Path(cmd[-1])
        out.mkdir(parents=True)
        report(out / "report.tsv", reports[(out.parent.name, out.name)])
        (out / "assemblies.fa.gz").write_text("big")
        return True
    return fake


def test_ariba_run_end_to_end(ariba_project, monkeypatch):
    proj, cfg = ariba_project
    calls = []
    monkeypatch.setattr(ariba_run, "execute_command", fake_ariba(calls))
    ariba_run.ariba_run("P", config=cfg, extra_config={"force": False, "keep_output": False, "jobs": 2})
    out = proj / "ANALYSIS_P" / "ariba_results"

    assert len(calls) == 4                                   # 2 muestras x 2 bases (la desactivada no)
    card_cmd = next(c for c in calls if "card" in c[-1])
    assert card_cmd[:4] == ["ariba", "run", "--threads", card_cmd[3]] and "--nucmer_min_id" in card_cmd
    assert sorted(p.name for p in (out / "resfinder" / "S01").iterdir()) == ["report.tsv"]   # keep_output=False
    assert (out / "resfinder" / "DATABASE_VERSION.txt").exists()

    with open(out / "resfinder" / "csv_samples" / "S01.fullcoverage.csv") as f:
        rows = list(csv.reader(f, delimiter=";"))
    assert rows[0] == ariba_run.RESFINDER_HEADER
    assert [r[0] for r in rows[1:]] == ["blaVIM-2", "aac(6')-Ib"]          # blaOXA-50 intrínseco filtrado
    assert rows[2][1] == "99,80"                                           # coma decimal, como resfinder_run
    with open(out / "resfinder" / "not_complete" / "S01.not_complete.csv") as f:
        assert [r[0] for r in list(csv.reader(f, delimiter=";"))[1:]] == ["aac(3)-Ia"]   # flag 528: incompleto
    assert not (out / "resfinder" / "csv_samples" / "S01.partialcoverage.csv").exists()

    res = pd.read_excel(out / "resfinder" / "P_ariba_resfinder_summary.xlsx", index_col=0, dtype=str)
    assert res.loc["S01", "beta"] == "blaVIM-2 (100.00%)"
    assert res.loc["S01", "aminoglycoside"] == "aac(6')-Ib (99.80%)"
    card = pd.read_excel(out / "card" / "P_ariba_card_summary.xlsx", index_col=0, dtype=str).fillna("")
    assert card.loc["S01", "CARD_genes"] == "VIM-2 (100.00%)"
    assert card.loc["S01", "CARD_drug_class"] == "carbapenem, penam"
    assert card.loc["S01", "CARD_beta_lactamases"] == "VIM-2 (100.00%)" and card.loc["S01", "CARD_other"] == ""

    assert not (out / "P_ariba_vs_resfinder.xlsx").exists()               # la comparación es opcional
    assert ariba_run.ariba_compare("P", config=cfg) == str(out / "P_ariba_vs_resfinder.xlsx")
    conc = pd.read_excel(out / "P_ariba_vs_resfinder.xlsx", dtype=str).fillna("")
    got = {(r.sample, r.gene): r.status for r in conc.itertuples()}
    assert got == {("S01", "aac(3)-Ia"): "only resfinder", ("S01", "aac(6')-Ib"): "only ARIBA",
                   ("S01", "blaVIM-2"): "both", ("S02", ""): "only ARIBA run"}


def test_ariba_run_selected_databases(ariba_project, monkeypatch):
    proj, cfg = ariba_project
    calls = []
    monkeypatch.setattr(ariba_run, "execute_command", fake_ariba(calls))
    ariba_run.ariba_run("P", config=cfg, extra_config={"force": False, "ariba_databases": "card"})
    assert {Path(c[-1]).parent.name for c in calls} == {"card"}
    names = lambda sel: [n for n, _ in ariba_run.select_databases(cfg, sel)]
    assert names(None) == names("all") == ["resfinder", "card"]
    assert names("off,card") == ["off", "card"]                  # pedida a mano corre aunque esté desactivada
    assert names(["nope", "card"]) == ["card"]                   # la desconocida se ignora con error


def test_intrinsic_matches_across_databases(tmp_path):
    f = tmp_path / "intr.txt"
    f.write_text("blaOXA-50\nfosA\ncatB7\naph(3')-IIb\nARO:3000001\n")
    intr = ariba_run.read_intrinsic(str(f))
    hit = {"ref_id": "r", "identity": 100.0, "coverage": 100.0, "ref_len": 9, "ctg_cov": "", "cluster": "", "flag": 27,
           "ctg": "", "mutations": []}
    names = ["OXA-50", "FosA", "Pseudomonas aeruginosa catB7", "APH(3')-IIb", "VIM-2", "x"]
    hits = [dict(hit, ref_id=n) for n in names]
    ann = {n: {"gene": n} for n in names}
    ann["x"]["aro"] = "ARO:3000001"
    full, _ = ariba_run.card_rows(hits, ann, intr)
    assert [r[0] for r in full] == ["VIM-2"]
    full, _ = ariba_run.resfinder_rows([dict(hit, ref_id="blaOXA-50"), dict(hit, ref_id="blaVIM-2")], {}, intr)
    assert [r[0] for r in full] == ["blaVIM-2"]


def test_ariba_compare_needs_both_results(ariba_project):
    proj, cfg = ariba_project
    assert ariba_run.ariba_compare("P", config=cfg) is None


def test_ariba_run_skips_existing_report_unless_force(ariba_project, monkeypatch):
    proj, cfg = ariba_project
    calls = []
    monkeypatch.setattr(ariba_run, "execute_command", fake_ariba(calls))
    ex = {"force": False, "keep_output": True}
    ariba_run.ariba_run("P", config=cfg, extra_config=dict(ex))
    ariba_run.ariba_run("P", config=cfg, extra_config=dict(ex))
    assert len(calls) == 4
    ariba_run.ariba_run("P", config=cfg, extra_config=dict(ex, force=True))   # con force borra y relanza
    assert len(calls) == 8


def test_ariba_run_direct_file_and_missing_db(ariba_project, monkeypatch, tmp_path):
    proj, cfg = ariba_project
    calls = []
    monkeypatch.setattr(ariba_run, "execute_command", fake_ariba(calls))
    ariba_run.ariba_run("P", config=cfg, extra_config={"file": "x.fasta"})
    assert calls == [] and not (proj / "ANALYSIS_P" / "ariba_results").exists()
    cfg["ARIBA_DATABASES"] = {"resfinder": {"path": "ariba/missing"}}
    ariba_run.ariba_run("P", config=cfg, extra_config={"force": False, "keep_output": True})
    assert calls == []


def test_read_annotations_follows_ariba_rename(tmp_path):
    # ariba prepareref renames refs again ('-' -> '_') and report.tsv uses the new names
    db = tmp_path / "db"
    (db / "ariba_db").mkdir(parents=True)
    (db / "annotations.tsv").write_text("ref_id\tgene\taccession\n"
                                        "ant_2__-Ia_6_AJ871915\tant(2'')-Ia\tAJ871915\n"
                                        "blaOXA50_1_AY306130\tblaOXA-50\tAY306130\n")
    (db / "ariba_db" / "00.rename_info").write_text("ant_2__-Ia_6_AJ871915\tant_2____Ia_6_AJ871915\n")
    ann = ariba_run.read_annotations(str(db))
    assert ann["ant_2____Ia_6_AJ871915"]["gene"] == "ant(2'')-Ia"
    assert ann["ant_2__-Ia_6_AJ871915"]["gene"] == "ant(2'')-Ia"
    assert ann["blaOXA50_1_AY306130"]["gene"] == "blaOXA-50"


def test_ariba_run_uses_raw_fastq_without_trimmomatic(ariba_project, monkeypatch, caplog):
    """Like SPAdes and snippy: trimmed reads first, then the raw FASTQ (.gz or not); no FASTQ -> sample skipped."""
    proj, cfg = ariba_project
    raw = proj / "FASTQ_P"
    raw.mkdir()
    for r in ("R1", "R2"):
        (raw / f"S03_{r}_001.fastq.gz").write_text("x")
        (raw / f"S01_{r}_001.fastq.gz").write_text("x")       # S01 has trimmed reads: those win
    (proj / "SAMPLES_LIST_P").write_text("S01\nS03\nS04\n")   # S04: no FASTQ at all
    calls = []

    def fake(cmd, **kwargs):
        calls.append(cmd)
        Path(cmd[-1]).mkdir(parents=True)
        report(Path(cmd[-1]) / "report.tsv", [])
        return True
    monkeypatch.setattr(ariba_run, "execute_command", fake)
    ariba_run.ariba_run("P", config=cfg, extra_config={"force": False, "ariba_databases": "resfinder"})

    reads = {Path(c[-1]).name: (c[-3], c[-2]) for c in calls}
    assert set(reads) == {"S01", "S03"}
    assert reads["S01"][0].endswith("FASTQ_Trimmomatic/S01_trim_R1.fastq")
    assert reads["S03"] == (str(raw / "S03_R1_001.fastq.gz"), str(raw / "S03_R2_001.fastq.gz"))
    assert "running ARIBA on the raw FASTQ" in caplog.text and "No FASTQ found for S04" in caplog.text
