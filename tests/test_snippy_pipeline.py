"""
snippy: lista de polimorfismos -> CSV procesado por muestra (VCF anotado por snpEff) -> combined_snippy.xlsx,
y snippy_run de principio a fin con snippy simulado. Todo sintético.
"""
import csv

import pandas as pd
import pytest

import snippy_run

SHEETS = ["Extended_resistome", "Basic_resistome", "Cefidorocol_resistome", "Hypermutation"]

# Lista de polimorfismos (formato de PaREX-databases/snippy): GENE_LOCUS, GENE_NAME, POLYMORPHISMS
POLY = {
    "Extended_resistome": [("PA4110", "ampC", "T105A (PDC-3), V205L."), ("PA0958", "oprD", "-"),
                           ("PA4522", "-", "")],
    "Basic_resistome": [("PA4110", "ampC", "T105A (PDC-3), V205L.")],
    "Cefidorocol_resistome": [("PA4514", "piuA", "")],
    "Hypermutation": [("PA3620", "mutS", "")],
}


@pytest.fixture
def snippy_db(tmp_path, monkeypatch):
    db = tmp_path / "db" / "snippy"
    db.mkdir(parents=True)
    with pd.ExcelWriter(db / "polymorphisms.xlsx", engine="openpyxl") as w:
        for sheet, rows in POLY.items():
            pd.DataFrame(rows, columns=["GENE_LOCUS", "GENE_NAME ", "POLYMORPHISMS"]).to_excel(w, sheet_name=sheet, index=False)
    (db / "PAO1.gbk").write_text("LOCUS x\n")
    monkeypatch.setitem(snippy_run.config, "DATABASE_PATH", str(tmp_path / "db"))
    monkeypatch.setitem(snippy_run.config, "POLYMORPHISMS", "polymorphisms.xlsx")
    monkeypatch.setitem(snippy_run.config, "REFERENCE", "PAO1.gbk")
    return db / "polymorphisms.xlsx"


def ann(locus, p, c, impact="MODERATE", effect="missense_variant"):
    # snpEff ANN: Allele|Annotation|Impact|Gene_Name|Gene_ID|Feature_Type|Feature_ID|Biotype|Rank|HGVS.c|HGVS.p|...
    return f"G|{effect}|{impact}|{locus}|{locus}|transcript|{locus}|protein_coding|1/1|{c}|{p}|1/1|1/1|1/1|"


def write_vcf(path, records):
    lines = ["##fileformat=VCFv4.2",
             "##contig=<ID=NC_002516,length=6264404>",
             '##INFO=<ID=ANN,Number=.,Type=String,Description="snpEff">',
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    for i, anns in enumerate(records):
        lines.append(f"NC_002516\t{1000 + i * 10}\t.\tA\tG\t100\t.\tANN={','.join(anns)}")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")
    return str(path)


def processed(out_dir, sample):
    with open(out_dir / "processed" / f"{sample}_snippy.csv", newline="") as f:
        return list(csv.reader(f, delimiter=";"))


# ------------------------------ read_data_from_file ------------------------------

def test_read_polymorphisms(snippy_db):
    data = snippy_run.read_data_from_file(str(snippy_db))
    assert set(data) == set(SHEETS)
    # quita anotaciones entre paréntesis y el punto final; "-" como gen -> ""
    assert data["Extended_resistome"]["PA4110"] == {"gene": "ampC", "polymorphisms": ["T105A", "V205L"]}
    assert data["Extended_resistome"]["PA4522"]["gene"] == ""
    assert data["Extended_resistome"]["PA0958"]["polymorphisms"] == ["-"]


# ------------------------------ process_output ------------------------------

def test_process_output_filters_and_marks_known(tmp_path, snippy_db):
    vcf = write_vcf(tmp_path / "S01" / "snps.vcf", [
        [ann("PA4110", "p.Thr105Ala", "c.313A>G")],                  # conocido -> filtered vacío
        [ann("PA4110", "p.Gly183Asp", "c.548G>A")],                  # nuevo
        [ann("PA0958", "p.Gln142*", "c.424C>T", impact="HIGH", effect="stop_gained")],
        [ann("PA9999", "p.Ala1Val", "c.2C>T")],                      # locus fuera de la lista
        [ann("PA4110", "p.Leu10Leu", "c.30G>A", impact="LOW", effect="synonymous_variant")],
    ])
    out = tmp_path / "out"
    snippy_run.process_output(vcf, "S01", str(out))
    rows = processed(out, "S01")
    assert rows[0] == ["locus", "genes", "P.", "changes", "filtered_mutations", "C."]
    assert rows[1:] == [
        ["PA4110", "ampC", "Thr105Ala", "T105A", "", "313A>G"],
        ["PA4110", "ampC", "Gly183Asp", "G183D", "G183D", "548G>A"],
        ["PA0958", "oprD", "Gln142*", "Q142Stop", "Q142Stop", "424C>T"],
    ]


def test_process_output_frameshift_uses_c_notation(tmp_path, snippy_db):
    vcf = write_vcf(tmp_path / "S01" / "snps.vcf", [
        [ann("PA0958", "p.Ala10fs", "c.28_35delGCCGGCCA", impact="HIGH", effect="frameshift_variant")]])
    out = tmp_path / "out"
    snippy_run.process_output(vcf, "S01", str(out))
    assert processed(out, "S01")[1][3:5] == ["nt28_35del", "nt28_35del"]


# ------------------------------ combined_excel_files ------------------------------

def write_processed(out, sample, rows):
    d = out / "processed"
    d.mkdir(parents=True, exist_ok=True)
    with open(d / f"{sample}_snippy.csv", "w", newline="") as f:
        w = csv.writer(f, delimiter=";")
        w.writerow(["locus", "genes", "P.", "changes", "filtered_mutations", "C."])
        w.writerows(rows)


def test_combined_excel(tmp_path, snippy_db):
    out = tmp_path / "out"
    write_processed(out, "S01", [
        ["PA4110", "ampC", "Gly183Asp", "G183D", "G183D", ""],
        ["PA4110", "ampC", "Thr105Ala", "T105A", "", ""],
        ["PA0958", "oprD", "Gln142*", "Q142Stop", "Q142Stop", ""],
    ])
    write_processed(out, "S02", [])
    snippy_run.combined_excel_files(["S01\n", "S02", "S03"], str(out))   # S03 sin CSV: se ignora

    xls = pd.read_excel(out / "combined_snippy.xlsx", sheet_name=None, index_col=0, dtype=str)
    assert list(xls) == ["Extended_resistome", "Extended_resistome_clean", "Basic_resistome", "Basic_resistome_clean"]
    ext, clean = xls["Extended_resistome"], xls["Extended_resistome_clean"]
    assert list(ext.columns) == ["PA4110_ampC", "PA0958_oprD", "PA4522_"]
    assert ext.loc["S01", "PA4110_ampC"] == "T105A,G183D"      # ordenado por posición
    assert clean.loc["S01", "PA4110_ampC"] == "G183D"          # sin polimorfismos conocidos
    assert ext.loc["S01", "PA0958_oprD"] == "Q142Stop"
    assert "S02" not in ext.index and "S03" not in ext.index  # comportamiento actual: sin mutaciones no hay fila
    assert not (out / "combined_snippy_full.xlsx").exists()


def test_combined_excel_full_hyperresistome(tmp_path, snippy_db):
    out = tmp_path / "out"
    write_processed(out, "S01", [["PA3620", "mutS", "", "R123H", "R123H", ""]])
    snippy_run.combined_excel_files(["S01"], str(out), generate_full_hyperresistome=True)
    full = pd.read_excel(out / "combined_snippy_full.xlsx", sheet_name=None, index_col=0, dtype=str)
    assert len(full) == 8
    assert full["Hypermutation"].loc["S01", "PA3620_mutS"] == "R123H"


# ------------------------------ snippy_run completo ------------------------------

def test_snippy_run_end_to_end(tmp_path, snippy_db, monkeypatch):
    proj = tmp_path / "proj" / "P"
    (proj / "SAMPLES_LIST_P").parent.mkdir(parents=True)
    (proj / "SAMPLES_LIST_P").write_text("S01\nS02\n")
    trim = proj / "ANALYSIS_P" / "FASTQ_Trimmomatic"
    trim.mkdir(parents=True)
    for s in ("S01", "S02"):
        for r in ("R1", "R2"):
            (trim / f"{s}_trim_{r}.fastq").write_text("@r\nA\n+\nI\n")

    calls = []

    def fake_snippy(cmd):
        outdir = cmd[cmd.index("--outdir") + 1]
        calls.append(cmd[cmd.index("--R1") + 1])
        from pathlib import Path
        sample = Path(outdir).name
        recs = [[ann("PA4110", "p.Gly183Asp", "c.548G>A")]] if sample == "S01" else []
        write_vcf(Path(outdir) / "snps.vcf", recs)
        return True
    monkeypatch.setattr(snippy_run, "execute_command", fake_snippy)

    cfg = dict(snippy_run.config, PROJECTS_PATH=str(tmp_path / "proj"), SNIPPY_PATH="snippy", SNIPPY_OPTIONS=[])
    snippy_run.snippy_run("P", config=cfg, extra_config={"force": True, "keep_output": True, "file": None,
                                                          "add_full_hyperresistome": False})
    assert [c.endswith("_trim_R1.fastq") for c in calls] == [True, True]   # usa los FASTQ recortados
    out = proj / "ANALYSIS_P" / "snippy_results"
    ext = pd.read_excel(out / "combined_snippy.xlsx", sheet_name="Extended_resistome", index_col=0, dtype=str)
    assert ext.loc["S01", "PA4110_ampC"] == "G183D"
