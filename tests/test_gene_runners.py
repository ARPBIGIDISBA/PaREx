"""oprD, piuAD y gene_absence de principio a fin con BLAST falso (JSON sintéticos)."""
import csv

import pytest

from blast_json import hsp

WT = "ATGAAACCCGGG"          # 12 nt
SNP = "ATGAAGCCCGGG"         # sinónimo/no -> gaps 0, identidad < 100
DEL = "ATGAAA---GGG"
MID_WT = "|" * 12


def cfg(tmp_path):
    return {"PROJECTS_PATH": str(tmp_path / "proj"), "DATABASE_PATH": str(tmp_path / "db"),
            "BLAST_OPTIONS": [], "BLASTN_OPTIONS": []}


def touch(path, text=">x\nA\n"):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def read_rows(tmp_path, step, project="P"):
    f = tmp_path / "proj" / project / f"ANALYSIS_{project}" / f"{step}_results" / f"{project}_{step}_results.csv"
    with open(f, newline="") as fh:
        return list(csv.reader(fh, delimiter=";"))


@pytest.fixture
def assembly(tmp_path):
    a = tmp_path / "S01.fasta"
    touch(a)
    return str(a)


# ------------------------------- oprD -------------------------------

@pytest.fixture
def oprd_db(tmp_path):
    for ref in ("PAO1", "PA14"):
        touch(tmp_path / "db" / "oprD" / "nucleotide" / f"oprD_{ref}_nucleotide.fasta")
        touch(tmp_path / "db" / "oprD" / "protein" / f"oprD_{ref}_protein.fasta")


def run_oprd(tmp_path, assembly):
    import oprD_run
    oprD_run.oprD_run("P", config=cfg(tmp_path), direct_file=assembly, extra_config={"file": None})
    return read_rows(tmp_path, "oprD")


def test_oprd_wild_type_picks_best_reference(tmp_path, assembly, oprd_db, fake_blast):
    r = fake_blast("oprD_run")
    r["oprD_PAO1_nucleotide.fasta"] = (12, [[hsp(WT, SNP, "|||||.||||||", bit_score=100)]])
    r["oprD_PA14_nucleotide.fasta"] = (12, [[hsp(WT, WT, MID_WT, bit_score=200)]])
    rows = run_oprd(tmp_path, assembly)
    assert rows[0] == ["sample_name", "oprD", "oprD_REFERENCE", "bit_score", "gaps", "identity"]
    assert rows[1][:3] == ["S01", "WT", "PA14"]


def test_oprd_nucleotide_indel(tmp_path, assembly, oprd_db, fake_blast):
    r = fake_blast("oprD_run")
    r["oprD_PAO1_nucleotide.fasta"] = (12, [[hsp(WT, DEL, "||||||   |||")]])
    rows = run_oprd(tmp_path, assembly)
    # convención actual: posición 1-based del ÚLTIMO nt borrado (7-9 -> nt9)
    assert rows[1][:3] == ["S01", "nt9del3", "PAO1"]


def test_oprd_substitution_goes_to_protein(tmp_path, assembly, oprd_db, fake_blast):
    r = fake_blast("oprD_run")
    r["oprD_PAO1_nucleotide.fasta"] = (12, [[hsp(WT, SNP, "|||||.||||||")]])
    r["oprD_PAO1_protein.fasta"] = (4, [[hsp("MKPG", "MQPG", "M PG")]])
    rows = run_oprd(tmp_path, assembly)
    assert rows[1][:3] == ["S01", "K2Q", "PAO1"]
    assert len(rows[1]) == 6


def test_oprd_no_hits_is_deleted(tmp_path, assembly, oprd_db, fake_blast):
    fake_blast("oprD_run")
    rows = run_oprd(tmp_path, assembly)
    assert rows[1][:3] == ["S01", "deleted", "deleted"]


# ------------------------------- piuAD -------------------------------

@pytest.fixture
def piu_db(tmp_path):
    for f in ("PA4514_piuA.fasta", "PALES_48941_piuD.fasta"):
        touch(tmp_path / "db" / "piuAD" / "nucleotide" / f)
        touch(tmp_path / "db" / "piuAD" / "protein" / f)


def run_piu(tmp_path, assembly):
    import piuAD
    piuAD.piuAD_run("P", config=cfg(tmp_path), direct_file=assembly, extra_config={"file": None})
    return read_rows(tmp_path, "piuAD")


def test_piuad_wild_type_piuD(tmp_path, assembly, piu_db, fake_blast):
    r = fake_blast("piuAD")
    r["PA4514_piuA.fasta"] = (12, [[hsp(WT, SNP, "|||||.||||||", bit_score=50)]])
    r["PALES_48941_piuD.fasta"] = (12, [[hsp(WT, WT, MID_WT, bit_score=300)]])
    rows = run_piu(tmp_path, assembly)
    assert rows[1][:3] == ["S01", "WT", "piuD"]


def test_piuad_protein_uses_best_reference(tmp_path, assembly, piu_db, fake_blast):
    # regresión: antes usaba la última referencia del bucle (piuD)
    # piuA es la mejor referencia y tiene una sustitución -> el BLAST de proteína debe ser contra piuA
    r = fake_blast("piuAD")
    r["PA4514_piuA.fasta"] = (12, [[hsp(WT, SNP, "|||||.||||||", bit_score=300)]])
    r["PALES_48941_piuD.fasta"] = (12, [[hsp(WT, WT[:6] + "TTTTTT", "||||||      ", bit_score=10)]])
    rows = run_piu(tmp_path, assembly)
    protein_queries = fake_blast.calls[2:]
    assert protein_queries == ["PA4514_piuA.fasta"]
    assert rows[1][2] == "piuA"


# ---------------------------- gene_absence ----------------------------

@pytest.fixture
def ga_db(tmp_path):
    base = tmp_path / "db" / "gene_absence" / "fasta_sequences"
    touch(base / "PA2020.fasta")
    touch(base / "PA4522.fasta")
    touch(base / "PA4522_extra" / "PA4522b.fasta")


def run_ga(tmp_path, assembly):
    import gene_absence_run
    gene_absence_run.gene_absence_run("P", config=cfg(tmp_path), direct_file=assembly, extra_config={"file": None})
    rows = read_rows(tmp_path, "gene_absence")
    return dict(zip(rows[0], rows[1]))


def test_gene_absence_present_and_deleted(tmp_path, assembly, ga_db, fake_blast):
    r = fake_blast("gene_absence_run")
    r["PA2020.fasta"] = (12, [[hsp(WT, WT, MID_WT)]])
    # PA4522 sin hits -> Deleted; su extra presente -> ""
    r["PA4522b.fasta"] = (12, [[hsp(WT, WT, MID_WT)]])
    row = run_ga(tmp_path, assembly)
    assert row == {"sample_name": "S01", "PA2020": "", "PA4522": "Deleted", "PA4522b": ""}


def test_gene_absence_all_deleted(tmp_path, assembly, ga_db, fake_blast):
    fake_blast("gene_absence_run")
    row = run_ga(tmp_path, assembly)
    assert row == {"sample_name": "S01", "PA2020": "Deleted", "PA4522": "Deleted", "PA4522b": "Deleted"}


def test_oprd_blast_failure_does_not_crash(tmp_path, assembly, oprd_db, monkeypatch):
    # Si BLAST falla para todas las referencias, `results` nunca se asigna (rama gaps==-1 de oprD_run)
    import oprD_run
    monkeypatch.setattr(oprD_run, "execute_command", lambda cmd: False)
    rows = run_oprd(tmp_path, assembly)
    assert rows[1][:3] == ["S01", "deleted", "deleted"]


def test_oprd_missing_start_codon_is_not_wild_type(tmp_path, assembly, oprd_db, fake_blast):
    r = fake_blast("oprD_run")
    # el alineamiento empieza en el nt 4: los 3 primeros (ATG) no casan, el resto es idéntico salvo 1 SNP
    # cobertura 39/42 = 93 % (> 90 %), como WS11 (99,8 %): sin el chequeo de extremos saldría WT por la proteína
    ref = "AAACCCGGG" * 4 + "TTT"
    snp = ref[:5] + "G" + ref[6:]
    r["oprD_PA14_nucleotide.fasta"] = (42, [[hsp(ref, snp, "|||||." + "|" * 33, query_from=4, bit_score=500)]])
    r["oprD_PA14_protein.fasta"] = (14, [[hsp("KPGKPGKPGKPGF", "KPGKPGKPGKPGF", "KPGKPGKPGKPGF", query_from=2)]])
    rows = run_oprd(tmp_path, assembly)
    assert rows[1][2] == "PA14"
    assert rows[1][1] == "Not complete (4-42)"  # criterio de Carla (2026-12-01): como antes de dic-2025


# ---- "Not complete" también en piuAD, gene_absence y PDC (decisión del usuario, 2026-12-01) ----
# Hit con cobertura alta (93 %) pero sin los 3 primeros nt de la referencia (codón de inicio).

NC_REF = "AAACCCGGG" * 4 + "TTT"
NC_SNP = NC_REF[:5] + "G" + NC_REF[6:]
NC_HIT = (42, [[hsp(NC_REF, NC_SNP, "|||||." + "|" * 33, query_from=4, bit_score=500)]])
NC_PROT = (14, [[hsp("KPGKPGKPGKPGF", "KPGKPGKPGKPGF", "KPGKPGKPGKPGF", query_from=2)]])


def test_piuad_missing_start_codon_is_not_complete(tmp_path, assembly, piu_db, fake_blast):
    r = fake_blast("piuAD")
    r["PA4514_piuA.fasta"] = NC_HIT
    rows = run_piu(tmp_path, assembly)
    assert rows[1][:3] == ["S01", "Not complete (4-42)", "piuA"]
    assert len(rows[1]) == len(rows[0])


def test_gene_absence_incomplete_gene_is_not_complete(tmp_path, assembly, ga_db, fake_blast):
    r = fake_blast("gene_absence_run")
    r["PA2020.fasta"] = NC_HIT
    r["PA4522.fasta"] = (12, [[hsp(WT, WT, MID_WT)]])
    row = run_ga(tmp_path, assembly)
    assert row["PA2020"] == "Not complete (4-42)"
    assert row["PA4522"] == "" and row["PA4522b"] == ""
