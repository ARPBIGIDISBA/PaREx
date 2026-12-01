"""
PDC_run de principio a fin con BLAST simulado: run_blast/execute_command/analize_sample
se sustituyen por respuestas preparadas por referencia PDC. Sin binarios ni datos reales.
"""
import csv

import pytest

import PDC_run

HEADER = ["sample_name", "PDC", "PDC_REFERENCE", "bit_score", "gaps", "identity"]
NO_HIT = {"gaps": -1, "bit_score": -1, "identity": -1, "hsps": [], "differences": "deleted"}


def hit(bit, gaps=0, identity=99.0, diffs=()):
    return {"gaps": gaps, "bit_score": bit, "identity": identity, "hsps": {"score": bit},
            "differences": list(diffs)}


@pytest.fixture
def run_pdc(tmp_path, monkeypatch):
    """Devuelve (fn, calls). fn(nt_result, protein_results) ejecuta PDC_run y devuelve las filas del CSV."""
    db = tmp_path / "db" / "PDC" / "PDCs_seq"
    db.mkdir(parents=True)
    for n in (1, 3, 5):
        (db / f"PDC-{n}.fasta").write_text(f">WP_{n:09d}.1 class C beta-lactamase PDC-{n}\nMKK\n")
    (db.parent / "PDC-1nt.fasta").write_text(">PDC-1nt\nATG\n")
    asm = tmp_path / "S01.fasta"
    asm.write_text(">NODE_1\nATG\n")
    calls = []

    def fn(nt_result, protein_results):
        monkeypatch.setattr(PDC_run, "run_blast", lambda *a, **k: True)

        def fake_exec(cmd):
            calls.append(cmd[cmd.index("-query") + 1])
            return True
        monkeypatch.setattr(PDC_run, "execute_command", fake_exec)

        def fake_analize(json_file, name, mode, cover_limit=90, **kwargs):
            return dict(nt_result) if mode == "nucleotide" else dict(protein_results.get(name, NO_HIT))
        monkeypatch.setattr(PDC_run, "analize_sample", fake_analize)

        cfg = {"PROJECTS_PATH": str(tmp_path / "proj"), "DATABASE_PATH": str(tmp_path / "db"),
               "TBLASTN_OPTIONS": []}
        PDC_run.PDC_run("P", config=cfg, direct_file=str(asm),
                        extra_config={"force": True, "keep_output": True, "file": None})
        out = tmp_path / "proj" / "P" / "ANALYSIS_P" / "PDC_results" / "P_PDC_results.csv"
        with open(out, newline="") as f:
            rows = list(csv.reader(f, delimiter=";"))
        assert rows[0] == HEADER
        return rows[1:]
    return fn, calls


NT_OK = hit(1000, diffs=[])


def test_exact_match_reports_reference(run_pdc):
    fn, _ = run_pdc
    rows = fn(NT_OK, {"PDC-1": hit(800, diffs=["T105A", "G229-", "Y230-"]),
                      "PDC-3": hit(900, identity=100, diffs=[])})
    assert rows == [["S01", "T105A,G229-Y230del", "PDC-3 (WP_000000003.1)", "900", "0", "100"]]


def test_best_bitscore_new_type(run_pdc):
    fn, _ = run_pdc
    rows = fn(NT_OK, {"PDC-1": hit(800, diffs=["T105A"]), "PDC-3": hit(950), "PDC-5": hit(700)})
    assert rows == [["S01", "T105A", "new type", "950", "0", "99.0"]]


def test_stop_codon_is_non_functional(run_pdc):
    fn, _ = run_pdc
    rows = fn(NT_OK, {"PDC-1": hit(800, diffs=["T105A", "W200X"])})
    assert rows[0][1:3] == ["Non-Functional(T105A,W200X)", "Non-Functional"]


# ---------- bugs del backlog (se espera que fallen hasta arreglarlos) ----------

def test_no_protein_hit_reports_deleted(run_pdc):
    # Bug B/C: con gaps==-1 se usa `results` (último hit) y ",".join("deleted") -> "d,e,l,e,t,e,d"
    fn, _ = run_pdc
    rows = fn(NT_OK, {})
    assert rows[0][1] == "deleted"
    assert len(rows[0]) == len(HEADER)


def test_nucleotide_frameshift_row_has_all_columns(run_pdc):
    # La rama Non-Functional por nucleótido escribe 5 valores para 6 columnas (falta gaps)
    fn, _ = run_pdc
    rows = fn(hit(1000, gaps=1, identity=99.9, diffs=["nt10del1"]), {})
    assert rows[0][1:3] == ["Non-Functional (nt10del1)", "Non-Functional"]
    assert len(rows[0]) == len(HEADER)


def test_pdc1_protein_blast_runs_once(run_pdc):
    # Bug D: PDC-1 se ejecuta dos veces por muestra
    fn, calls = run_pdc
    fn(NT_OK, {"PDC-1": hit(800), "PDC-3": hit(900)})
    assert sum(c.endswith("PDC-1.fasta") for c in calls) == 1


def test_pdc1_nucleotide_not_complete(run_pdc):
    # PDC-1nt sin los primeros nt de la referencia -> "Not complete (desde-hasta)", no se clasifica por proteína
    fn, _ = run_pdc
    nt = hit(1000, identity=99.5, diffs=["Not complete (4-1194)"])
    nt["not_complete"] = True
    rows = fn(nt, {"PDC-1": hit(800), "PDC-3": hit(900, identity=100)})
    assert rows[0][1:3] == ["Not complete (4-1194)", "Not complete"]
    assert len(rows[0]) == len(HEADER)
