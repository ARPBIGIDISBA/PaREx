"""--jobs: misma salida y mismo orden que en secuencial; una muestra que falla no para al resto."""
import time

import pytest

from blast_json import hsp
from modules.general_functions import run_parallel
from test_gene_runners import WT, SNP, DEL, MID_WT, cfg, touch, read_rows

SAMPLES = [f"S{i:02d}" for i in range(1, 9)]


# ------------------------------ run_parallel ------------------------------

@pytest.mark.parametrize("jobs", [None, 0, 1, 4])
def test_run_parallel_keeps_order(jobs):
    def slow(x):
        time.sleep((len(SAMPLES) - int(x[1:])) * 0.002)  # las primeras tardan más
        return x.lower()
    assert run_parallel(slow, SAMPLES, jobs) == [s.lower() for s in SAMPLES]


@pytest.mark.parametrize("jobs", [1, 4])
def test_run_parallel_isolates_failures(jobs):
    def f(x):
        if x == "S03":
            raise RuntimeError("boom")
        return x
    out = run_parallel(f, SAMPLES, jobs)
    assert out[2] is None
    assert [o for o in out if o] == [s for s in SAMPLES if s != "S03"]


# ------------------------- runners con varias muestras -------------------------

@pytest.fixture
def project(tmp_path):
    """Proyecto P con SAMPLES_LIST y ensamblados (la lista se lee vía read_args, sin --file)."""
    p = tmp_path / "proj" / "P"
    touch(p / "SAMPLES_LIST_P", "\n".join(SAMPLES) + "\n")
    for s in SAMPLES:
        touch(p / "ANALYSIS_P" / "denovo_assemblies_SPAdes" / f"{s}.SPAdes.denovoassembly.fasta")
    for ref in ("PAO1", "PA14"):
        touch(tmp_path / "db" / "oprD" / "nucleotide" / f"oprD_{ref}_nucleotide.fasta")
        touch(tmp_path / "db" / "oprD" / "protein" / f"oprD_{ref}_protein.fasta")
    base = tmp_path / "db" / "gene_absence" / "fasta_sequences"
    touch(base / "PA2020.fasta")
    touch(base / "PA4522.fasta")
    return tmp_path


def oprd_responses(r):
    """Resultado distinto por muestra para que un desorden se note."""
    for i, s in enumerate(SAMPLES):
        kind = i % 3
        if kind == 0:
            r[(s, "oprD_PAO1_nucleotide.fasta")] = (12, [[hsp(WT, WT, MID_WT, bit_score=100 + i)]])
        elif kind == 1:
            r[(s, "oprD_PA14_nucleotide.fasta")] = (12, [[hsp(WT, DEL, "||||||   |||", bit_score=100 + i)]])
        else:
            r[(s, "oprD_PAO1_nucleotide.fasta")] = (12, [[hsp(WT, SNP, "|||||.||||||", bit_score=100 + i)]])
            r[(s, "oprD_PAO1_protein.fasta")] = (4, [[hsp("MKPG", "MQPG", "M PG")]])


def run_oprd(tmp, jobs):
    import oprD_run
    oprD_run.oprD_run("P", config=cfg(tmp), extra_config={"file": None, "jobs": jobs})
    return read_rows(tmp, "oprD")


def test_oprd_parallel_equals_sequential(project, fake_blast):
    r = fake_blast("oprD_run")
    oprd_responses(r)
    fake_blast.delay = 0.005
    seq = run_oprd(project, 1)
    par = run_oprd(project, 4)
    assert [row[0] for row in seq[1:]] == SAMPLES
    assert par == seq
    assert [row[1] for row in seq[1:4]] == ["WT", "nt9del3", "K2Q"]


def test_oprd_parallel_failing_sample_does_not_stop_others(project, fake_blast):
    r = fake_blast("oprD_run")
    oprd_responses(r)
    r[("S03", "oprD_PAO1_nucleotide.fasta")] = RuntimeError("blast crashed")
    rows = run_oprd(project, 4)
    assert [row[0] for row in rows[1:]] == [s for s in SAMPLES if s != "S03"]


def test_gene_absence_parallel_equals_sequential(project, fake_blast):
    import gene_absence_run
    r = fake_blast("gene_absence_run")
    for i, s in enumerate(SAMPLES):
        if i % 2:
            r[(s, "PA2020.fasta")] = (12, [[hsp(WT, WT, MID_WT)]])
    fake_blast.delay = 0.005
    out = {}
    for jobs in (1, 4):
        gene_absence_run.gene_absence_run("P", config=cfg(project), extra_config={"file": None, "jobs": jobs})
        out[jobs] = read_rows(project, "gene_absence")
    assert out[4] == out[1]
    assert [row[0] for row in out[1][1:]] == SAMPLES
    col = out[1][0].index("PA2020")
    assert [row[col] for row in out[1][1:3]] == ["Deleted", ""]
