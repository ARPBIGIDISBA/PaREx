"""
Pasos que parten de FASTQ (novaseq, trimmomatic, SPAdes) y mlst, con las herramientas simuladas:
execute_command se sustituye por un falso que crea las salidas que crearía la herramienta.
"""
import csv
import gzip
import json
from pathlib import Path

import pytest

FASTQ = b"@r1\nACGT\n+\nIIII\n"


def cfg(tmp_path, **extra):
    return {"PROJECTS_PATH": str(tmp_path / "proj"), "DATABASE_PATH": str(tmp_path / "db"), **extra}


@pytest.fixture
def project(tmp_path):
    p = tmp_path / "proj" / "P"
    p.mkdir(parents=True)
    (p / "SAMPLES_LIST_P").write_text("S01\nS02\n")
    return p


def raw_fastq(project, sample, gz=True):
    d = project / "FASTQ_P"
    d.mkdir(exist_ok=True)
    for r in ("R1", "R2"):
        if gz:
            with gzip.open(d / f"{sample}_{r}_001.fastq.gz", "wb") as f:
                f.write(FASTQ)
        else:
            (d / f"{sample}_{r}_001.fastq").write_bytes(FASTQ)


# ------------------------------- novaseq -------------------------------

def test_novaseq_merges_lanes_in_order(tmp_path, project):
    import novaseq_run
    d = project / "FASTQ_P"
    for lane in (1, 2):
        ld = d / f"S01_L{lane}_ds.abc123"
        ld.mkdir(parents=True)
        for r in ("R1", "R2"):
            (ld / f"S01_S1_L00{lane}_{r}_001.fastq.gz").write_bytes(f"{r}-L{lane};".encode())
    novaseq_run.novaseq_run("P", config=cfg(tmp_path), extra_config={"force": False, "keep_output": True})
    assert (d / "S01_L001_R1_001.fastq.gz").read_bytes() == b"R1-L1;R1-L2;"
    assert (d / "S01_L001_R2_001.fastq.gz").read_bytes() == b"R2-L1;R2-L2;"


def test_novaseq_without_lane_folders_does_nothing(tmp_path, project):
    import novaseq_run
    (project / "FASTQ_P").mkdir()
    novaseq_run.novaseq_run("P", config=cfg(tmp_path), extra_config={"force": False, "keep_output": True})
    assert list((project / "FASTQ_P").iterdir()) == []


# ------------------------------- trimmomatic -------------------------------

@pytest.fixture
def fake_trimmomatic(monkeypatch):
    import trimmomatic_run
    calls = []

    def fake(cmd):
        calls.append(cmd)
        outputs = [a for a in cmd if "_trim_" in str(a)]   # 1P 1U 2P 2U, sin depender de la posición
        assert len(outputs) == 4
        for o in outputs:
            if o.endswith(".gz"):
                with gzip.open(o, "wb") as f:
                    f.write(FASTQ)
            else:
                Path(o).write_bytes(FASTQ)
        return True
    monkeypatch.setattr(trimmomatic_run, "execute_command", fake)
    return calls


def run_trim(tmp_path, force=False):
    import trimmomatic_run
    trimmomatic_run.trimmomatic_run("P", config=cfg(tmp_path, TRIMMOMATIC_JAR_PATH="trimmomatic.jar",
                                                    TRIMMOMATIC_OPTIONS=["SLIDINGWINDOW:4:20"]),
                                    extra_config={"force": force, "keep_output": True})


def test_trimmomatic_outputs_unzipped_R1_R2(tmp_path, project, fake_trimmomatic):
    raw_fastq(project, "S01")
    raw_fastq(project, "S02", gz=False)
    run_trim(tmp_path)
    out = project / "ANALYSIS_P" / "FASTQ_Trimmomatic"
    assert sorted(p.name for p in out.iterdir() if p.is_file()) == [
        "S01_trim_R1.fastq", "S01_trim_R2.fastq", "S02_trim_R1.fastq", "S02_trim_R2.fastq"]
    assert (out / "S01_trim_R1.fastq").read_bytes() == FASTQ
    cmd = fake_trimmomatic[0]
    assert cmd[:4] == ["java", "-jar", "trimmomatic.jar", "PE"] and cmd[-1] == "SLIDINGWINDOW:4:20"
    assert [Path(a).name for a in cmd if "_trim_" in str(a)] == [
        "S01_trim_1P.fastq.gz", "S01_trim_1U.fastq.gz", "S01_trim_2P.fastq.gz", "S01_trim_2U.fastq.gz"]


def test_trimmomatic_missing_fastq_skips_sample(tmp_path, project, fake_trimmomatic):
    raw_fastq(project, "S01")
    run_trim(tmp_path)
    assert len(fake_trimmomatic) == 1


def test_trimmomatic_second_run_is_skipped(tmp_path, project, fake_trimmomatic):
    raw_fastq(project, "S01")
    run_trim(tmp_path)
    run_trim(tmp_path)
    assert len(fake_trimmomatic) == 1


# ------------------------------- SPAdes -------------------------------

@pytest.fixture
def fake_spades(monkeypatch):
    import SPAdes_run
    calls = []

    def fake(cmd):
        calls.append(cmd)
        out = Path(cmd[cmd.index("-o") + 1])
        out.mkdir(parents=True, exist_ok=True)     # SPAdes crea su directorio de salida
        (out / "contigs.fasta").write_text(">NODE_1\nACGT\n")
        (out / "spades.log").write_text("ok\n")
        (out / "K21").mkdir(exist_ok=True)
        return True
    monkeypatch.setattr(SPAdes_run, "execute_command", fake)
    return calls


def run_spades(tmp_path, **extra):
    import SPAdes_run
    SPAdes_run.SPAdes_run("P", config=cfg(tmp_path, SPADES_PATH="spades.py", SPADES_OPTIONS=["--isolate"]),
                          extra_config={"force": False, "keep_output": True, **extra})
    return tmp_path / "proj" / "P" / "ANALYSIS_P" / "denovo_assemblies_SPAdes"


def test_spades_prefers_trimmed_and_renames(tmp_path, project, fake_spades):
    trim = project / "ANALYSIS_P" / "FASTQ_Trimmomatic"
    trim.mkdir(parents=True)
    for r in ("R1", "R2"):
        (trim / f"S01_trim_{r}.fastq").write_bytes(FASTQ)
    raw_fastq(project, "S01")
    raw_fastq(project, "S02")                       # S02 sin recortar -> usa el FASTQ crudo
    out = run_spades(tmp_path)
    inputs = [(Path(c[c.index("-1") + 1]).name, Path(c[c.index("-2") + 1]).name) for c in fake_spades]
    assert inputs == [("S01_trim_R1.fastq", "S01_trim_R2.fastq"), ("S02_R1_001.fastq.gz", "S02_R2_001.fastq.gz")]
    assert (out / "S01.SPAdes.denovoassembly.fasta").exists() and (out / "S02.SPAdes.denovoassembly.fasta").exists()
    assert not (out / "contigs.fasta").exists()


def test_spades_skips_existing_assembly_unless_force(tmp_path, project, fake_spades):
    raw_fastq(project, "S01")
    out = run_spades(tmp_path)
    run_spades(tmp_path)
    assert len(fake_spades) == 1
    run_spades(tmp_path, force=True)
    assert len(fake_spades) == 2


def test_spades_clean_output_keeps_assembly_and_log(tmp_path, project, fake_spades):
    raw_fastq(project, "S01")
    out = run_spades(tmp_path, keep_output=False)
    # quedan el ensamblado y el log de SPAdes; desaparece el directorio de trabajo
    assert sorted(p.name for p in out.iterdir()) == ["S01.SPAdes.denovoassembly.fasta", "S01.spades.log"]


def test_spades_with_direct_file_does_nothing(tmp_path, project, fake_spades):
    raw_fastq(project, "S01")
    run_spades(tmp_path, file=str(tmp_path / "x.fasta"))
    assert fake_spades == []


# ------------------------------- mlst -------------------------------

def test_mlst_parses_json_and_sorts_alleles(tmp_path, project, monkeypatch):
    import mlst_run
    asm = project / "ANALYSIS_P" / "denovo_assemblies_SPAdes"
    asm.mkdir(parents=True)
    (asm / "S01.SPAdes.denovoassembly.fasta").write_text(">c\nA\n")   # S02 sin ensamblado: sin fila

    def fake(cmd):
        out = cmd[cmd.index("--json") + 1]
        label = cmd[cmd.index("--label") + 1]
        Path(out).write_text(json.dumps([{"id": label, "scheme": "paeruginosa", "sequence_type": "175",
                                          "alleles": {"trpE": "3", "acsA": "28", "aroE": "22"}}]))
        return True
    monkeypatch.setattr(mlst_run, "execute_command", fake)
    mlst_run.mlst_run("P", config=cfg(tmp_path, MLST_PATH="mlst", MLST_OPTIONS=[]),
                      extra_config={"force": False, "keep_output": True})
    with open(project / "ANALYSIS_P" / "mlst_results" / "P_mlst_results.csv", newline="") as f:
        rows = list(csv.reader(f, delimiter=";"))
    assert rows == [["sample_name", "scheme", "sequence_type", "alleles"],
                    ["S01", "paeruginosa", "175", "acsA(28) aroE(22) trpE(3)"]]
