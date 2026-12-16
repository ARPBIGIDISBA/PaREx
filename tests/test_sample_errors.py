"""
Errores por muestra en los pasos del pipeline: si el paso sigue con las demás muestras o se para, qué queda en el
log y cómo sale la muestra en el resultado (CSV/Excel). Herramientas simuladas; todo sintético.

Cada paso deja en ANALYSIS_<P>/sample_errors/<paso>.csv las muestras que no pudo procesar, y el resumen Excel parte
de SAMPLES_LIST y las marca en la columna "Error en:" (GO-1126).
"""
import logging
from pathlib import Path

import pandas as pd
import pytest

import snippy_run
from modules.sample_errors import read_errors
from test_snippy_pipeline import ann, snippy_db, write_vcf  # noqa: F401 (snippy_db es fixture)

EXTRA = {"force": True, "keep_output": True, "file": None, "add_full_hyperresistome": False}


def touch(path, text=""):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


# =============================== snippy ===============================

def snippy_project(tmp_path, samples, with_fastq, empty=()):
    proj = tmp_path / "proj" / "P"
    touch(proj / "SAMPLES_LIST_P", "\n".join(samples) + "\n")
    for s in with_fastq:
        for r in ("R1", "R2"):
            touch(proj / "ANALYSIS_P" / "FASTQ_Trimmomatic" / f"{s}_trim_{r}.fastq",
                  "" if s in empty else "@r\nA\n+\nI\n")
    return proj


class FakeSnippy:
    """snippy simulado: escribe snps.vcf con una mutación en ampC; las muestras de `fail` devuelven False sin salida."""
    def __init__(self, fail=()):
        self.fail, self.calls = set(fail), []

    def __call__(self, cmd):
        outdir = Path(cmd[cmd.index("--outdir") + 1])
        self.calls.append(outdir.name)
        if outdir.name in self.fail:
            return False
        write_vcf(outdir / "snps.vcf", [[ann("PA4110", "p.Gly183Asp", "c.548G>A")]])
        return True


def run_snippy(tmp_path, monkeypatch, fake, **extra):
    monkeypatch.setattr(snippy_run, "execute_command", fake)
    cfg = dict(snippy_run.config, PROJECTS_PATH=str(tmp_path / "proj"), SNIPPY_PATH="snippy", SNIPPY_OPTIONS=[])
    snippy_run.snippy_run("P", config=cfg, extra_config={**EXTRA, **extra})
    out = tmp_path / "proj" / "P" / "ANALYSIS_P" / "snippy_results"
    return pd.read_excel(out / "combined_snippy.xlsx", sheet_name="Extended_resistome", index_col=0, dtype=str)


def test_snippy_sample_without_fastq_is_skipped_and_logged(tmp_path, snippy_db, monkeypatch, caplog):
    snippy_project(tmp_path, ["S01", "S02", "S03"], with_fastq=["S01", "S03"])
    fake = FakeSnippy()
    with caplog.at_level(logging.WARNING, logger="snippy_run"):
        ext = run_snippy(tmp_path, monkeypatch, fake)
    assert sorted(fake.calls) == ["S01", "S03"]                       # S02 no llega a snippy; las demás siguen
    errors = [r.getMessage() for r in caplog.records if r.levelno == logging.ERROR and r.name == "snippy_run"]
    assert errors == ["No FASTQ found for S02 (trimmed or raw); skipping snippy"]
    assert list(ext.index) == ["S01", "S03"]                          # S02 no sale en combined_snippy.xlsx...
    assert read_errors(str(tmp_path / "proj" / "P" / "ANALYSIS_P")) == {"S02": ["snippy"]}   # ...pero queda anotada


@pytest.mark.parametrize("jobs", [1, 3])
def test_snippy_all_samples_reach_excel(tmp_path, snippy_db, monkeypatch, jobs):
    samples = [f"S{i:02d}" for i in range(1, 7)]
    snippy_project(tmp_path, samples, with_fastq=samples)
    fake = FakeSnippy()
    ext = run_snippy(tmp_path, monkeypatch, fake, jobs=jobs, threads=6)
    assert sorted(fake.calls) == samples
    assert sorted(ext.index) == samples and set(ext["PA4110_ampC"]) == {"G183D"}


def test_snippy_tool_failure_does_not_stop_other_samples(tmp_path, snippy_db, monkeypatch, caplog):
    snippy_project(tmp_path, ["S01", "S02", "S03"], with_fastq=["S01", "S02", "S03"])
    with caplog.at_level(logging.WARNING, logger="snippy_run"):
        ext = run_snippy(tmp_path, monkeypatch, FakeSnippy(fail=["S02"]), jobs=2)
    assert list(ext.index) == ["S01", "S03"]
    errors = [r.getMessage() for r in caplog.records if r.levelno == logging.ERROR]
    assert "Snippy failed on sample S02" in errors
    assert any(m.startswith("snippy failed for 1 sample(s): S02") for m in errors)


def test_snippy_failed_sample_is_marked_in_summary(tmp_path, snippy_db, monkeypatch):
    # A: una muestra cuyo snippy falla no se confunde con "sin mutaciones": sale en el resumen con "Error en: snippy"
    from generate_excel_run import generate_excel_run
    snippy_project(tmp_path, ["S01", "S02", "S03"], with_fastq=["S01", "S02", "S03"])
    run_snippy(tmp_path, monkeypatch, FakeSnippy(fail=["S02"]))
    generate_excel_run("P", config={"PROJECTS_PATH": str(tmp_path / "proj"), "DATABASE_PATH": str(tmp_path / "db")})
    xls = pd.read_excel(tmp_path / "proj" / "P" / "ANALYSIS_P" / "P_summary.xlsx", sheet_name=None, index_col=0)
    for sheet, df in xls.items():
        assert list(df.index) == ["S01", "S02", "S03"], sheet
        assert df.columns[0] == "Error en:"
        assert df["Error en:"].fillna("").tolist() == ["", "snippy", ""], sheet


def test_snippy_failed_rerun_drops_old_result(tmp_path, snippy_db, monkeypatch, caplog):
    # C: con --force, si snippy falla, no se reutiliza el CSV procesado de la ejecución anterior
    snippy_project(tmp_path, ["S01"], with_fastq=["S01"])
    run_snippy(tmp_path, monkeypatch, FakeSnippy())
    with caplog.at_level(logging.WARNING, logger="snippy_run"):
        ext = run_snippy(tmp_path, monkeypatch, FakeSnippy(fail=["S01"]))
    assert "S01" not in ext.index
    assert any(r.levelno == logging.WARNING and r.getMessage().startswith("Removed previous snippy result of S01")
               for r in caplog.records)


def test_snippy_success_on_rerun_clears_error(tmp_path, snippy_db, monkeypatch):
    snippy_project(tmp_path, ["S01"], with_fastq=["S01"])
    run_snippy(tmp_path, monkeypatch, FakeSnippy(fail=["S01"]))
    assert read_errors(str(tmp_path / "proj" / "P" / "ANALYSIS_P")) == {"S01": ["snippy"]}
    run_snippy(tmp_path, monkeypatch, FakeSnippy())
    assert read_errors(str(tmp_path / "proj" / "P" / "ANALYSIS_P")) == {}


def test_snippy_raw_fastq_fallback_is_warned(tmp_path, snippy_db, monkeypatch, caplog):
    # D: sin FASTQ recortado se usa el crudo, con WARNING
    proj = snippy_project(tmp_path, ["S01"], with_fastq=[])
    for r in ("R1", "R2"):
        touch(proj / "FASTQ_P" / f"S01_{r}_001.fastq", "@r\nA\n+\nI\n")
    fake = FakeSnippy()
    with caplog.at_level(logging.WARNING, logger="snippy_run"):
        run_snippy(tmp_path, monkeypatch, fake)
    assert fake.calls == ["S01"]
    assert any(r.levelno == logging.WARNING and r.getMessage().startswith("Trimmed FASTQ not found for S01")
               for r in caplog.records)


def test_snippy_empty_fastq_is_passed_to_snippy(tmp_path, snippy_db, monkeypatch):
    # No hay comprobación previa de tamaño: el FASTQ vacío llega a snippy, que fallará (caso "fallo de la herramienta")
    snippy_project(tmp_path, ["S01"], with_fastq=["S01"], empty=["S01"])
    fake = FakeSnippy(fail=["S01"])
    ext = run_snippy(tmp_path, monkeypatch, fake)
    assert fake.calls == ["S01"] and ext.empty


# =============================== trimmomatic ===============================

FQ = "@r\nACGT\n+\nIIII\n"


def raw_project(tmp_path, samples, with_fastq):
    proj = tmp_path / "proj" / "P"
    touch(proj / "SAMPLES_LIST_P", "\n".join(samples) + "\n")
    for s in with_fastq:
        for r in ("R1", "R2"):
            touch(proj / "FASTQ_P" / f"{s}_{r}_001.fastq", FQ)
    return proj


def fake_trim(fail=()):
    def fake(cmd):
        outs = [a for a in cmd if "_trim_" in str(a)]
        sample = Path(outs[0]).name.split("_trim_")[0]
        for o in outs:                                   # trimmomatic deja salidas aunque falle a medias
            Path(o).write_text(FQ)
        return sample not in fail
    return fake


def run_trim(tmp_path, monkeypatch, fake, **extra):
    import trimmomatic_run
    monkeypatch.setattr(trimmomatic_run, "execute_command", fake)
    cfg = {"PROJECTS_PATH": str(tmp_path / "proj"), "TRIMMOMATIC_JAR_PATH": "t.jar", "TRIMMOMATIC_OPTIONS": []}
    trimmomatic_run.trimmomatic_run("P", config=cfg, extra_config={"force": False, "keep_output": True, **extra})
    return tmp_path / "proj" / "P" / "ANALYSIS_P" / "FASTQ_Trimmomatic"


def test_trimmomatic_failure_keeps_going_and_leaves_no_R1_R2(tmp_path, monkeypatch, caplog):
    raw_project(tmp_path, ["S01", "S02", "S03"], with_fastq=["S01", "S02", "S03"])
    with caplog.at_level(logging.ERROR, logger="trimmomatic_run"):
        out = run_trim(tmp_path, monkeypatch, fake_trim(fail=["S02"]), jobs=2)
    names = sorted(p.name for p in out.iterdir() if p.is_file())
    assert "S01_trim_R1.fastq" in names and "S03_trim_R1.fastq" in names
    assert "S02_trim_R1.fastq" not in names
    # quedan las salidas parciales (1P/1U/2P/2U) de la muestra fallida
    assert {n for n in names if n.startswith("S02")} == {f"S02_trim_{x}.fastq" for x in ("1P", "1U", "2P", "2U")}
    # E: el error dice qué muestra falló
    assert [r.getMessage() for r in caplog.records if r.name == "trimmomatic_run"] == [
        "Trimmomatic failed on sample S02, check the log files"]
    assert read_errors(str(out.parent)) == {"S02": ["trimmomatic"]}


def test_trimmomatic_failed_rerun_drops_old_trimmed_files(tmp_path, monkeypatch, caplog):
    # C: con --force, si Trimmomatic falla, no quedan los _trim_R1/_R2 de antes (SPAdes y snippy los usarían)
    raw_project(tmp_path, ["S01"], with_fastq=["S01"])
    run_trim(tmp_path, monkeypatch, fake_trim())
    with caplog.at_level(logging.WARNING, logger="trimmomatic_run"):
        out = run_trim(tmp_path, monkeypatch, fake_trim(fail=["S01"]), force=True)
    assert not (out / "S01_trim_R1.fastq").exists() and not (out / "S01_trim_R2.fastq").exists()
    assert sum(r.getMessage().startswith("Removed previous trimmed file of S01") for r in caplog.records) == 2


def test_trimmomatic_missing_fastq_is_logged(tmp_path, monkeypatch, caplog):
    raw_project(tmp_path, ["S01", "S02"], with_fastq=["S01"])
    with caplog.at_level(logging.ERROR, logger="trimmomatic_run"):
        out = run_trim(tmp_path, monkeypatch, fake_trim())
    assert (out / "S01_trim_R1.fastq").exists() and not (out / "S02_trim_R1.fastq").exists()
    assert any("S02" in r.getMessage() for r in caplog.records)
    assert read_errors(str(out.parent)) == {"S02": ["trimmomatic"]}


# =============================== SPAdes ===============================

def fake_spades(fail=()):
    def fake(cmd):
        work = Path(cmd[cmd.index("-o") + 1])
        work.mkdir(parents=True, exist_ok=True)
        sample = work.name[:-len("_SPAdes")]
        (work / "spades.log").write_text("log\n")
        if sample in fail:
            return False
        (work / "contigs.fasta").write_text(f">{sample}\nACGT\n")
        return True
    return fake


def run_spades(tmp_path, monkeypatch, fake, **extra):
    import SPAdes_run
    monkeypatch.setattr(SPAdes_run, "execute_command", fake)
    cfg = {"PROJECTS_PATH": str(tmp_path / "proj"), "SPADES_PATH": "spades.py", "SPADES_OPTIONS": []}
    SPAdes_run.SPAdes_run("P", config=cfg, extra_config={"force": False, "keep_output": True, **extra})
    return tmp_path / "proj" / "P" / "ANALYSIS_P" / "denovo_assemblies_SPAdes"


def test_spades_failure_keeps_going_without_assembly(tmp_path, monkeypatch, caplog):
    raw_project(tmp_path, ["S01", "S02", "S03"], with_fastq=["S01", "S02", "S03"])
    with caplog.at_level(logging.ERROR, logger="SPAdes_run"):
        out = run_spades(tmp_path, monkeypatch, fake_spades(fail=["S02"]), jobs=3)
    assert sorted(p.name for p in out.glob("*.denovoassembly.fasta")) == [
        "S01.SPAdes.denovoassembly.fasta", "S03.SPAdes.denovoassembly.fasta"]
    assert (out / "S02_SPAdes").is_dir()                     # queda el directorio de trabajo para revisar
    # E: el error dice qué muestra falló
    assert [r.getMessage() for r in caplog.records if r.name == "SPAdes_run"] == ["SPAdes assembly failed on sample S02"]
    assert read_errors(str(out.parent)) == {"S02": ["SPAdes"]}


def test_spades_failed_rerun_drops_old_assembly(tmp_path, monkeypatch, caplog):
    # C: con --force, si SPAdes falla, no queda el ensamblado anterior (lo usarían los demás pasos)
    raw_project(tmp_path, ["S01"], with_fastq=["S01"])
    run_spades(tmp_path, monkeypatch, fake_spades())
    with caplog.at_level(logging.WARNING, logger="SPAdes_run"):
        out = run_spades(tmp_path, monkeypatch, fake_spades(fail=["S01"]), force=True)
    assert not (out / "S01.SPAdes.denovoassembly.fasta").exists()
    assert any(r.levelno == logging.WARNING and r.getMessage().startswith("Removed previous assembly of S01")
               for r in caplog.records)


def test_spades_fallback_to_raw_fastq_is_warned(tmp_path, monkeypatch, caplog):
    # D: sin FASTQ recortado (p. ej. porque Trimmomatic falló) se ensambla el crudo, con WARNING
    raw_project(tmp_path, ["S01"], with_fastq=["S01"])
    with caplog.at_level(logging.INFO, logger="SPAdes_run"):
        run_spades(tmp_path, monkeypatch, fake_spades())
    assert any(r.levelno == logging.WARNING and r.getMessage().startswith("Trimmed FASTQ not found for S01")
               for r in caplog.records)


def test_spades_sample_without_fastq_is_skipped(tmp_path, monkeypatch, caplog):
    raw_project(tmp_path, ["S01", "S02"], with_fastq=["S01"])
    calls = []
    fake = fake_spades()
    with caplog.at_level(logging.WARNING, logger="SPAdes_run"):
        out = run_spades(tmp_path, monkeypatch, lambda cmd: calls.append(cmd) or fake(cmd))
    assert len(calls) == 1 and [p.name for p in out.glob("*.fasta")] == ["S01.SPAdes.denovoassembly.fasta"]
    assert "No FASTQ found for S02 (trimmed or raw); skipping SPAdes" in [r.getMessage() for r in caplog.records]
    assert read_errors(str(out.parent)) == {"S02": ["SPAdes"]}


# =============================== resfinder ===============================

def resfinder_project(tmp_path, monkeypatch, samples, with_assembly):
    import resfinder_run
    proj = tmp_path / "proj" / "P"
    touch(proj / "SAMPLES_LIST_P", "\n".join(samples) + "\n")
    for s in with_assembly:
        touch(proj / "ANALYSIS_P" / "denovo_assemblies_SPAdes" / f"{s}.SPAdes.denovoassembly.fasta", ">c\nA\n")
    touch(tmp_path / "db" / "resfinder" / "INTRINSIC_PAER_GENES.txt", "blaOXA-50\n")
    monkeypatch.setitem(resfinder_run.config, "DATABASE_PATH", str(tmp_path / "db"))
    return proj


class FakeResfinder:
    """run_resfinder.py simulado: escribe el JSON de -j; S01 lleva blaVIM-2, el resto sin genes."""
    def __init__(self, fail=()):
        import json
        from test_resfinder_filter import region
        self.json, self.region, self.fail, self.calls = json, region, set(fail), []

    def __call__(self, cmd, cwd=None):
        out = Path(cmd[cmd.index("-j") + 1])
        sample = out.stem
        self.calls.append(sample)
        if sample in self.fail:
            return False
        regions = {"a": self.region("blaVIM-2", phenotypes=("meropenem",))} if sample == "S01" else {}
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(self.json.dumps({"seq_regions": regions}))
        return True


def run_resfinder(tmp_path, monkeypatch, fake, **extra):
    import resfinder_run
    monkeypatch.setattr(resfinder_run, "execute_command", fake)
    cfg = {"PROJECTS_PATH": str(tmp_path / "proj"), "RESFINDER_PATH": "/rf", "RESFINDER_OPTIONS": []}
    resfinder_run.resfinder_run("P", config=cfg, extra_config={"force": False, "keep_output": True, **extra})
    out = tmp_path / "proj" / "P" / "ANALYSIS_P" / "resfinder_results"
    if not (out / "P_resfinder_summary.xlsx").exists():
        return None
    return pd.read_excel(out / "P_resfinder_summary.xlsx", sheet_name="FullCoverage", index_col=0, dtype=str)


@pytest.mark.parametrize("jobs", [1, 3])
def test_resfinder_end_to_end(tmp_path, monkeypatch, caplog, jobs):
    resfinder_project(tmp_path, monkeypatch, ["S01", "S02", "S03"], with_assembly=["S01", "S02"])
    fake = FakeResfinder()
    with caplog.at_level(logging.ERROR, logger="resfinder_run"):
        df = run_resfinder(tmp_path, monkeypatch, fake, jobs=jobs)
    assert sorted(fake.calls) == ["S01", "S02"]
    assert sorted(df.index) == ["S01", "S02"]                     # S02 sin genes: fila vacía; S03: desaparece
    assert "blaVIM-2" in df.loc["S01", "beta"]
    assert df.loc["S02"].isna().all()
    msgs = [r.getMessage() for r in caplog.records]
    assert "You have to run first the SPAdes process" in msgs and any("S03" in m for m in msgs)
    assert read_errors(str(tmp_path / "proj" / "P" / "ANALYSIS_P")) == {"S03": ["resfinder"]}


def test_resfinder_tool_failure_keeps_going(tmp_path, monkeypatch, caplog):
    resfinder_project(tmp_path, monkeypatch, ["S01", "S02", "S03"], with_assembly=["S01", "S02", "S03"])
    with caplog.at_level(logging.ERROR, logger="resfinder_run"):
        df = run_resfinder(tmp_path, monkeypatch, FakeResfinder(fail=["S02"]), jobs=2)
    assert sorted(df.index) == ["S01", "S03"]                     # S02 falla: desaparece del resumen
    assert [r.getMessage() for r in caplog.records if r.name == "resfinder_run"] == ["Resfinder failed on sample S02"]
    assert read_errors(str(tmp_path / "proj" / "P" / "ANALYSIS_P")) == {"S02": ["resfinder"]}


def test_resfinder_failed_rerun_drops_old_result(tmp_path, monkeypatch, caplog):
    # C: si resfinder falla al relanzar, no queda el CSV de la ejecución anterior (entraría en el Excel)
    resfinder_project(tmp_path, monkeypatch, ["S01", "S02"], with_assembly=["S01", "S02"])
    run_resfinder(tmp_path, monkeypatch, FakeResfinder())
    with caplog.at_level(logging.WARNING, logger="resfinder_run"):
        df = run_resfinder(tmp_path, monkeypatch, FakeResfinder(fail=["S01"]), force=True)
    assert list(df.index) == ["S02"]
    assert any(r.getMessage().startswith("Removed previous resfinder result of S01") for r in caplog.records)


def test_resfinder_corrupt_json_is_isolated(tmp_path, monkeypatch, caplog):
    resfinder_project(tmp_path, monkeypatch, ["S01", "S02"], with_assembly=["S01", "S02"])
    fake = FakeResfinder()

    def broken(cmd, cwd=None):
        ok = fake(cmd, cwd)
        out = Path(cmd[cmd.index("-j") + 1])
        if out.stem == "S02":
            out.write_text("{}")                                  # JSON sin seq_regions
        return ok
    with caplog.at_level(logging.ERROR):
        df = run_resfinder(tmp_path, monkeypatch, broken)
    assert list(df.index) == ["S01"]
    assert any(r.getMessage() == "Failed processing S02" for r in caplog.records)
    assert read_errors(str(tmp_path / "proj" / "P" / "ANALYSIS_P")) == {"S02": ["resfinder"]}


def test_resfinder_all_samples_fail_does_not_crash(tmp_path, monkeypatch, caplog):
    # F: sin resultados en ninguna muestra no revienta: ERROR en el log y sin xlsx (ni el de una ejecución anterior)
    resfinder_project(tmp_path, monkeypatch, ["S01", "S02"], with_assembly=["S01", "S02"])
    assert run_resfinder(tmp_path, monkeypatch, FakeResfinder()) is not None
    with caplog.at_level(logging.ERROR, logger="resfinder_run"):
        assert run_resfinder(tmp_path, monkeypatch, FakeResfinder(fail=["S01", "S02"]), force=True) is None
    assert any(r.getMessage().startswith("No resfinder results for any sample") for r in caplog.records)
    assert read_errors(str(tmp_path / "proj" / "P" / "ANALYSIS_P")) == {"S01": ["resfinder"], "S02": ["resfinder"]}


# ======================= oprD / piuAD / PDC: muestra sin ensamblado =======================

from test_gene_runners import WT, SNP, MID_WT, cfg as gene_cfg, read_rows  # noqa: E402
from blast_json import hsp  # noqa: E402

SAMPLES6 = [f"S{i:02d}" for i in range(1, 7)]


@pytest.fixture
def gene_project(tmp_path):
    """Proyecto con 6 muestras; S03 sin ensamblado. BD sintética de oprD y piuAD."""
    p = tmp_path / "proj" / "P"
    touch(p / "SAMPLES_LIST_P", "\n".join(SAMPLES6) + "\n")
    for s in SAMPLES6:
        if s != "S03":
            touch(p / "ANALYSIS_P" / "denovo_assemblies_SPAdes" / f"{s}.SPAdes.denovoassembly.fasta", ">x\nA\n")
    for ref in ("PAO1", "PA14"):
        touch(tmp_path / "db" / "oprD" / "nucleotide" / f"oprD_{ref}_nucleotide.fasta", ">x\nA\n")
        touch(tmp_path / "db" / "oprD" / "protein" / f"oprD_{ref}_protein.fasta", ">x\nA\n")
    for f in ("PA4514_piuA.fasta", "PALES_48941_piuD.fasta"):
        touch(tmp_path / "db" / "piuAD" / "nucleotide" / f, ">x\nA\n")
        touch(tmp_path / "db" / "piuAD" / "protein" / f, ">x\nA\n")
    return tmp_path


def test_oprd_sample_without_assembly_disappears(gene_project, fake_blast, caplog):
    import oprD_run
    fake_blast("oprD_run")["oprD_PAO1_nucleotide.fasta"] = (12, [[hsp(WT, WT, MID_WT)]])
    with caplog.at_level(logging.ERROR, logger="oprD_run"):
        oprD_run.oprD_run("P", config=gene_cfg(gene_project), extra_config={"file": None, "jobs": 3})
    rows = read_rows(gene_project, "oprD")
    assert [r[0] for r in rows[1:]] == [s for s in SAMPLES6 if s != "S03"]
    assert any(r.getMessage().startswith("This file does not exist") and "S03" in r.getMessage()
               for r in caplog.records)
    assert read_errors(str(gene_project / "proj" / "P" / "ANALYSIS_P")) == {"S03": ["oprD"]}


@pytest.mark.parametrize("jobs", [1, 3])
def test_piuad_parallel_and_sample_without_assembly(gene_project, fake_blast, caplog, jobs):
    import piuAD
    r = fake_blast("piuAD")
    for i, s in enumerate(SAMPLES6):                  # piuA o piuD según la muestra, para que un desorden se note
        best = "PA4514_piuA.fasta" if i % 2 else "PALES_48941_piuD.fasta"
        r[(s, best)] = (12, [[hsp(WT, WT, MID_WT, bit_score=300)]])
    fake_blast.delay = 0.005
    with caplog.at_level(logging.ERROR, logger="piuAD"):
        piuAD.piuAD_run("P", config=gene_cfg(gene_project), extra_config={"file": None, "jobs": jobs})
    rows = read_rows(gene_project, "piuAD")
    expected = [s for s in SAMPLES6 if s != "S03"]
    assert [row[0] for row in rows[1:]] == expected
    assert [row[2] for row in rows[1:]] == ["piuD" if SAMPLES6.index(s) % 2 == 0 else "piuA" for s in expected]
    assert any("S03" in rec.getMessage() for rec in caplog.records)
    assert read_errors(str(gene_project / "proj" / "P" / "ANALYSIS_P")) == {"S03": ["piuAD"]}


@pytest.fixture
def pdc_project(gene_project, monkeypatch):
    import PDC_run
    db = gene_project / "db" / "PDC" / "PDCs_seq"
    db.mkdir(parents=True)
    for n in (1, 3):
        (db / f"PDC-{n}.fasta").write_text(f">WP_{n:09d}.1 class C beta-lactamase PDC-{n}\nMKK\n")
    (db.parent / "PDC-1nt.fasta").write_text(">PDC-1nt\nATG\n")
    monkeypatch.setattr(PDC_run, "run_blast", lambda *a, **k: True)
    monkeypatch.setattr(PDC_run, "execute_command", lambda cmd: True)

    def fake_analize(json_file, name, mode, cover_limit=90, **kwargs):
        sample = Path(json_file).name.split("_")[0]
        bit = 100 + SAMPLES6.index(sample)                           # distinto por muestra
        if mode == "nucleotide":
            return {"gaps": 0, "bit_score": bit, "identity": 99.0, "hsps": {"score": bit}, "differences": []}
        if name.startswith("PDC-3"):
            return {"gaps": 0, "bit_score": bit, "identity": 100.0, "hsps": {"score": bit}, "differences": []}
        return {"gaps": -1, "bit_score": -1, "identity": -1, "hsps": [], "differences": "deleted"}
    monkeypatch.setattr(PDC_run, "analize_sample", fake_analize)
    return gene_project


def run_pdc(tmp, jobs):
    import PDC_run
    PDC_run.PDC_run("P", config={"PROJECTS_PATH": str(tmp / "proj"), "DATABASE_PATH": str(tmp / "db"),
                                 "TBLASTN_OPTIONS": []},
                    extra_config={"force": True, "keep_output": True, "file": None, "jobs": jobs})
    return read_rows(tmp, "PDC")


def test_pdc_parallel_equals_sequential_and_skips_missing_assembly(pdc_project, caplog):
    with caplog.at_level(logging.ERROR, logger="PDC_run"):
        seq = run_pdc(pdc_project, 1)
    par = run_pdc(pdc_project, 3)
    assert [r[0] for r in seq[1:]] == [s for s in SAMPLES6 if s != "S03"]
    assert par == seq
    assert any("S03" in r.getMessage() for r in caplog.records)
    assert read_errors(str(pdc_project / "proj" / "P" / "ANALYSIS_P")) == {"S03": ["PDC"]}


def test_pdc_no_assembly_at_all_writes_no_csv(pdc_project, caplog):
    import shutil
    shutil.rmtree(pdc_project / "proj" / "P" / "ANALYSIS_P" / "denovo_assemblies_SPAdes")
    with caplog.at_level(logging.ERROR, logger="PDC_run"):
        with pytest.raises(FileNotFoundError):
            run_pdc(pdc_project, 1)
    assert "PDC analysis finished but no results found" in [r.getMessage() for r in caplog.records]


# =============================== resumen Excel / PDF ===============================

def test_summary_lists_every_sample_of_the_project(tmp_path, monkeypatch, caplog):
    # B: el resumen parte de SAMPLES_LIST; una muestra sin resultados en ningún paso sale con sus fallos y un WARNING
    from generate_excel_run import generate_excel_run
    from modules.sample_errors import StepErrors
    from test_generate_excel_e2e import P, make_project
    a = make_project(tmp_path, monkeypatch)
    touch(tmp_path / P / f"SAMPLES_LIST_{P}", "S03\nS01\nS02\n")
    for step in ("SPAdes", "trimmomatic"):                      # el orden de la columna es el del pipeline
        e = StepErrors(str(a), step)
        e.add("S03", "failed")
        e.save()
    with caplog.at_level(logging.WARNING, logger="generate_excel_run"):
        generate_excel_run(P, config={"PROJECTS_PATH": str(tmp_path), "DATABASE_PATH": str(tmp_path / "db")})
    df = pd.read_excel(a / f"{P}_summary.xlsx", sheet_name="Summary", index_col=0)
    assert list(df.index) == ["S03", "S01", "S02"]              # orden de SAMPLES_LIST
    assert df.columns[0] == "Error en:"
    assert df["Error en:"].fillna("").tolist() == ["trimmomatic, SPAdes", "", ""]
    assert df.loc["S03"].drop("Error en:").isna().all()
    assert "Samples without results in any step: S03" in [r.getMessage() for r in caplog.records]


def summary_pdfs(tmp_path, monkeypatch, resfinder_regions=None):
    """generate_pdf_from_excel sobre el resumen sintético (cwd ajeno al repo); devuelve (dir de PDFs, textos)."""
    import reportlab.platypus
    import resfinder_run
    from generate_excel_run import generate_excel_run, generate_pdf_from_excel
    from test_generate_excel_e2e import P, make_project
    a = make_project(tmp_path, monkeypatch)
    if resfinder_regions:
        full, _ = resfinder_run.filter_output({"seq_regions": dict(enumerate(resfinder_regions))})
        (a / "resfinder_results" / "csv_samples" / "S01.fullcoverage.csv").write_text(full)
    cfg = {"PROJECTS_PATH": str(tmp_path), "DATABASE_PATH": str(tmp_path / "db")}
    generate_excel_run(P, config=cfg)
    texts, Real = [], reportlab.platypus.Paragraph

    def spy(text, *args, **kwargs):
        texts.append(str(text))
        return Real(text, *args, **kwargs)
    monkeypatch.setattr(reportlab.platypus, "Paragraph", spy)
    monkeypatch.chdir(tmp_path)                                  # los logos se buscan junto al script, no en el cwd
    generate_pdf_from_excel(P, config=cfg)
    return a, texts


def test_generate_pdf_one_file_per_sample(tmp_path, monkeypatch):
    a, texts = summary_pdfs(tmp_path, monkeypatch)
    out = a / "PDF_results"
    pdfs = sorted(p.name for p in out.glob("*.pdf"))
    assert pdfs == ["S01_summary.pdf", "S02_summary.pdf"]
    assert all((out / p).read_bytes().startswith(b"%PDF") for p in pdfs)
    assert any("blaVIM-2" in t for t in texts)


def test_generate_pdf_shows_aminoglycoside_genes(tmp_path, monkeypatch):
    # G: el PDF lee la columna de aminoglucósidos con el nombre del Excel real
    from test_generate_excel_e2e import P
    from test_resfinder_filter import region
    a, texts = summary_pdfs(tmp_path, monkeypatch, resfinder_regions=[
        region("blaVIM-2", phenotypes=("meropenem",)),
        region("aac(6')-Ib", phenotypes=("amikacin", "tobramycin"), qs=900, qe=1700)])
    summary = pd.read_excel(a / f"{P}_summary.xlsx", sheet_name="Summary", index_col=0)
    assert "aac(6')-Ib" in summary.loc["S01", "Acquired aminoglycoside modifying genes"]
    assert any("aac(6')-Ib" in t for t in texts)
