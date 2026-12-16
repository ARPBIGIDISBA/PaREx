"""
Errores por muestra en los pasos del pipeline: si el paso sigue con las demás muestras o se para, qué queda en el
log y cómo sale la muestra en el resultado (CSV/Excel). Herramientas simuladas; todo sintético.

Los comportamientos dudosos se marcan xfail(strict=True) con el motivo: documentan lo que pasa hoy y avisan cuando
cambie. No se arreglan aquí.
"""
import logging
from pathlib import Path

import pandas as pd
import pytest

import snippy_run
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
    errors = [r.getMessage() for r in caplog.records if r.levelno == logging.ERROR]
    assert errors == ["No FASTQ found for S02 (trimmed or raw); skipping snippy"]
    assert list(ext.index) == ["S01", "S03"]                          # S02 no sale en combined_snippy.xlsx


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
    # Lo único que queda en el log sobre S02 es el aviso de combined_excel_files de que falta su CSV
    msgs = [r.getMessage() for r in caplog.records if "S02" in r.getMessage()]
    assert len(msgs) == 1 and msgs[0].endswith("S02_snippy.csv does not exist")


@pytest.mark.xfail(strict=True, reason="Una muestra cuyo snippy falla sale igual que una sin mutaciones: no tiene fila "
                                       "en combined_snippy.xlsx y en el resumen sus columnas de snippy quedan vacías, "
                                       "sin marca de error.")
def test_snippy_failed_sample_is_marked_in_excel(tmp_path, snippy_db, monkeypatch):
    snippy_project(tmp_path, ["S01", "S02"], with_fastq=["S01", "S02"])
    ext = run_snippy(tmp_path, monkeypatch, FakeSnippy(fail=["S02"]))
    assert "S02" in ext.index


@pytest.mark.xfail(strict=True, reason="Si snippy falla al relanzar con --force, se queda el CSV procesado de la "
                                       "ejecución anterior y el Excel muestra esos resultados viejos sin aviso.")
def test_snippy_failed_rerun_does_not_reuse_old_results(tmp_path, snippy_db, monkeypatch):
    snippy_project(tmp_path, ["S01"], with_fastq=["S01"])
    run_snippy(tmp_path, monkeypatch, FakeSnippy())
    ext = run_snippy(tmp_path, monkeypatch, FakeSnippy(fail=["S01"]))
    assert "S01" not in ext.index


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
    assert [r.getMessage() for r in caplog.records] == [
        "There is an error in Trimmomatic execution, check the log files"]


@pytest.mark.xfail(strict=True, reason="El error de Trimmomatic no dice qué muestra falló; con -j > 1 no se puede saber "
                                       "por el log.")
def test_trimmomatic_failure_names_the_sample(tmp_path, monkeypatch, caplog):
    raw_project(tmp_path, ["S01", "S02"], with_fastq=["S01", "S02"])
    with caplog.at_level(logging.ERROR, logger="trimmomatic_run"):
        run_trim(tmp_path, monkeypatch, fake_trim(fail=["S02"]))
    assert any("S02" in r.getMessage() for r in caplog.records)


def test_trimmomatic_missing_fastq_is_logged(tmp_path, monkeypatch, caplog):
    raw_project(tmp_path, ["S01", "S02"], with_fastq=["S01"])
    with caplog.at_level(logging.ERROR, logger="trimmomatic_run"):
        out = run_trim(tmp_path, monkeypatch, fake_trim())
    assert (out / "S01_trim_R1.fastq").exists() and not (out / "S02_trim_R1.fastq").exists()
    assert any("S02" in r.getMessage() for r in caplog.records)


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
    assert [r.getMessage() for r in caplog.records] == ["SPAdes assembly failed"]


@pytest.mark.xfail(strict=True, reason="El error de SPAdes no dice qué muestra falló.")
def test_spades_failure_names_the_sample(tmp_path, monkeypatch, caplog):
    raw_project(tmp_path, ["S01", "S02"], with_fastq=["S01", "S02"])
    with caplog.at_level(logging.ERROR, logger="SPAdes_run"):
        run_spades(tmp_path, monkeypatch, fake_spades(fail=["S02"]))
    assert any("S02" in r.getMessage() for r in caplog.records)


@pytest.mark.xfail(strict=True, reason="Si SPAdes falla al relanzar con --force, se queda el ensamblado anterior y los "
                                       "pasos siguientes lo usan sin aviso.")
def test_spades_failed_rerun_does_not_keep_old_assembly(tmp_path, monkeypatch):
    raw_project(tmp_path, ["S01"], with_fastq=["S01"])
    run_spades(tmp_path, monkeypatch, fake_spades())
    out = run_spades(tmp_path, monkeypatch, fake_spades(fail=["S01"]), force=True)
    assert not (out / "S01.SPAdes.denovoassembly.fasta").exists()


@pytest.mark.xfail(strict=True, reason="Si falta el FASTQ recortado (p. ej. porque Trimmomatic falló), SPAdes ensambla "
                                       "con el FASTQ crudo y solo lo deja en el log a nivel DEBUG.")
def test_spades_fallback_to_raw_fastq_is_warned(tmp_path, monkeypatch, caplog):
    raw_project(tmp_path, ["S01"], with_fastq=["S01"])
    with caplog.at_level(logging.INFO, logger="SPAdes_run"):
        run_spades(tmp_path, monkeypatch, fake_spades())
    assert any(r.levelno >= logging.WARNING and "S01" in r.getMessage() for r in caplog.records)


def test_spades_sample_without_fastq_is_skipped(tmp_path, monkeypatch, caplog):
    raw_project(tmp_path, ["S01", "S02"], with_fastq=["S01"])
    calls = []
    fake = fake_spades()
    with caplog.at_level(logging.WARNING, logger="SPAdes_run"):
        out = run_spades(tmp_path, monkeypatch, lambda cmd: calls.append(cmd) or fake(cmd))
    assert len(calls) == 1 and [p.name for p in out.glob("*.fasta")] == ["S01.SPAdes.denovoassembly.fasta"]
    assert any("S02_R1_001.fastq" in r.getMessage() for r in caplog.records)   # solo un "Files used: ..." de aviso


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


def test_resfinder_tool_failure_keeps_going(tmp_path, monkeypatch, caplog):
    resfinder_project(tmp_path, monkeypatch, ["S01", "S02", "S03"], with_assembly=["S01", "S02", "S03"])
    with caplog.at_level(logging.ERROR, logger="resfinder_run"):
        df = run_resfinder(tmp_path, monkeypatch, FakeResfinder(fail=["S02"]), jobs=2)
    assert sorted(df.index) == ["S01", "S03"]                     # S02 falla: desaparece del resumen
    assert [r.getMessage() for r in caplog.records] == ["Resfinder failed assembly failed on sample S02"]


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


@pytest.mark.xfail(strict=True, raises=(AttributeError, IndexError),
                   reason="Si ResFinder falla en todas las muestras, process_resfinder_samples devuelve None y "
                          "resfinder_run revienta (AttributeError/IndexError) al escribir el Excel "
                          "resumen: el paso se para y queda un xlsx roto.")
def test_resfinder_all_samples_fail_does_not_crash(tmp_path, monkeypatch):
    resfinder_project(tmp_path, monkeypatch, ["S01", "S02"], with_assembly=["S01", "S02"])
    run_resfinder(tmp_path, monkeypatch, FakeResfinder(fail=["S01", "S02"]))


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


def test_pdc_no_assembly_at_all_writes_no_csv(pdc_project, caplog):
    import shutil
    shutil.rmtree(pdc_project / "proj" / "P" / "ANALYSIS_P" / "denovo_assemblies_SPAdes")
    with caplog.at_level(logging.ERROR, logger="PDC_run"):
        with pytest.raises(FileNotFoundError):
            run_pdc(pdc_project, 1)
    assert "PDC analysis finished but no results found" in [r.getMessage() for r in caplog.records]


# =============================== resumen Excel / PDF ===============================

@pytest.mark.xfail(strict=True, reason="generate_excel no lee SAMPLES_LIST: una muestra que falló en todos los pasos "
                                       "no sale en el resumen ni hay aviso; el usuario no sabe que falta.")
def test_summary_lists_every_sample_of_the_project(tmp_path, monkeypatch):
    from generate_excel_run import generate_excel_run
    from test_generate_excel_e2e import P, make_project
    a = make_project(tmp_path, monkeypatch)
    touch(tmp_path / P / f"SAMPLES_LIST_{P}", "S01\nS02\nS03\n")
    generate_excel_run(P, config={"PROJECTS_PATH": str(tmp_path), "DATABASE_PATH": str(tmp_path / "db")})
    df = pd.read_excel(a / f"{P}_summary.xlsx", sheet_name="Summary", index_col=0)
    assert "S03" in df.index


def summary_pdfs(tmp_path, monkeypatch):
    """generate_pdf_from_excel sobre el resumen sintético; devuelve (dir de PDFs, textos de los Paragraph)."""
    import reportlab.platypus
    from generate_excel_run import generate_excel_run, generate_pdf_from_excel
    from test_generate_excel_e2e import P, make_project
    a = make_project(tmp_path, monkeypatch)
    cfg = {"PROJECTS_PATH": str(tmp_path), "DATABASE_PATH": str(tmp_path / "db")}
    generate_excel_run(P, config=cfg)
    texts, Real = [], reportlab.platypus.Paragraph

    def spy(text, *a, **k):
        texts.append(str(text))
        return Real(text, *a, **k)
    monkeypatch.setattr(reportlab.platypus, "Paragraph", spy)
    monkeypatch.chdir(Path(__file__).resolve().parents[1])          # los logos van con ruta relativa al repo
    generate_pdf_from_excel(P, config=cfg)
    return a / "PDF_results", texts


def test_generate_pdf_one_file_per_sample(tmp_path, monkeypatch):
    out, texts = summary_pdfs(tmp_path, monkeypatch)
    pdfs = sorted(p.name for p in out.glob("*.pdf"))
    assert pdfs == ["S01_summary.pdf", "S02_summary.pdf"]
    assert all((out / p).read_bytes().startswith(b"%PDF") for p in pdfs)
    assert any("blaVIM-2" in t for t in texts)


@pytest.mark.xfail(strict=True, reason="El PDF busca la columna 'Acquired aminoglycoside modifying enzymes', pero el "
                                       "resumen la llama 'Acquired aminoglycoside modifying genes': la fila de "
                                       "aminoglucósidos sale siempre vacía.")
def test_generate_pdf_shows_aminoglycoside_genes(tmp_path, monkeypatch):
    import resfinder_run
    from test_generate_excel_e2e import P
    from test_resfinder_filter import region
    csvdir = tmp_path / P / f"ANALYSIS_{P}" / "resfinder_results" / "csv_samples"
    orig = Path.write_text

    def add_aac(self, data, *a, **k):            # make_project escribe S01.fullcoverage.csv: se añade aac(6')-Ib
        if self.name == "S01.fullcoverage.csv":
            data, _ = resfinder_run.filter_output({"seq_regions": {
                0: region("blaVIM-2", phenotypes=("meropenem",)),
                1: region("aac(6')-Ib", phenotypes=("amikacin",), qs=900, qe=1700)}})
        return orig(self, data, *a, **k)
    monkeypatch.setattr(Path, "write_text", add_aac)
    _, texts = summary_pdfs(tmp_path, monkeypatch)
    summary = pd.read_excel(csvdir.parents[1] / f"{P}_summary.xlsx", sheet_name="Summary", index_col=0)
    assert "aac(6')-Ib" in summary.loc["S01", "Acquired aminoglycoside modifying genes"]   # el dato está en el Excel
    assert any("aac(6')-Ib" in t for t in texts)                                            # pero no llega al PDF
