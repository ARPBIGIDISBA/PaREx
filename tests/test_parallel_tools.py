"""
-j en los pasos que lanzan herramientas pesadas (trimmomatic, SPAdes, snippy): todas las muestras se procesan,
cada una con su parte de hilos/memoria y, en SPAdes, en su propio directorio (antes compartían contigs.fasta).
Herramientas simuladas: solo se mira el comando y los ficheros que dejan.
"""
import os
import random
import threading
import time

import pytest

import SPAdes_run
import snippy_run
import trimmomatic_run
from modules.general_functions import memory_per_job_gb, threads_per_job, with_option

SAMPLES = [f"S{i:02d}" for i in range(1, 7)]


def touch(path, text=""):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


@pytest.fixture
def project(tmp_path):
    p = tmp_path / "proj" / "P"
    touch(p / "SAMPLES_LIST_P", "\n".join(SAMPLES) + "\n")
    for s in SAMPLES:
        for r in ("R1", "R2"):
            touch(p / "FASTQ_P" / f"{s}_{r}_001.fastq", f"@{s}\n")
    return tmp_path


class Recorder:
    """execute_command falso: guarda el comando, cuenta concurrencia y deja que `effect` cree las salidas."""
    def __init__(self, effect):
        self.effect, self.calls, self.running, self.peak = effect, [], 0, 0
        self.lock = threading.Lock()

    def __call__(self, cmd, cwd=None):
        with self.lock:
            self.calls.append(cmd)
            self.running += 1
            self.peak = max(self.peak, self.running)
        time.sleep(0.02 + random.random() * 0.03)
        self.effect(cmd)
        with self.lock:
            self.running -= 1
        return True


def opt(cmd, flag):
    return cmd[cmd.index(flag) + 1]


def test_threads_and_memory_split():
    assert threads_per_job({"jobs": 4, "threads": 24}) == 6
    assert threads_per_job({"jobs": 50, "threads": 24}) == 1
    assert threads_per_job({"jobs": 1}) == (os.cpu_count() or 1)
    if os.path.exists("/proc/meminfo"):
        assert memory_per_job_gb({"jobs": 1}) >= memory_per_job_gb({"jobs": 4}) >= 4
    assert with_option(["-t", "2"], "-t", 8, "--threads") == ["-t", "2"]       # manda el config
    assert with_option(["--threads", "2"], "-t", 8, "--threads") == ["--threads", "2"]
    assert with_option([], "-t", 8) == ["-t", "8"]


@pytest.mark.parametrize("jobs", [1, 3])
def test_trimmomatic_parallel(project, monkeypatch, jobs):
    def effect(cmd):
        for f in cmd[-4:]:                                       # 1P 1U 2P 2U
            touch(type(project)(f), "x")
    rec = Recorder(effect)
    monkeypatch.setattr(trimmomatic_run, "execute_command", rec)
    cfg = {"PROJECTS_PATH": str(project / "proj"), "TRIMMOMATIC_JAR_PATH": "t.jar", "TRIMMOMATIC_OPTIONS": []}
    trimmomatic_run.trimmomatic_run("P", config=cfg, extra_config={"force": True, "keep_output": True,
                                                                    "jobs": jobs, "threads": 12})
    assert len(rec.calls) == len(SAMPLES)
    assert all(opt(c, "-threads") == str(12 // jobs) for c in rec.calls)
    assert all(c.index("-threads") == c.index("PE") + 1 for c in rec.calls)   # trimmomatic lo exige tras PE
    out = project / "proj" / "P" / "ANALYSIS_P" / "FASTQ_Trimmomatic"
    assert sorted(f.name for f in out.glob("*_trim_R1.fastq")) == [f"{s}_trim_R1.fastq" for s in SAMPLES]
    assert jobs == 1 or rec.peak > 1


@pytest.mark.parametrize("jobs", [1, 3])
def test_spades_parallel_does_not_mix_assemblies(project, monkeypatch, jobs):
    def effect(cmd):
        work = opt(cmd, "-o")
        sample = os.path.basename(opt(cmd, "-1")).split("_")[0]
        touch(type(project)(work) / "contigs.fasta", f">{sample}\n")
    rec = Recorder(effect)
    monkeypatch.setattr(SPAdes_run, "execute_command", rec)
    cfg = {"PROJECTS_PATH": str(project / "proj"), "SPADES_PATH": "spades.py", "SPADES_OPTIONS": ["-k", "33"]}
    SPAdes_run.SPAdes_run("P", config=cfg, extra_config={"force": True, "keep_output": True,
                                                          "jobs": jobs, "threads": 12})
    assert len({opt(c, "-o") for c in rec.calls}) == len(SAMPLES)          # un directorio por muestra
    assert all(opt(c, "-t") == str(12 // jobs) and "-m" in c for c in rec.calls)
    out = project / "proj" / "P" / "ANALYSIS_P" / "denovo_assemblies_SPAdes"
    for s in SAMPLES:
        assert (out / f"{s}.SPAdes.denovoassembly.fasta").read_text() == f">{s}\n"
    assert jobs == 1 or rec.peak > 1


def test_snippy_parallel_passes_cpus(project, monkeypatch):
    rec = Recorder(lambda cmd: None)                              # sin snps.vcf: solo se mira el comando
    monkeypatch.setattr(snippy_run, "execute_command", rec)
    monkeypatch.setattr(snippy_run, "combined_excel_files", lambda *a, **k: None)
    ref = project / "db" / "snippy" / "ref.gbk"
    touch(ref)
    cfg = dict(snippy_run.config, PROJECTS_PATH=str(project / "proj"), DATABASE_PATH=str(project / "db"),
               REFERENCE="ref.gbk", SNIPPY_PATH="snippy", SNIPPY_OPTIONS=["--force"])
    snippy_run.snippy_run("P", config=cfg, extra_config={"force": True, "keep_output": True, "file": None,
                                                          "add_full_hyperresistome": False, "jobs": 3, "threads": 12})
    assert sorted(os.path.basename(opt(c, "--outdir")) for c in rec.calls) == SAMPLES
    assert all(opt(c, "--cpus") == "4" and "--ram" in c for c in rec.calls)
    assert rec.peak > 1


def test_execute_command_new_session_detaches_from_terminal():
    """ARIBA stops on any signal (SIGWINCH when the terminal is resized): it runs in its own session."""
    import os, sys
    from modules.general_functions import execute_command
    code = "import os,sys; sys.exit(0 if os.getsid(0) == os.getpid() else 3)"
    assert execute_command([sys.executable, "-c", code], new_session=True)
    assert not execute_command([sys.executable, "-c", code])


def test_stop_sessions_ends_detached_commands():
    """Ctrl+C does not reach commands in their own session: stop_sessions() ends them (and their children)."""
    import sys, threading, time
    from modules import general_functions as gf
    result = {}
    t = threading.Thread(target=lambda: result.update(ok=gf.execute_command(
        [sys.executable, "-c", "import time; time.sleep(30)"], new_session=True)))
    start = time.time()
    t.start()
    while not gf._sessions and time.time() - start < 5:
        time.sleep(0.05)
    assert gf.stop_sessions() == 1
    t.join(10)
    assert not t.is_alive() and result["ok"] is False and time.time() - start < 10
    assert not gf._sessions


def test_interrupt_skips_queued_samples(monkeypatch):
    """After Ctrl+C the samples still queued are not started."""
    from modules import general_functions as gf
    monkeypatch.setattr(gf, "_stopping", __import__("threading").Event())
    done = []

    def work(item):
        done.append(item)
        if item == 2:
            gf._stopping.set()
        return item
    assert gf.run_parallel(work, range(6), 1) == [0, 1, 2, None, None, None]
    assert done == [0, 1, 2] and gf.execute_command(["true"]) is False
