"""
FASTQ -> Trimmomatic -> SPAdes con las herramientas REALES sobre una muestra de un proyecto local.
Ningún dato se copia al repo: los FASTQ se enlazan (symlink) desde el proyecto a una carpeta temporal.

    PAREX_TEST_SLOW=1 PAREX_TEST_PROJECT=../Projects/WORKSHOP2025 python -m pytest -m slow -s
    (opcional) PAREX_TEST_SAMPLE=<id>   por defecto, la muestra con el R1 más pequeño

Para aislar los pasos de FASTQ, oprD/PDC/mlst se ejecutan con el MISMO código sobre el ensamblado nuevo y sobre
el ensamblado de referencia del proyecto, y se comparan sus filas.
"""
import csv
import json
import os
import shutil
from pathlib import Path

import pytest

pytestmark = [pytest.mark.local, pytest.mark.slow]

PROJECT_DIR = os.environ.get("PAREX_TEST_PROJECT")
CONFIGS = Path(__file__).resolve().parents[1] / "programs_scripts" / "configs"


def real_config(step_json=None):
    cfg = json.loads((CONFIGS / "general.json").read_text())
    if step_json:
        cfg.update(json.loads((CONFIGS / step_json).read_text()))
    return cfg


def find_fastq(src):
    """Devuelve {sample: (R1, R2)} buscando *_R1_001.fastq[.gz] en FASTQ_<name>/ y subcarpetas."""
    pairs = {}
    for r1 in (src / f"FASTQ_{src.name}").rglob("*_R1_001.fastq*"):
        r2 = Path(str(r1).replace("_R1_001", "_R2_001"))
        if r2.exists() and r1.is_file():
            pairs[r1.name.split("_R1_001")[0]] = (r1, r2)
    return pairs


def rows(path):
    with open(path, newline="") as f:
        return {r[0]: r[1:] for r in csv.reader(f, delimiter=";")}


@pytest.mark.skipif(not (PROJECT_DIR and os.environ.get("PAREX_TEST_SLOW")),
                    reason="necesita PAREX_TEST_SLOW=1 y PAREX_TEST_PROJECT")
def test_fastq_to_assembly_matches_reference(tmp_path):
    src = Path(PROJECT_DIR).resolve()
    tools = {f: v for f in ("trimmomatic.json", "SPAdes.json", "mlst.json")
             for k, v in real_config(f).items() if k.endswith("_PATH") and k not in ("PROJECTS_PATH", "DATABASE_PATH")}
    missing = {f: v for f, v in tools.items() if not os.path.exists(v)}
    assert not missing, f"Rutas de herramientas inexistentes en programs_scripts/configs: {missing}"
    ref_asm_dir = src / f"ANALYSIS_{src.name}" / "denovo_assemblies_SPAdes"
    pairs = {s: p for s, p in find_fastq(src).items()
             if (ref_asm_dir / f"{s}.SPAdes.denovoassembly.fasta").exists()}
    if not pairs:
        pytest.skip("No hay muestras con FASTQ y ensamblado de referencia")
    sample = os.environ.get("PAREX_TEST_SAMPLE") or min(pairs, key=lambda s: pairs[s][0].stat().st_size)

    # Proyecto temporal "NEW": FASTQ enlazados -> trimmomatic -> SPAdes
    projects = tmp_path / "proj"
    new = projects / "NEW"
    (new / "FASTQ_NEW").mkdir(parents=True)
    (new / "SAMPLES_LIST_NEW").write_text(sample + "\n")
    r1, r2 = pairs[sample]
    ext = ".fastq.gz" if r1.name.endswith(".gz") else ".fastq"
    os.symlink(r1, new / "FASTQ_NEW" / f"{sample}_R1_001{ext}")
    os.symlink(r2, new / "FASTQ_NEW" / f"{sample}_R2_001{ext}")

    import trimmomatic_run
    import SPAdes_run
    extra = {"force": False, "keep_output": False, "file": None, "jobs": 1}
    trimmomatic_run.trimmomatic_run("NEW", config=dict(real_config("trimmomatic.json"), PROJECTS_PATH=str(projects)),
                                    extra_config=dict(extra))
    assert (new / "ANALYSIS_NEW" / "FASTQ_Trimmomatic" / f"{sample}_trim_R1.fastq").exists()
    SPAdes_run.SPAdes_run("NEW", config=dict(real_config("SPAdes.json"), PROJECTS_PATH=str(projects)),
                          extra_config=dict(extra))
    new_asm = new / "ANALYSIS_NEW" / "denovo_assemblies_SPAdes" / f"{sample}.SPAdes.denovoassembly.fasta"
    assert new_asm.exists() and new_asm.stat().st_size > 1_000_000

    # Proyecto temporal "REF" con el ensamblado de referencia (enlazado)
    ref = projects / "REF"
    (ref / "ANALYSIS_REF" / "denovo_assemblies_SPAdes").mkdir(parents=True)
    (ref / "SAMPLES_LIST_REF").write_text(sample + "\n")
    os.symlink(ref_asm_dir / f"{sample}.SPAdes.denovoassembly.fasta",
               ref / "ANALYSIS_REF" / "denovo_assemblies_SPAdes" / f"{sample}.SPAdes.denovoassembly.fasta")

    import oprD_run
    import PDC_run
    import mlst_run
    steps = [("oprD", oprD_run.oprD_run, "oprD.json", {}),
             ("PDC", PDC_run.PDC_run, "PDC.json", {}),
             ("mlst", mlst_run.mlst_run, "mlst.json", {})]
    diffs = {}
    for name, fn, cfg_json, kw in steps:
        out = {}
        for proj in ("NEW", "REF"):
            fn(proj, config=dict(real_config(cfg_json), PROJECTS_PATH=str(projects)), extra_config=dict(extra), **kw)
            out[proj] = rows(projects / proj / f"ANALYSIS_{proj}" / f"{name}_results" / f"{proj}_{name}_results.csv")
        # oprD/PDC: tipo y referencia; mlst: esquema, ST y alelos (bit scores pueden variar con el ensamblado)
        keep = 2 if name != "mlst" else 3
        new_row, ref_row = out["NEW"].get(sample, [])[:keep], out["REF"].get(sample, [])[:keep]
        print(f"\n{name}: nuevo={new_row} referencia={ref_row}")
        if new_row != ref_row:
            diffs[name] = (new_row, ref_row)
    shutil.rmtree(projects / "NEW" / "ANALYSIS_NEW" / "FASTQ_Trimmomatic", ignore_errors=True)
    assert not diffs, f"Resultados distintos entre el ensamblado nuevo y el de referencia: {diffs}"
