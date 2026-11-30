"""
Regresión contra un proyecto REAL que solo existe en local (no se versiona ningún dato).
Se salta salvo que se defina PAREX_TEST_PROJECT, p. ej.:
    PAREX_TEST_PROJECT=../Projects/WORKSHOP2025 python -m pytest -m local
Copia a tmp solo los CSV de resultados (sin FASTQ ni ensamblados), regenera el Excel
y lo compara con el <PROJECT>_summary.xlsx existente.
"""
import os
import shutil
from pathlib import Path

import pandas as pd
import pytest

from generate_excel_run import generate_excel_run

pytestmark = pytest.mark.local

PROJECT_DIR = os.environ.get("PAREX_TEST_PROJECT")
RESULT_DIRS = ["oprD_results", "PDC_results", "mlst_results", "gene_absence_results",
               "piuAD_results", "snippy_results", "resfinder_results"]


@pytest.mark.skipif(not PROJECT_DIR, reason="PAREX_TEST_PROJECT no definido")
def test_summary_matches_reference(tmp_path):
    src = Path(PROJECT_DIR).resolve()
    name = src.name
    src_a = src / f"ANALYSIS_{name}"
    reference = src_a / f"{name}_summary.xlsx"
    if not reference.exists():
        pytest.skip(f"No existe {reference}")

    dst_a = tmp_path / name / f"ANALYSIS_{name}"
    for d in RESULT_DIRS:
        if (src_a / d).exists():
            shutil.copytree(src_a / d, dst_a / d, ignore=shutil.ignore_patterns("*.fastq*", "*.fasta", "output"))

    generate_excel_run(name, config={"PROJECTS_PATH": str(tmp_path), "DATABASE_PATH": ""})

    new = pd.read_excel(dst_a / f"{name}_summary.xlsx", sheet_name=None, index_col=0)
    ref = pd.read_excel(reference, sheet_name=None, index_col=0)
    assert new.keys() == ref.keys()
    for sheet in ref:
        pd.testing.assert_frame_equal(new[sheet].sort_index(), ref[sheet].sort_index(), check_dtype=False)
