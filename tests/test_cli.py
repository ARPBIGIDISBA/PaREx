"""Contrato del CLI que usa arpbig_pipelines_webapp (operación PDC con --file y --force)."""
import subprocess
import sys
from pathlib import Path

PAREX = Path(__file__).resolve().parents[1] / "parex.py"


def test_help_exposes_webapp_contract():
    out = subprocess.run([sys.executable, str(PAREX), "--help"],
                         capture_output=True, text=True, cwd=PAREX.parent)
    assert out.returncode == 0, out.stderr
    for token in ("PDC", "--file", "--force", "--keep_output", "--protein"):
        assert token in out.stdout
