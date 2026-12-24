"""Genera programs_scripts/configs/*.json para el contenedor a partir de las plantillas."""
import json
import os
from pathlib import Path

PROGRAMS = os.environ.get("PROGRAMS", "/opt/programs")
OVERRIDES = {
    "PROJECTS_PATH": "/data/Projects",
    "DATABASE_PATH": "/data/PaREX-databases",
    "TRIMMOMATIC_JAR_PATH": f"{PROGRAMS}/Trimmomatic/trimmomatic.jar",
    "SPADES_PATH": f"{PROGRAMS}/SPAdes/bin/spades.py",
    "RESFINDER_PATH": f"{PROGRAMS}/resfinder/src/resfinder",
    "SNIPPY_PATH": f"{PROGRAMS}/snippy/bin/snippy",
    "MLST_PATH": f"{PROGRAMS}/mlst/bin/mlst",
    "ARIBA_CMD": ["ariba"],
    "ARIBA_DATABASES_PATH": f"{PROGRAMS}/ariba_databases",
}

configs = Path(__file__).resolve().parent.parent / "programs_scripts" / "configs"
for sample in sorted((configs / "samples").glob("*.json.sample")):
    data = json.loads(sample.read_text())
    data.update({k: v for k, v in OVERRIDES.items() if k in data})
    (configs / sample.name.removesuffix(".sample")).write_text(json.dumps(data, indent=4) + "\n")
    print(f"config: {sample.name.removesuffix('.sample')}")
