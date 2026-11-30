"""
Los *_run.py llaman a init_configs() al importarse (leen configs/*.json locales).
Se sustituye por una config falsa ANTES de importarlos para que los tests no
dependan de las configs de la máquina ni toquen PaREX-databases.
"""
import modules.general_functions as gf

FAKE_CONFIG = {
    "PROJECTS_PATH": "/nonexistent/projects",
    "DATABASE_PATH": "/nonexistent/databases",
    "TBLASTN_OPTIONS": "",
    "SNIPPY_PATH": "",
    "SNIPPY_OPTIONS": "",
    "REFERENCE": "",
    "POLYMORPHISMS": "",
    "BLAST_OPTIONS": [],
    "BLASTN_OPTIONS": [],
}

gf.init_configs = lambda *args, **kwargs: dict(FAKE_CONFIG)


import importlib
import os
import random
import time

import pytest


@pytest.fixture
def fake_blast(monkeypatch, tmp_path):
    """
    Sustituye execute_command (BLAST) por un falso que escribe en -out un JSON outfmt 15
    sintético. Uso: responses = fake_blast("oprD_run"); responses["query.fasta"] = (query_len, hits)
    También por muestra: responses[("S02", "query.fasta")] (S02 = nombre del ensamblado sin extensión).
    Una respuesta que sea una Exception se lanza. Las queries sin respuesta devuelven 0 hits.
    `calls` guarda las queries ejecutadas; install.delay (s) añade retardos aleatorios.
    """
    from blast_json import blast_json
    responses, calls = {}, []

    def fake_exec(cmd):
        query = os.path.basename(cmd[cmd.index("-query") + 1])
        subject = os.path.basename(cmd[cmd.index("-subject") + 1]).split(".")[0]
        out = cmd[cmd.index("-out") + 1]
        calls.append(query)
        if install.delay:
            time.sleep(random.random() * install.delay)  # fuerza intercalado con jobs > 1
        resp = responses.get((subject, query), responses.get(query, (100, [])))
        if isinstance(resp, Exception):
            raise resp
        qlen, hits = resp
        os.makedirs(os.path.dirname(out), exist_ok=True)
        from pathlib import Path
        blast_json(Path(out), qlen, hits)
        return True

    def install(*modules):
        for name in ("modules.blast_functions",) + modules:
            monkeypatch.setattr(importlib.import_module(name), "execute_command", fake_exec, raising=False)
        return responses
    install.calls = calls
    install.delay = 0
    return install
