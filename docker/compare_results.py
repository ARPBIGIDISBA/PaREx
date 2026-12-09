"""Compara los resultados de dos proyectos PaREx (referencia vs candidato).

Uso: python3 docker/compare_results.py RUTA_PROYECTO_REF RUTA_PROYECTO_CANDIDATO
Sale con código 1 si hay diferencias o falta algún fichero.
"""
import sys
from pathlib import Path

import pandas as pd

FILES = ["mlst_results/{p}_mlst_results.csv", "oprD_results/{p}_oprD_results.csv",
         "PDC_results/{p}_PDC_results.csv", "gene_absence_results/{p}_gene_absence_results.csv",
         "piuAD_results/{p}_piuAD_results.csv", "resfinder_results/{p}_resfinder_summary.xlsx",
         "{p}_summary.xlsx"]


def load(project, rel):
    name = project.name
    f = project / f"ANALYSIS_{name}" / rel.format(p=name)
    if not f.exists():
        return None
    if f.suffix == ".csv":
        return {"csv": pd.read_csv(f, dtype=str, sep=None, engine="python")}
    return pd.read_excel(f, sheet_name=None, dtype=str)


def norm(df):
    df = df.copy().fillna("")
    df.columns = [str(c) for c in df.columns]
    if len(df.columns) > 1:
        df = df.loc[:, ~df.columns.str.startswith("Unnamed")]
    return df.sort_values(list(df.columns)).reset_index(drop=True)


def main(ref, cand):
    ref, cand = Path(ref).resolve(), Path(cand).resolve()
    ok = True
    for rel in FILES:
        label = rel.split("/")[-1].replace("{p}_", "")
        a, b = load(ref, rel), load(cand, rel)
        if a is None or b is None:
            print(f"MISS {label}: falta en {'referencia' if a is None else 'candidato'}")
            ok = False
            continue
        for sheet in sorted(set(a) | set(b)):
            tag = f"{label}[{sheet}]"
            if sheet not in a or sheet not in b:
                print(f"DIFF {tag}: hoja solo en {'referencia' if sheet in a else 'candidato'}")
                ok = False
                continue
            x, y = norm(a[sheet]), norm(b[sheet])
            if list(x.columns) != list(y.columns):
                print(f"DIFF {tag}: columnas\n  ref ={list(x.columns)}\n  cand={list(y.columns)}")
                ok = False
                continue
            m = pd.concat([x.assign(_origen="ref"), y.assign(_origen="cand")]) \
                .drop_duplicates(subset=list(x.columns), keep=False)
            if m.empty:
                print(f"OK   {tag}: {len(x)} filas idénticas")
            else:
                ok = False
                print(f"DIFF {tag}: {len(m)} filas distintas (ref={len(x)}, cand={len(y)})")
                print(m.head(20).to_string(max_colwidth=60))
    return 0 if ok else 1


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2]))
