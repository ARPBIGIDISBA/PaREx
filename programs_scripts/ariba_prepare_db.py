"""
This software is licensed under the Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International (CC BY-NC-SA 4.0).
More details: https://creativecommons.org/licenses/by-nc-sa/4.0/"

Build the ARIBA reference databases used by ariba_run.py from a pinned source:

    python ariba_prepare_db.py resfinder <resfinder_db dir> <out dir>
    python ariba_prepare_db.py card <card.json> <out dir>
    python ariba_prepare_db.py card https://card.mcmaster.ca/download/0/broadstreet-v4.0.2.tar.bz2 <out dir>

ariba_run builds a missing database by itself (ensure_database) from the "source" of ariba.json.

Each <out dir> gets:
    refs.fa / refs.tsv    ARIBA input (sanitised ids, metadata: coding, presence/absence)
    annotations.tsv       ref_id -> gene and database annotations (phenotypes for ResFinder, ARO for CARD)
    VERSION.txt           source, source version and build date
    ariba_db/             output of `ariba prepareref` (skipped with --no-prepareref)
"""
import os
import re
import csv
import sys
import json
import glob
import shutil
import argparse
import logging
import datetime
import tarfile
import urllib.request

logger = logging.getLogger(__name__)
script_directory = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, script_directory)
from modules.general_functions import execute_command  # noqa: E402

ANNOTATION_FIELDS = {
    "resfinder": ["ref_id", "gene", "accession", "source_name", "phenotypes", "class"],
    "card": ["ref_id", "gene", "aro", "gene_family", "drug_class", "mechanism", "model_type", "source_name"],
}


def sanitize(name, used):
    """ARIBA renames ids with characters outside [A-Za-z0-9_.-]; we do it ourselves so the
    annotations keep matching report.tsv. Collisions get a numeric suffix."""
    base = re.sub(r"[^A-Za-z0-9_.-]", "_", name)
    ref_id, n = base, 1
    while ref_id in used:
        n += 1
        ref_id = f"{base}.{n}"
    used.add(ref_id)
    return ref_id


def read_fasta(path):
    name, seq = None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            elif line:
                seq.append(line)
    if name:
        yield name, "".join(seq)


def resfinder_records(source_dir):
    """ResFinder headers are gene_variant_accession (e.g. blaOXA-50_1_AY306130); phenotypes come
    from phenotypes.txt, keyed by the same header."""
    phenotypes = {}
    pheno_file = os.path.join(source_dir, "phenotypes.txt")
    if os.path.exists(pheno_file):
        with open(pheno_file, newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                phenotypes[row["Gene_accession no."].strip()] = row
    else:
        logger.warning("phenotypes.txt not found in %s: phenotypes will be empty", source_dir)

    seen = set()
    for fsa in sorted(glob.glob(os.path.join(source_dir, "*.fsa"))):
        if os.path.basename(fsa) == "all.fsa":
            continue
        for name, seq in read_fasta(fsa):
            if name in seen:
                continue
            seen.add(name)
            parts = name.rsplit("_", 2)
            gene = parts[0] if len(parts) == 3 else name
            accession = parts[2] if len(parts) == 3 else ""
            pheno = phenotypes.get(name, {})
            yield name, seq, {
                "gene": gene,
                "accession": accession,
                "phenotypes": pheno.get("Phenotype", "").strip().lower(),
                "class": pheno.get("Class", "").strip(),
            }


def resfinder_version(source_dir):
    version_file = os.path.join(source_dir, "VERSION")
    if os.path.exists(version_file):
        with open(version_file) as f:
            return f.read().strip()
    return "unknown"


def card_records(card_json):
    """Only protein homolog models (presence/absence). Variant models (SNP-based) are not used yet."""
    with open(card_json) as f:
        card = json.load(f)
    for model_id, model in card.items():
        if not isinstance(model, dict) or model_id.startswith("_"):
            continue
        if model.get("model_type") != "protein homolog model":
            continue
        categories = {}
        for cat in model.get("ARO_category", {}).values():
            categories.setdefault(cat.get("category_aro_class_name"), []).append(cat.get("category_aro_name"))
        sequences = model.get("model_sequences", {}).get("sequence", {})
        for seq_id, seq in sequences.items():
            dna = seq.get("dna_sequence", {}).get("sequence")
            if not dna:
                continue
            name = f"{model.get('ARO_name', model_id)}_ARO{model.get('ARO_accession', '')}_{seq_id}"
            yield name, dna, {
                "gene": model.get("ARO_name", ""),
                "aro": f"ARO:{model.get('ARO_accession', '')}",
                "gene_family": " | ".join(categories.get("AMR Gene Family", [])),
                "drug_class": " | ".join(categories.get("Drug Class", [])),
                "mechanism": " | ".join(categories.get("Resistance Mechanism", [])),
                "model_type": model.get("model_type", ""),
            }


def card_version(card_json):
    with open(card_json) as f:
        return json.load(f).get("_version", "unknown")


def fetch_card(url, work_dir):
    """Download a CARD data release (tar.bz2, pin the version in the url) and extract only card.json."""
    os.makedirs(work_dir, exist_ok=True)
    archive = os.path.join(work_dir, "card_data.tar.bz2")
    card_json = os.path.join(work_dir, "card.json")
    logger.info("Downloading CARD from %s", url)
    urllib.request.urlretrieve(url, archive)
    with tarfile.open(archive, "r:bz2") as tar:
        member = next((m for m in tar.getmembers() if m.isfile() and os.path.basename(m.name) == "card.json"), None)
        if member is None:
            raise ValueError(f"No card.json in {url}")
        with tar.extractfile(member) as src, open(card_json, "wb") as dst:
            shutil.copyfileobj(src, dst)
    os.remove(archive)
    return card_json


def ensure_database(db, source, out_dir, ariba_cmd=("ariba",)):
    """True if out_dir has an ARIBA database; if not, build it from source (directory, card.json or CARD url).
    Built in <out_dir>.building and renamed at the end, so an interrupted build is never taken as done."""
    if os.path.isdir(os.path.join(out_dir, "ariba_db")):
        return True
    if not source:
        logger.error("ARIBA database %s not found in %s and no \"source\" in ariba.json to build it", db, out_dir)
        return False
    building = out_dir.rstrip(os.sep) + ".building"
    shutil.rmtree(building, ignore_errors=True)
    logger.info("ARIBA database %s not found in %s: building it from %s (only the first time)", db, out_dir, source)
    try:
        label = source
        if source.startswith(("http://", "https://")):
            if db != "card":
                raise ValueError(f"Only CARD can be downloaded, {db} needs a local source")
            source = fetch_card(source, os.path.join(building, "source"))   # kept: rebuild without downloading
        ok = build(db, source, building, ariba_cmd=ariba_cmd, source_label=label)
    except Exception as e:
        logger.error("Could not build the ARIBA database %s: %s", db, e)
        ok = False
    if not ok:
        shutil.rmtree(building, ignore_errors=True)
        return False
    shutil.rmtree(out_dir, ignore_errors=True)
    os.makedirs(os.path.dirname(out_dir.rstrip(os.sep)) or ".", exist_ok=True)
    os.rename(building, out_dir)
    logger.info("ARIBA database %s ready in %s", db, out_dir)
    return True


def build(db, source, out_dir, ariba_cmd=("ariba",), prepareref_options=(), prepareref=True, source_label=None):
    os.makedirs(out_dir, exist_ok=True)
    records = resfinder_records(source) if db == "resfinder" else card_records(source)
    version = resfinder_version(source) if db == "resfinder" else card_version(source)

    used, n = set(), 0
    with open(os.path.join(out_dir, "refs.fa"), "w") as fa, \
         open(os.path.join(out_dir, "refs.tsv"), "w") as meta, \
         open(os.path.join(out_dir, "annotations.tsv"), "w", newline="") as ann:
        writer = csv.DictWriter(ann, fieldnames=ANNOTATION_FIELDS[db], delimiter="\t")
        writer.writeheader()
        for source_name, seq, annotation in records:
            ref_id = sanitize(source_name, used)
            fa.write(f">{ref_id}\n{seq}\n")
            # ARIBA metadata: name, coding, variant-only, variant, group, free text
            meta.write(f"{ref_id}\t1\t0\t.\t.\t{annotation['gene']}\n")
            writer.writerow({"ref_id": ref_id, "source_name": source_name, **annotation})
            n += 1
    logger.info("%s: %d reference sequences written to %s", db, n, out_dir)

    with open(os.path.join(out_dir, "VERSION.txt"), "w") as f:
        f.write(f"database: {db}\nsource: {source_label or os.path.abspath(source)}\nsource_version: {version}\n"
                f"built: {datetime.date.today().isoformat()}\nreferences: {n}\n")

    if not prepareref:
        return True
    # Non-coding sequences or genes without start/stop are dropped by ARIBA; see ariba_db/01.filter.check_genes.log
    ariba_db = os.path.join(out_dir, "ariba_db")
    if os.path.isdir(ariba_db):
        shutil.rmtree(ariba_db)  # prepareref refuses an existing output directory
    command = list(ariba_cmd) + ["prepareref", "-f", os.path.join(out_dir, "refs.fa"),
                                 "-m", os.path.join(out_dir, "refs.tsv")] + list(prepareref_options) + [ariba_db]
    ok = execute_command(command)
    if not ok:
        logger.error("ariba prepareref failed for %s", db)
    return ok


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Build an ARIBA database for PaREx from a pinned source.")
    parser.add_argument("database", choices=["resfinder", "card"])
    parser.add_argument("source", help="resfinder_db directory, card.json or a CARD data url (tar.bz2)")
    parser.add_argument("out_dir", help="Output directory, e.g. <ARIBA_DATABASES_PATH>/resfinder (Programs/ariba_databases/resfinder)")
    parser.add_argument("--ariba-cmd", default="ariba", help="ARIBA command, e.g. 'docker run --rm -v ... staphb/ariba ariba'")
    parser.add_argument("--no-prepareref", action="store_true", help="Only write refs.fa/refs.tsv/annotations.tsv")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    source = args.source
    if source.startswith(("http://", "https://")):
        if args.database != "card":
            parser.error("only CARD can be downloaded")
        source = fetch_card(source, os.path.join(args.out_dir, "source"))
    ok = build(args.database, source, args.out_dir, ariba_cmd=args.ariba_cmd.split(),
               prepareref=not args.no_prepareref, source_label=args.source)
    sys.exit(0 if ok else 1)
