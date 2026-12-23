"""
This software is licensed under the Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International (CC BY-NC-SA 4.0).
More details: https://creativecommons.org/licenses/by-nc-sa/4.0/"

Runs ARIBA on the trimmed reads (FASTQ_Trimmomatic) against each database enabled in ariba.json.
It runs in parallel to resfinder_run (it does not replace it yet):

    ANALYSIS_<p>/ariba_results/<db>/<sample>/report.tsv                       raw ARIBA output
    ANALYSIS_<p>/ariba_results/<db>/csv_samples/<sample>.fullcoverage.csv     complete genes (flag in VALID_FLAGS)
    ANALYSIS_<p>/ariba_results/<db>/not_complete/<sample>.not_complete.csv    the rest of the genes found
    ANALYSIS_<p>/ariba_results/<db>/<p>_ariba_<db>_summary.xlsx              summary of the complete genes
    ANALYSIS_<p>/ariba_results/<p>_ariba_vs_resfinder.xlsx                    concordance with resfinder_run (ariba_compare)

Databases: ARIBA_DATABASES_PATH/<path> (built with ariba_prepare_db.py, not versioned, e.g. Programs/ariba_databases/card).
The intrinsic and classification files of each database are relative to DATABASE_PATH (PaREX-databases).

Filtering order (Carla, 2026-12-16): drop intrinsic genes, then split complete / not complete by the ARIBA flag.
The resfinder database writes the same csv columns as resfinder_run (plus flag and mutations), so
process_resfinder_samples can summarise it. Databases are built with ariba_prepare_db.py.
"""
import os
import csv
import glob
import shutil
import argparse
import logging
import pandas as pd
from modules.general_functions import read_args, execute_command, run_parallel, threads_per_job
from modules.general_functions import configure_logs, init_configs
from generate_excel_run import process_resfinder_samples
import ariba_prepare_db as prep

logger = logging.getLogger(__name__)
script_path = os.path.abspath(__file__)
script_directory = os.path.dirname(script_path)
config = init_configs(script_directory, "ariba.json", required_keys=["ARIBA_CMD", "ARIBA_DATABASES"])

RESFINDER_HEADER = ["name", "identity", "coverage", "ref_start_pos", "ref_end_pos", "ref_seq_lenght", "coverage",
                    "ref_id", "query_id", "query_start_pos", "query_end_pos", "ref_acc", "grade", "phenotypes",
                    "flag", "mutations"]
CARD_HEADER = ["name", "aro", "gene_family", "drug_class", "mechanism", "identity", "coverage", "ref_seq_length",
               "ctg_cov", "ref_id", "cluster", "flag", "mutations", "parex_class"]

# PaREx class of each CARD reference (Carla, 2026-12-23): column CLASIFICACION PAREX of the classification tsv
# (ariba.json "classification"), one row per ref_id. Same groups as the resfinder summary (process_resfinder_samples).
CLASSIFICATION_COLUMN = "CLASIFICACION PAREX"
PAREX_CLASSES = {"aminoglycoside": "CARD_aminoglycosides", "fluoroquinolones": "CARD_fluoroquinolones",
                 "beta": "CARD_beta_lactamases", "other": "CARD_other"}

# ARIBA flag (report.tsv column 'flag', ariba/flag.py) is a sum of bits:
#     1 assembled                       16 unique_contig                      256 hit_both_strands
#     2 assembled_into_one_contig       32 scaffold_graph_bad                 512 has_variant
#     4 region_assembled_twice          64 assembly_fail                     1024 ref_seq_choose_fail
#     8 complete_gene                  128 variants_suggest_collapsed_repeat
# Provisional list given by Carla from memory (2026-12-16), configurable as VALID_FLAGS in ariba.json:
#    27 = 1+2+8+16              assembled in one unique contig, complete gene
#   155 = 27+128                same, variants suggest a collapsed repeat
#   539 = 27+512                same as 27, with variants
#   667 = 27+128+512            same as 155, with variants
#   655 = 1+2+4+8+128+512       complete gene in one contig but region assembled twice (not unique_contig)
# 1559 (1+2+4+16+512+1024) was also mentioned but lacks complete_gene (8): left out until Carla confirms.
DEFAULT_VALID_FLAGS = [27, 155, 539, 655, 667]


def read_annotations(db_path):
    path = os.path.join(db_path, "annotations.tsv")
    if not os.path.exists(path):
        logger.warning("No annotations.tsv in %s: genes will only carry the ARIBA reference name", db_path)
        return {}
    with open(path, newline="") as f:
        annotations = {row["ref_id"]: row for row in csv.DictReader(f, delimiter="\t")}
    # ariba prepareref renames refs again ('-' -> '_', ...) and report.tsv uses those names: alias them
    rename_info = os.path.join(db_path, "ariba_db", "00.rename_info")
    if os.path.exists(rename_info):
        with open(rename_info) as f:
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) == 2 and parts[0] in annotations:
                    annotations[parts[1]] = annotations[parts[0]]
    return annotations


def read_intrinsic(path):
    """One gene name (or ARO accession) per line; '#' starts a comment, also after the entry.
    Missing file -> nothing filtered."""
    if not path or not os.path.exists(path):
        logger.warning("Intrinsic genes file not found: %s. No intrinsic genes will be filtered", path)
        return set()
    with open(path) as f:
        return {line.split("#", 1)[0].strip() for line in f if line.split("#", 1)[0].strip()}


def read_classification(path):
    """{ref_id: label} from the CLASIFICACION PAREX column. Missing file -> {} (no CARD classification)."""
    if not path or not os.path.exists(path):
        logger.warning("CARD classification file not found: %s. CARD genes will not be classified", path)
        return {}
    with open(path, newline="", encoding="utf-8-sig") as f:
        return {row["ref_id"]: (row.get(CLASSIFICATION_COLUMN) or "").strip()
                for row in csv.DictReader(f, delimiter="\t") if row.get("ref_id")}


def parex_class(label, hit):
    """PaREx group for a CARD hit from Carla's label; 'intrinsic' genes are dropped.
    'aminoglucosidos/SOLO SI ID ESTA AL 100% (27)': aminoglycoside only at 100 % identity with flag 27, else other."""
    label = label.strip().upper()
    if label.startswith("INTRINSEC"):
        return "intrinsic"
    if label.startswith("BETA"):
        return "beta"
    if label.startswith("AMINOGLUC"):
        if "100" in label:
            return "aminoglycoside" if hit["identity"] == 100 and hit["flag"] == 27 else "other"
        return "aminoglycoside"
    if label.startswith("QUINOLON"):
        return "fluoroquinolones"
    if label and label != "OTHER":
        logger.warning("Unknown CARD PaREx class '%s': counted as other", label)
    return "other"


def normalize_gene(name):
    """Gene name comparable across databases: ResFinder writes blaOXA-50/fosA, CARD OXA-50/FosA and
    'Pseudomonas aeruginosa catB7'. Lower case, without the species prefix nor 'bla'."""
    name = name.strip().lower()
    if name.startswith("pseudomonas aeruginosa "):
        name = name[len("pseudomonas aeruginosa "):]
    return name[3:] if name.startswith("bla") else name


def parse_report(report_file):
    """ARIBA report.tsv has one row per variant of each reference and contig. Every (reference, contig)
    is kept as one hit, with the amino acid changes of all its rows (ref_ctg_change where var_seq_type
    is 'p') in 'mutations'. References that were not assembled (pc_ident '.') are skipped."""
    hits = {}
    with open(report_file, newline="") as f:
        lines = [l[1:] if l.startswith("#") else l for l in f]
    for row in csv.DictReader(lines, delimiter="\t"):
        ref = row.get("ref_name")
        if not ref or row.get("pc_ident", ".") == ".":
            continue
        key = (ref, row.get("ctg", ""))
        if key not in hits:
            ref_len = int(row["ref_len"])
            assembled = int(row["ref_base_assembled"]) if row["ref_base_assembled"] != "." else 0
            flag = row.get("flag", ".")
            hits[key] = {
                "ref_id": ref,
                "cluster": row.get("cluster", ""),
                "flag": int(flag) if flag.isdigit() else 0,
                "ref_len": ref_len,
                "identity": float(row["pc_ident"]),
                "coverage": assembled / ref_len * 100 if ref_len else 0.0,
                "ctg": row.get("ctg", ""),
                "ctg_cov": row.get("ctg_cov", ""),
                "mutations": [],
            }
        change = row.get("ref_ctg_change", ".")
        if row.get("var_seq_type") == "p" and change not in (".", "") and change not in hits[key]["mutations"]:
            hits[key]["mutations"].append(change)
    return list(hits.values())


def is_complete(hit, valid_flags):
    return hit["flag"] in valid_flags


def resfinder_rows(hits, annotations, intrinsic, valid_flags=DEFAULT_VALID_FLAGS):
    """(complete, not_complete) csv rows: intrinsic genes are dropped first, then split by flag."""
    intrinsic = {normalize_gene(g) for g in intrinsic}
    complete, not_complete = [], []
    for hit in hits:
        ann = annotations.get(hit["ref_id"], {})
        gene = ann.get("gene") or hit["ref_id"]
        if normalize_gene(gene) in intrinsic:
            continue
        # query_start/end hold the ARIBA cluster and contig: process_resfinder_samples merges hits
        # with equal positions and identity, i.e. alleles of the same locus
        row = [gene, f"{hit['identity']:.2f}", f"{hit['coverage']:.2f}", "", "", hit["ref_len"], f"{hit['coverage']:.2f}",
               hit["ref_id"], hit["ctg"], hit["cluster"], hit["ctg"], ann.get("accession", ""), "", ann.get("phenotypes", ""),
               hit["flag"], " ".join(hit["mutations"])]
        (complete if is_complete(hit, valid_flags) else not_complete).append(row)
    return complete, not_complete


def card_rows(hits, annotations, intrinsic, valid_flags=DEFAULT_VALID_FLAGS, classification=None):
    """(complete, not_complete) csv rows: intrinsic genes (name or ARO in the intrinsic list, or classified
    INTRINSECO) are dropped first, then split by flag. classification: {ref_id: label} (read_classification)."""
    intrinsic = {normalize_gene(g) for g in intrinsic}
    classification = classification or {}
    complete, not_complete = [], []
    for hit in hits:
        ann = annotations.get(hit["ref_id"], {})
        gene = ann.get("gene") or hit["ref_id"]
        if normalize_gene(gene) in intrinsic or normalize_gene(ann.get("aro", "")) in intrinsic:
            continue
        # report.tsv carries the ariba-renamed ref; the annotation row keeps the original ref_id
        label = classification.get(ann.get("ref_id", hit["ref_id"]), classification.get(hit["ref_id"]))
        group = parex_class(label, hit) if label is not None else ""
        if group == "intrinsic":
            continue
        row = [gene, ann.get("aro", ""), ann.get("gene_family", ""), ann.get("drug_class", ""), ann.get("mechanism", ""),
               f"{hit['identity']:.2f}", f"{hit['coverage']:.2f}", hit["ref_len"], hit["ctg_cov"], hit["ref_id"],
               hit["cluster"], hit["flag"], " ".join(hit["mutations"]), group]
        (complete if is_complete(hit, valid_flags) else not_complete).append(row)
    return complete, not_complete


def write_csv(path, header, rows, decimal_comma):
    with open(path, "w") as f:
        f.write(";".join(header) + "\n")
        for row in rows:
            line = ";".join(str(v) for v in row)
            # resfinder_run writes decimal commas (process_resfinder_samples expects them); CARD keeps dots
            # (its names contain dots) and joins multi-valued ARO fields with " | ", never ";"
            f.write((line.replace(".", ",") if decimal_comma else line) + "\n")


def card_summary(csv_dir):
    rows = []
    for file in sorted(glob.glob(os.path.join(csv_dir, "*.fullcoverage.csv"))):
        sample = os.path.basename(file).replace(".fullcoverage.csv", "")
        df = pd.read_csv(file, delimiter=";", dtype=str).fillna("")

        def joined(col):
            values = sorted({v.strip() for cell in df[col] for v in cell.split("|") if v.strip()})
            return ", ".join(values)
        groups = {}
        if "parex_class" in df.columns:   # same groups as the resfinder summary
            for group, column in PAREX_CLASSES.items():
                sub = df[df["parex_class"] == group]
                groups[column] = ", ".join(f"{g} ({i}%)" for g, i in zip(sub["name"], sub["identity"]))
        rows.append({
            "STRAIN ID": sample,
            **groups,
            "CARD_genes": ", ".join(f"{g} ({i}%)" for g, i in zip(df["name"], df["identity"])),
            "CARD_gene_family": joined("gene_family"),
            "CARD_drug_class": joined("drug_class"),
            "CARD_mechanism": joined("mechanism"),
            "CARD_mutations": ", ".join(f"{g}: {m}" for g, m in zip(df["name"], df.get("mutations", [])) if m),
        })
    return pd.DataFrame(rows).set_index("STRAIN ID") if rows else None


def concordance(resfinder_csv_dir, ariba_csv_dir):
    """Gene by gene comparison of resfinder_run (assembly) and ARIBA+ResFinder (reads), full coverage hits."""
    def genes(path):
        if not os.path.exists(path):
            return None
        df = pd.read_csv(path, delimiter=";", dtype=str).fillna("")
        return dict(zip(df["name"], df["identity"]))

    rows = []
    samples = {os.path.basename(p).replace(".fullcoverage.csv", "")
               for d in (resfinder_csv_dir, ariba_csv_dir) for p in glob.glob(os.path.join(d, "*.fullcoverage.csv"))}
    for sample in sorted(samples):
        res = genes(os.path.join(resfinder_csv_dir, f"{sample}.fullcoverage.csv"))
        ari = genes(os.path.join(ariba_csv_dir, f"{sample}.fullcoverage.csv"))
        if res is None or ari is None:
            rows.append({"sample": sample, "gene": "", "status": "only ARIBA run" if res is None else "only resfinder run",
                         "resfinder_identity": "", "ariba_identity": ""})
            continue
        for gene in sorted(set(res) | set(ari)):
            status = "both" if gene in res and gene in ari else ("only resfinder" if gene in res else "only ARIBA")
            rows.append({"sample": sample, "gene": gene, "status": status,
                         "resfinder_identity": res.get(gene, ""), "ariba_identity": ari.get(gene, "")})
    return pd.DataFrame(rows, columns=["sample", "gene", "status", "resfinder_identity", "ariba_identity"])


def select_databases(config, names=None):
    """(name, db) pairs to run. No names: every database of ARIBA_DATABASES not disabled. With names
    (list or "card,resfinder"; "all" = every enabled one): exactly those, even if disabled in ariba.json."""
    databases = config["ARIBA_DATABASES"]
    if isinstance(names, str):
        names = [n.strip() for n in names.split(",") if n.strip()]
    if not names or names == ["all"]:
        return [(n, db) for n, db in databases.items() if db.get("enabled", True)]
    unknown = [n for n in names if n not in databases]
    if unknown:
        logger.error("Unknown ARIBA database(s) %s. Available in ariba.json: %s", ", ".join(unknown), ", ".join(databases))
    return [(n, databases[n]) for n in names if n in databases]


def ariba_run(project_name, config=config, direct_file=None, extra_config={"force": False, "keep_output": True}):
    '''
        Runs ARIBA for every sample against each enabled database of ARIBA_DATABASES.

        parameters:
            project_name (str): Name of the project
            config (dict): ariba.json + general.json
            direct_file: not supported, ARIBA needs paired reads
    '''
    if direct_file or extra_config.get("file"):
        logger.error("ARIBA works on paired reads: --file (single assembly) is not supported")
        return

    samples = read_args(project_name, config)
    PROJECT_PATH = os.path.join(config["PROJECTS_PATH"], project_name)
    ANALYSIS_PATH = os.path.join(PROJECT_PATH, f"ANALYSIS_{project_name}")
    OUTPUT_PATH = os.path.join(ANALYSIS_PATH, "ariba_results")
    ARIBA_CMD = config["ARIBA_CMD"]
    ARIBA_OPTIONS = config.get("ARIBA_OPTIONS", [])
    threads = [] if "--threads" in ARIBA_OPTIONS else ["--threads", str(threads_per_job(extra_config))]
    if "VALID_FLAGS" in config:
        valid_flags = {int(f) for f in config["VALID_FLAGS"]}
    else:
        valid_flags = set(DEFAULT_VALID_FLAGS)
        logger.warning("No VALID_FLAGS in ariba.json: using the provisional flags %s", sorted(valid_flags))

    # generated databases (ariba_prepare_db.py) live with the tool, e.g. Programs/ariba_databases/<db>;
    # intrinsic and classification files are Carla's and stay in DATABASE_PATH (PaREX-databases)
    databases_root = config.get("ARIBA_DATABASES_PATH")
    if not databases_root:
        databases_root = config["DATABASE_PATH"]
        logger.warning("No ARIBA_DATABASES_PATH in ariba.json: ARIBA database paths are relative to DATABASE_PATH")

    for db_name, db in select_databases(config, extra_config.get("ariba_databases")):
        DB_PATH = os.path.join(databases_root, db["path"])
        # first run: build it from its "source" (ariba_prepare_db.py), e.g. into Programs/ariba_databases/<db>
        if not prep.ensure_database(db_name, db.get("source"), DB_PATH, ARIBA_CMD):
            continue
        annotations = read_annotations(DB_PATH)
        intrinsic = read_intrinsic(os.path.join(config["DATABASE_PATH"], db["intrinsic"]) if db.get("intrinsic") else None)
        classification = read_classification(os.path.join(config["DATABASE_PATH"], db["classification"])) \
            if db.get("classification") else {}
        DB_OUTPUT = os.path.join(OUTPUT_PATH, db_name)
        CSV_PATH = os.path.join(DB_OUTPUT, "csv_samples")
        NOT_COMPLETE_PATH = os.path.join(DB_OUTPUT, "not_complete")
        os.makedirs(CSV_PATH, exist_ok=True)
        os.makedirs(NOT_COMPLETE_PATH, exist_ok=True)
        version_file = os.path.join(DB_PATH, "VERSION.txt")
        if os.path.exists(version_file):
            shutil.copy(version_file, os.path.join(DB_OUTPUT, "DATABASE_VERSION.txt"))

        def process_sample(sample_name):
            sample_name = sample_name.strip()
            reads = find_reads(PROJECT_PATH, project_name, sample_name)
            if reads is None:
                logger.error("No FASTQ found for %s (trimmed or raw); skipping ARIBA %s", sample_name, db_name)
                return
            r1, r2 = reads
            out_dir = os.path.join(DB_OUTPUT, sample_name)
            report = os.path.join(out_dir, "report.tsv")
            if os.path.exists(report) and not extra_config.get("force"):
                logger.info("ARIBA %s report for %s already exists, skipping", db_name, sample_name)
            else:
                if os.path.isdir(out_dir):
                    shutil.rmtree(out_dir, ignore_errors=True)  # ariba run refuses an existing output directory
                if os.path.isdir(out_dir):
                    logger.error("Could not remove %s (is another ARIBA still running on it?)", out_dir)
                    return
                command = ARIBA_CMD + ["run"] + threads + ARIBA_OPTIONS + db.get("options", []) + \
                    [os.path.join(DB_PATH, "ariba_db"), r1, r2, out_dir]
                logger.info("Running ARIBA %s on %s", db_name, sample_name)
                # own session: ARIBA stops on any signal, also the SIGWINCH of resizing the terminal
                if not execute_command(command, new_session=True) or not os.path.exists(report):
                    logger.error("ARIBA %s failed on sample %s", db_name, sample_name)
                    return
            hits = parse_report(report)
            if db_name == "card":
                complete, not_complete = card_rows(hits, annotations, intrinsic, valid_flags, classification)
                header, decimal_comma = CARD_HEADER, False
            else:
                complete, not_complete = resfinder_rows(hits, annotations, intrinsic, valid_flags)
                header, decimal_comma = RESFINDER_HEADER, True
            write_csv(os.path.join(CSV_PATH, f"{sample_name}.fullcoverage.csv"), header, complete, decimal_comma)
            write_csv(os.path.join(NOT_COMPLETE_PATH, f"{sample_name}.not_complete.csv"), header, not_complete,
                      decimal_comma)
            old_partial = os.path.join(CSV_PATH, f"{sample_name}.partialcoverage.csv")   # layout before the flag filter
            if os.path.exists(old_partial):
                os.remove(old_partial)
            if not extra_config.get("keep_output", True):
                # keep only report.tsv, the rest (assemblies, bam) is large
                for entry in os.listdir(out_dir):
                    if entry != "report.tsv":
                        path = os.path.join(out_dir, entry)
                        shutil.rmtree(path) if os.path.isdir(path) else os.remove(path)

        run_parallel(process_sample, samples, extra_config.get("jobs", 1))

        df = card_summary(CSV_PATH) if db_name == "card" else process_resfinder_samples(CSV_PATH)
        if df is not None:
            summary = os.path.join(DB_OUTPUT, f"{project_name}_ariba_{db_name}_summary.xlsx")
            with pd.ExcelWriter(summary, engine="openpyxl") as writer:
                df.to_excel(writer, sheet_name=db_name, index=True)
            logger.info("Excel file generated %s", summary)

    logger.info("ARIBA process finished")


def find_reads(project_path, project_name, sample_name):
    """(R1, R2) for ARIBA: the Trimmomatic reads if they exist, else the raw FASTQ (.fastq.gz or .fastq),
    as SPAdes and snippy do. None if there are none."""
    trimmed = os.path.join(project_path, f"ANALYSIS_{project_name}", "FASTQ_Trimmomatic", f"{sample_name}_trim_R%s.fastq")
    raw = os.path.join(project_path, f"FASTQ_{project_name}", f"{sample_name}_R%s_001.fastq")
    for pattern in (trimmed, raw + ".gz", raw):
        r1, r2 = pattern % 1, pattern % 2
        if os.path.exists(r1) and os.path.exists(r2):
            if pattern != trimmed:
                logger.warning("Trimmed FASTQ not found for %s; running ARIBA on the raw FASTQ %s", sample_name, r1)
            return r1, r2
    return None


def ariba_compare(project_name, config=config):
    """Gene by gene concordance of resfinder_run (assembly) and ARIBA+ResFinder (reads). Needs both results."""
    ANALYSIS_PATH = os.path.join(config["PROJECTS_PATH"], project_name, f"ANALYSIS_{project_name}")
    RESFINDER_CSV = os.path.join(ANALYSIS_PATH, "resfinder_results", "csv_samples")
    ARIBA_CSV = os.path.join(ANALYSIS_PATH, "ariba_results", "resfinder", "csv_samples")
    for path, step in ((RESFINDER_CSV, "resfinder"), (ARIBA_CSV, "ariba --db resfinder")):
        if not os.path.isdir(path):
            logger.error("No results to compare in %s: run %s first", path, step)
            return None
    comparison = os.path.join(ANALYSIS_PATH, "ariba_results", f"{project_name}_ariba_vs_resfinder.xlsx")
    concordance(RESFINDER_CSV, ARIBA_CSV).to_excel(comparison, index=False)
    logger.info("Concordance with resfinder_run in %s", comparison)
    return comparison


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Run ARIBA on the trimmed reads of a project.')
    parser.add_argument('PROJECT_NAME', type=str, help='Nombre del projecto')
    parser.add_argument('--json-config', type=str, help='Json file in the config directory', default=None)
    parser.add_argument('--force', action='store_true', help='Run again even if report.tsv exists')
    parser.add_argument('--keep_output', action='store_true', default=True, help='Keep the output files')
    parser.add_argument('-j', '--jobs', type=int, default=1, help='Samples processed in parallel')
    parser.add_argument('--db', type=str, default=None, help='ARIBA databases, e.g. card,resfinder (default: all enabled)')
    parser.add_argument('--compare', action='store_true', help='Only build the concordance with resfinder_run')

    args = parser.parse_args()
    project_name = args.PROJECT_NAME
    if args.json_config:
        config = init_configs(script_directory, args.json_config, required_keys=["ARIBA_CMD", "ARIBA_DATABASES"])
    configure_logs(project_name, "ariba", config)
    if args.compare:
        ariba_compare(project_name, config)
    else:
        ariba_run(project_name, config, extra_config={"force": args.force, "keep_output": args.keep_output,
                                                      "jobs": args.jobs, "ariba_databases": args.db})
