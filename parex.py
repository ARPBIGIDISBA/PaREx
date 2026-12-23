"""
This software is licensed under the Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International (CC BY-NC-SA 4.0).
More details: https://creativecommons.org/licenses/by-nc-sa/4.0/

This script is the main script to execute the pipeline. It receives the project name and the operation to execute
"""
import argparse
import logging
import sys
import os
import glob

# Add path Scripts to sys.path
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), 'programs_scripts')))


from modules.general_functions import (read_config, check_project, execute_command, init_cpu_pool,
                                         run_step, run_phases, StepLogFilter,
                                         stop_sessions_on_interrupt)
from programs_scripts.trimmomatic_run import trimmomatic_run
from programs_scripts.SPAdes_run import SPAdes_run
from programs_scripts.resfinder_run import resfinder_run
from programs_scripts.ariba_run import ariba_run, ariba_compare
from programs_scripts.oprD_run import oprD_run
from programs_scripts.piuAD import piuAD_run
from programs_scripts.mlst_run import mlst_run
from programs_scripts.gene_absence_run import gene_absence_run
from programs_scripts.snippy_run import snippy_run
from programs_scripts.PDC_run import PDC_run
from programs_scripts.generate_excel_run import generate_excel_run, generate_pdf_from_excel
from programs_scripts.novaseq_run import novaseq_run

logger = logging.getLogger(__name__)

if __name__ == "__main__":
    OPERATIONS_DEVELOPED = ["create_project", "create_sample_list","resistome", "trimmomatic", "unzip", "novaseq", "projects",
                             "SPAdes", "resfinder", "ariba", "ariba_compare", "oprD", "mlst", "gene_absence", "piuAD",
                              "analyze", "snippy", "PDC", "generate_excel", "generate_pdf"]
    
    parser = argparse.ArgumentParser(description='Execute pipeline scripts.')
    parser.add_argument('PROJECT_NAME', type=str, help='Nombre del projecto')
    parser.add_argument('operation', type=str, help=f"Existing operations: {' | '.join(OPERATIONS_DEVELOPED)}")
    parser.add_argument('--log-level', type=str, help='Log levels DEBUG, INFO, WARNING, ERROR', default="INFO")
    parser.add_argument('--force', action='store_true', help='Force the execution of the program even if the output already exists')
    parser.add_argument('--keep_output', action='store_true', help='Keep the output of the program')
    parser.add_argument('--clean_output', action='store_true', help='Clean the output of the program')
    parser.add_argument('--file', type=str, help='Direct Path to the file not use sample list', default=None)
    parser.add_argument('--add-full-hyperresistome', action='store_true', help='Add full hyperresistome to the output')
    parser.add_argument('-j', '--jobs', type=int, default=None,
                        help='CPUs to use. Each step works out how many samples it runs at once '
                             '(SPAdes 8 CPUs per sample, trimmomatic/snippy/ariba 4, the rest 1). Default: all CPUs')
    parser.add_argument('-t', '--threads', type=int, default=None,
                        help='Deprecated: same as -j')
    parser.add_argument('--serial', action='store_true',
                        help='resistome: run the steps one after another instead of the independent ones at the same time')

    # Optional arguments for specific operations
    parser.add_argument('--db', type=str, default=None,
                        help='ariba: databases to run, comma separated (e.g. card,resfinder). Default: all enabled in ariba.json')
    parser.add_argument('--protein', action='store_true', 
                        help='Use protein sequences instead of nucleotide sequences for PDC')
    
    # ADD TEXT FOR THE --help
    help_text = """
     `python parex.py list projects` \n
    this extra operation list all projects in the PROJECTS_PATH
    """
    parser.epilog = help_text

    args = parser.parse_args()
    CPUS = max(1, args.jobs or args.threads or os.cpu_count() or 1)
    init_cpu_pool(CPUS)
    stop_sessions_on_interrupt()

    extra_config = {
        "force": args.force,
        "keep_output": args.keep_output or not args.clean_output,
        "clean_output": args.clean_output,
        "log_level": args.log_level,
        "file": args.file,
        "protein": args.protein,
        "add_full_hyperresistome": args.add_full_hyperresistome,
        "cpus": CPUS,
        "jobs": 1,
        "threads": CPUS,
        "ariba_databases": args.db
    }

    PROJECT_NAME = args.PROJECT_NAME
    OPERATIONS = args.operation.split(",")
    
    general_config = os.path.join("programs_scripts", "configs", "general.json")
    config_general = read_config(general_config, ["PROJECTS_PATH"])
    PROJECTS_PATH = config_general["PROJECTS_PATH"]
    project_path = os.path.join(PROJECTS_PATH, PROJECT_NAME)
    
    if PROJECT_NAME != "list":
        check_project(project_path)
        logging.basicConfig(level=args.log_level.upper(),
                        format='%(asctime)s - %(levelname)s - %(step_tag)s%(message)s - %(filename)s:%(lineno)d',
                        datefmt='%Y-%m-%d %H:%M:%S',
                        handlers=[
                            logging.FileHandler(
                                os.path.join(project_path, "Logs", f'execute_pipeline.log'),
                                mode="w"),
                            logging.StreamHandler()
                        ])
        for handler in logging.getLogger().handlers:
            handler.addFilter(StepLogFilter())
        if args.threads and not args.jobs:
            logger.warning("-t/--threads is deprecated: use -j (number of CPUs)")
        logger.info("Using %d CPUs", CPUS)

    logger.info("executing operations: '%s'", " ".join(OPERATIONS))
    for operation in OPERATIONS:
        logger.info("Executing operation %s", operation)
        if operation not in OPERATIONS_DEVELOPED:
            logger.warning(f"Operation not found {operation}")
            logger.info(f"Operations available: {OPERATIONS_DEVELOPED}")
            sys.exit()
        if operation == "create_project":
            # comand line question if you are sure to continue
            logger.info(f"Creating project {PROJECT_NAME} estructure")
            project_path = os.path.join(PROJECTS_PATH, PROJECT_NAME)
            os.makedirs(project_path, exist_ok=True)
            os.makedirs(os.path.join(project_path, f"FASTQ_{PROJECT_NAME}"), exist_ok=True)
            os.makedirs(os.path.join(project_path, f"ANALYSIS_{PROJECT_NAME}"), exist_ok=True)
            with open(os.path.join(project_path, f"SAMPLES_LIST_{PROJECT_NAME}"), 'w') as file:
                pass
        elif operation == "projects":
            logger.info("Listing projects")
            # List folder name in PROJECTS_PATH
            projects = os.listdir(PROJECTS_PATH)
            for project in projects:
                print("project %s" % project)

        elif operation == "create_sample_list":
            file_name = f"SAMPLES_LIST_{PROJECT_NAME}"
            path = os.path.join(project_path, file_name)
            logger.info(f"Creating {file_name} file")
            logger.debug(f"File path: {path}")
            with open(path, 'w') as file:
                path_fasta = os.path.join(project_path, f"FASTQ_{PROJECT_NAME}")
                fastaq_files = glob.glob(f'{path_fasta}/*.fastq')
                fastaq_gz_files = glob.glob(f'{path_fasta}/*.fastq.gz')
                fastaq_files = fastaq_files + fastaq_gz_files
                if len(fastaq_files) == 0:
                    logger.warning(f"No files found in {path_fasta} Using denovo SPAdes path now")
                    path_fasta = os.path.join(project_path, f"ANALYSIS_{PROJECT_NAME}", "denovo_assemblies_SPAdes")
                    logger.debug(f'{path_fasta}/*.fasta')
                    fastaq_files = glob.glob(f'{path_fasta}/*.fasta')
                    fastaq_files = [os.path.basename(f).replace(".SPAdes.denovoassembly.fasta", "") for f in fastaq_files]

                else:
                    fastaq_files = [os.path.basename(f) for f in fastaq_files]
                    fastaq_files = [f.split("_R1")[0] for f in fastaq_files]
                    fastaq_files = [f.split("_R2")[0] for f in fastaq_files]
                    fastaq_files = list(set(fastaq_files))
                # Print out all filenames
                logger.debug("Files found:")
                for filename in fastaq_files:
                    logger.debug(filename)
                    file.write(filename + '\n')
                logger.info("Added %s samples to the list", len(fastaq_files))
        elif operation == "generate_excel":
            logger.info(f"Running generate_excell for project {PROJECT_NAME}")
            run_step("generate_excel", generate_excel_run, PROJECT_NAME, extra_config)
        elif operation == "generate_pdf":
            logger.info(f"Running generate PDF for project {PROJECT_NAME}")
            run_phases([[("generate_excel", generate_excel_run)], [("generate_pdf", generate_pdf_from_excel)]],
                       PROJECT_NAME, extra_config)
        elif operation == "trimmomatic":
            logger.info(f"Running trimmomatic for project {PROJECT_NAME}")
            run_step("trimmomatic", trimmomatic_run, PROJECT_NAME, extra_config)
        elif operation == "SPAdes":
            logger.info(f"Running SPAdes for project {PROJECT_NAME}")
            run_step("SPAdes", SPAdes_run, PROJECT_NAME, extra_config)
        elif operation == "resfinder":
            logger.info(f"Running resfinder for project {PROJECT_NAME}")
            run_step("resfinder", resfinder_run, PROJECT_NAME, extra_config)
        elif operation == "ariba":
            logger.info(f"Running ARIBA for project {PROJECT_NAME}")
            run_step("ariba", ariba_run, PROJECT_NAME, extra_config)
        elif operation == "ariba_compare":
            logger.info(f"Comparing ARIBA+ResFinder with resfinder for project {PROJECT_NAME}")
            ariba_compare(PROJECT_NAME)
        elif operation == "oprD":
            logger.info(f"Running oprD for project {PROJECT_NAME}")
            run_step("oprD", oprD_run, PROJECT_NAME, extra_config)
        elif operation == "gene_absence":
            logger.info(f"Running gene_absence for project {PROJECT_NAME}")
            run_step("gene_absence", gene_absence_run, PROJECT_NAME, extra_config)
        elif operation == "piuAD":
            logger.info(f"Running piuAD for project {PROJECT_NAME}")
            run_step("piuAD", piuAD_run, PROJECT_NAME, extra_config)

        elif operation == "mlst":
            logger.info(f"Running mlst for project {PROJECT_NAME}")
            run_step("mlst", mlst_run, PROJECT_NAME, extra_config)
        elif operation == "snippy":
            logger.info(f"Running snippy for project {PROJECT_NAME}")
            run_step("snippy", snippy_run, PROJECT_NAME, extra_config)
        elif operation == "PDC":
            logger.info(f"Running PDC for project {PROJECT_NAME}")
            run_step("PDC", PDC_run, PROJECT_NAME, extra_config)
        elif operation == "unzip":
            logger.info(f"Unzipping files for project {PROJECT_NAME}")
            path = os.path.join(project_path, f"FASTQ_{PROJECT_NAME}")
            fastaq_files = glob.glob(f'{path}/*.fastq*')
            for file in fastaq_files:
                # If the file is not gzipped, skip it
                if not file.endswith(".gz"):
                    logger.warning(f"File {file} is not gzipped")
                    continue
                else:
                    logger.info(f"Unzipping {file}")
                    execute_command(["gunzip", file])

        elif operation == "resistome" or operation == "analyze":
            logger.info(f"Running all for project {PROJECT_NAME}")
            # SPAdes and snippy only need the trimmed reads; the assembly steps only need SPAdes
            logger.info("short for (SPAdes | snippy), (resfinder | oprD | PDC | mlst | gene_absence), generate_excel, generate_pdf%s",
                        " one after another (--serial)" if args.serial else "")
            run_phases([
                [("SPAdes", SPAdes_run), ("snippy", snippy_run)],
                [("resfinder", resfinder_run), ("oprD", oprD_run), ("PDC", PDC_run), ("mlst", mlst_run),
                 ("gene_absence", gene_absence_run)],
                # ("piuAD", piuAD_run)
                [("generate_excel", generate_excel_run)],
                [("generate_pdf", generate_pdf_from_excel)],
            ], PROJECT_NAME, extra_config, serial=args.serial)

        elif operation == "novaseq":
            logger.info(f"Running novaseq for project {PROJECT_NAME}")
            run_step("novaseq", novaseq_run, PROJECT_NAME, extra_config)
        else:
            logger.warning("Operation not found %s", operation)
            logger.info("Operations available: %s", " \n ".join(OPERATIONS_DEVELOPED))
    
    
    # reference = args.REFERENCE    
    # makedirs(path.join(PROJECTS_PATH, "Logs"), exist_ok=True)

    # Execute trimmomatic process
    # trimmomatic_run(PROJECT_NAME)

    # Execute SPAdes analisis
    # SPAdes_run(PROJECT_NAME)

    # Execute bowtie analisis
    # bowtie_run(PROJECT_NAME, reference)

    # Execute resfinder analisis
    # resfinder_run(PROJECT_NAME)

    # Execute oprD analisis
    # oprD_run(PROJECT_NAME)
