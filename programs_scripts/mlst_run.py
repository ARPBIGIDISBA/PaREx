"""
This software is licensed under the Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International (CC BY-NC-SA 4.0).
More details: https://creativecommons.org/licenses/by-nc-sa/4.0/

This script is used to run the mlst program to get the sequence type of the samples

"""
import os
import argparse
import logging
import json
import csv
from modules.general_functions import read_args, execute_command, run_parallel
from modules.general_functions import configure_logs, init_configs
from modules.sample_errors import StepErrors

logger = logging.getLogger(__name__)
script_path = os.path.abspath(__file__)
script_directory = os.path.dirname(script_path)
config = init_configs(script_directory, "mlst.json", required_keys=["MLST_PATH", "MLST_OPTIONS"])

def mlst_run(project_name, config=config, direct_file = None, extra_config={"force": False, "keep_output": True}):
    ''' 
        this function is used to apply the resfinder program to the denovo files output of SPAdes

        parameters:
            project_name (str): Name of the project
            config dict (dict): readed from Path  is mlst.json
            direct_file (str): path to the file instead of list in sample list

        results:

    '''

    if direct_file is None and extra_config.get("file") is not None:
        direct_file = extra_config.get("file")
    
    # Read command line arguments, sample list and config file  or direct file
    if not direct_file:
        samples = read_args(project_name, config)
    else:
        samples = [direct_file]


    PROJECTS_PATH = config["PROJECTS_PATH"]
    # list of coma separated options https://github.com/ablab/spades#sec3.2
    
    MLST_OPTIONS = config['MLST_OPTIONS']

    # Create project directory in case it is not created
    PROJECT_PATH = os.path.join(PROJECTS_PATH, project_name)
    os.makedirs(PROJECT_PATH, exist_ok=True)

    SPADES_FILES_PATH = os.path.join(PROJECT_PATH, f"ANALYSIS_{project_name}", "denovo_assemblies_SPAdes")
    
    OUTPUT_PATH =  os.path.join(PROJECT_PATH, f"ANALYSIS_{project_name}", "mlst_results")
    errors = StepErrors(os.path.join(PROJECT_PATH, f"ANALYSIS_{project_name}"), "mlst")
    os.makedirs(OUTPUT_PATH, exist_ok=True)
    
    results_data = [
        ["sample_name", "scheme", "sequence_type", "alleles"]
    ]
    def process_sample(sample_name):
        results_data = []
        # Limpiar por si hay espacios en blanco
        if direct_file:
            SPADES_FILE = sample_name
            sample_name = os.path.basename(sample_name)
            sample_name = sample_name[0:-len(".fasta")]
        else:
            sample_name = sample_name.strip()
            logger.info("Processing sample %s", sample_name)
            # Definir los ficheros de entrada 1 y 2 
            SPADES_FILE = os.path.join(SPADES_FILES_PATH, f"{sample_name}.SPAdes.denovoassembly.fasta")

        logger.info("Using SPAdes file: %s", SPADES_FILE)
        execute = True
        if not os.path.exists(SPADES_FILE):
            execute = False
            logger.error("You have to run first the trimmomatic / SPades process or use a difect file --file path_to_file")
            logger.error("This file does not exist: %s", SPADES_FILE)
            errors.add(sample_name, "assembly not found")
        
        if execute:
            os.makedirs(os.path.join(OUTPUT_PATH, "outputs"), exist_ok=True)
            json_file = os.path.join(OUTPUT_PATH, "outputs", f"{sample_name}.json")
            command_mslt = [config["MLST_PATH"], SPADES_FILE] + MLST_OPTIONS + ["--json", json_file, "--label", sample_name]
            result = execute_command(command_mslt)
            if result:
                if os.path.exists(json_file):
                    with open(json_file) as json_file:
                        data = json.load(json_file)
                        record = data[0]
                        id_ = record["id"]
                        scheme = record["scheme"]
                        sequence_type = record["sequence_type"]
                        alleles = record["alleles"]
                        output = f"{id_} {scheme} {sequence_type} "
                        logger.info("MLST output: %s", output)
                        # Sort alleles alphabetically by gene name
                        sorted_alleles = sorted(alleles.items(), key=lambda x: x[0])
                        output += " ".join([f"{gene}({allele})" for gene, allele in sorted_alleles])
                        alleles = " ".join([f"{gene}({allele})" for gene, allele in sorted_alleles])
                        results_data.append([sample_name, scheme, sequence_type, alleles])
                        logger.info(output)
        return results_data

    sample_of = (lambda f: os.path.basename(f.strip())[:-len(".fasta")]) if direct_file else (lambda x: x.strip())

    results = run_parallel(errors.wrap(process_sample, sample_of), samples, extra_config.get("jobs", 1))

    errors.save()

    for rows in results:
        if rows:
            results_data.extend(rows)

    # Crear y escribir en el archivo CSV usando punto y coma como delimitadorç
    filename = os.path.join(OUTPUT_PATH, f"{project_name}_mlst_results.csv")
    with open(filename, mode='w', newline='', encoding='utf-8') as file:
        writer = csv.writer(file, delimiter=';')
        writer.writerows(results_data)

    logger.info("MLST results written in %s", filename)
    if not extra_config["keep_output"]:
        path = os.path.join(OUTPUT_PATH, "outputs")
        logger.info("Removing outputs directory")
        os.system("rm -rf " + path)

        
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Procesa algunos argumentos.')
    parser.add_argument('PROJECT_NAME', type=str, help='Nombre del projecto')
    parser.add_argument('--file', type=str, help='Path to the file', default=None)
    parser.add_argument('--json-config', type=str, help='Json file in the config directory', default=None)
    parser.add_argument('--force', action='store_true', help='Force the execution of the program')
    parser.add_argument('--keep_output', action='store_true', default=True, help='Keep the output files')

    args = parser.parse_args()
    project_name = args.PROJECT_NAME

    if args.json_config:
        config = init_configs(script_directory, f"{args.json_config}.json", required_keys=["MLST_PATH", "MLST_OPTIONS"])

    # Start the python logging variable to generate a file
    configure_logs(project_name, "mlst", config)

    logger = logging.getLogger(__name__)

    mlst_run(project_name, config, args.file, extra_config={"force": args.force, "keep_output": args.keep_output})
