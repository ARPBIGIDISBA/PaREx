"""
This software is licensed under the Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International (CC BY-NC-SA 4.0).
More details: https://creativecommons.org/licenses/by-nc-sa/4.0/"

This script is used to run the PDC program to compare the nucleotide sequences with the protein sequences
"""
import os
import sys
import argparse
import logging
import json
import csv
import re
from modules.general_functions import read_args, execute_command, run_parallel
from modules.general_functions import configure_logs, init_configs
from modules.sample_errors import StepErrors
from typing import List, Tuple, Optional
from modules.blast_functions import analize_sample, run_blast, get_differences

logger = logging.getLogger(__name__)
script_path = os.path.abspath(__file__)
script_directory = os.path.dirname(script_path)
config = init_configs(script_directory, "PDC.json", required_keys=["TBLASTN_OPTIONS"])

def _parse_del(token: str) -> Optional[Tuple[int, int, str, str]]:
    """
    Devuelve (ini_pos, fin_pos, ini_AA, fin_AA) si es borrado, si no None.
    Acepta: "G229-", "G229-Y230del"
    """
    s = token.strip()

    m1 = re.fullmatch(r'([A-Z])(\d+)-', s)
    if m1:
        aa, p = m1.group(1), int(m1.group(2))
        return (p, p, aa, aa)

    m2 = re.fullmatch(r'([A-Z])(\d+)-([A-Z])(\d+)del', s)
    if m2:
        aa1, p1, aa2, p2 = m2.group(1), int(m2.group(2)), m2.group(3), int(m2.group(4))
        if p2 < p1:
            p1, p2, aa1, aa2 = p2, p1, aa2, aa1
        return (p1, p2, aa1, aa2)

    return None

def _fmt_del(p1: int, p2: int, aa1: str, aa2: str) -> str:
    return f"{aa1}{p1}del" if p1 == p2 else f"{aa1}{p1}-{aa2}{p2}del"

def merge_deletions_preserve(items: List[str]) -> List[str]: 
    """
    Funde borrados consecutivos/solapados en un solo rango.
    Mantiene en la lista todo lo demás sin tocar.
    Reemplaza el primer elemento del run por el rango mergeado y elimina el resto del run.
    """
    out = items[:]  # copia para modificar por índice
    run_active = False
    run_start_idx = None
    run_p1 = run_p2 = None
    run_aa1 = run_aa2 = None

    for i, tok in enumerate(items):
        parsed = _parse_del(tok)
        if parsed:
            p1, p2, aa1, aa2 = parsed

            if not run_active:
                # iniciar run
                run_active = True
                run_start_idx = i
                run_p1, run_p2 = p1, p2
                run_aa1, run_aa2 = aa1, aa2
                # el primer token se reemplazará al cerrar el run
            else:
                # ¿continúa/solapa?
                if p1 <= run_p2 + 1:
                    # extender
                    if p2 > run_p2:
                        run_p2, run_aa2 = p2, aa2
                    out[i] = None  # eliminar este token, quedará absorbido
                else:
                    # cerrar run anterior y abrir otro
                    out[run_start_idx] = _fmt_del(run_p1, run_p2, run_aa1, run_aa2)
                    run_start_idx = i
                    run_p1, run_p2 = p1, p2
                    run_aa1, run_aa2 = aa1, aa2
        else:
            # token no-borrado: cerrar run si estaba abierto
            if run_active:
                out[run_start_idx] = _fmt_del(run_p1, run_p2, run_aa1, run_aa2)
                run_active = False
                run_start_idx = None
            # dejar tok tal cual

    # fin de lista: cerrar run si quedó abierto
    if run_active:
        out[run_start_idx] = _fmt_del(run_p1, run_p2, run_aa1, run_aa2)

    # limpiar eliminados
    return [t for t in out if t not in (None, "")]

def PDC_run(project_name, config=config, direct_file = None, extra_config={"force": False, "keep_output": True}):
    ''' 
        This function is the main function to run the PDC anylisis

        parameters:
            project_name (str): Name of the project
            config dict (dict): readed from Path  is resfinder.json
            direct_file (str): path to the file instead of list in sample list
            extra_config (dict): Extra config to set the parameters
                force (bool): Force
                keep_output (bool): Keep the output
                protein (bool): Set the flag to work with protein
                nucleotide (bool): Set the flag to work with nucleotide
        results:

    '''
    
    if direct_file is None and extra_config.get("file") is not None:
        direct_file = extra_config.get("file")

    if "nucleotide" not in extra_config.keys():
        extra_config["nucleotide"] = False
    if "protein" not in extra_config.keys():
        extra_config["protein"] = False

    if extra_config["nucleotide"] and extra_config["protein"]:
        logger.error("You can not use both nucleotide and protein at the same time")
        sys.exit(1)
    if not extra_config["nucleotide"] and not extra_config["protein"]:
        logger.warning("You are not using nucleotide or protein, defaulting to nucleotide")
        extra_config["nucleotide"] = True


    # Read command line arguments, sample list and config file  or direct file
    if not direct_file:
        samples = read_args(project_name, config)
    else:
        samples = [direct_file]
    
    PROJECTS_PATH = config["PROJECTS_PATH"]
    TBLASTN_OPTIONS = config['TBLASTN_OPTIONS']

    
    # Create project directory in case it is not created, read files and create output directory
    PROJECT_PATH = os.path.join(PROJECTS_PATH, project_name)
    os.makedirs(PROJECT_PATH, exist_ok=True)
    SPADES_FILES_PATH = os.path.join(PROJECT_PATH, f"ANALYSIS_{project_name}", "denovo_assemblies_SPAdes")
    OUTPUT_PATH =  os.path.join(PROJECT_PATH, f"ANALYSIS_{project_name}", "PDC_results")
    errors = StepErrors(os.path.join(PROJECT_PATH, f"ANALYSIS_{project_name}"), "PDC")
    os.makedirs(OUTPUT_PATH, exist_ok=True)


    # Read PDC Database
    PDC_DATABASE_PATH = os.path.join(config['DATABASE_PATH'], 'PDC', 'PDCs_seq')

    # we iterate over the files in the nucleotide path and the search the associate protein file in the protein path
    files_protein = os.listdir(PDC_DATABASE_PATH)
    # Get only files with extension .fasta
    files_protein = [file for file in files_protein if file.endswith(".fasta")]
    pattern =  r"^PDC-(.+?)\.fasta$" # Get everything after the - until the .fasta

    # Usar re.search para encontrar el patrón
    files = []
    for name in files_protein:
        # Buscamos el primer bloque de números que aparezca después de PDC-
        match = re.search(r"PDC-(\d+)", name)
        if match:
            pdc_number = int(match.group(1))
            pdc_name = name.replace(".fasta", "")
            files.append([name, pdc_name, pdc_number])
        
    # Ordenamos estrictamente por el número extraído
    files.sort(key=lambda x: x[2])

    # Limpiamos la lista para dejarla en el formato [archivo, nombre]
    files = [[f[0], f[1]] for f in files]

    results_data = [
        ["sample_name","PDC", "PDC_REFERENCE", "bit_score", "gaps", "identity"]
    ]
    executed_samples = []

    def process_sample(sample_name):
        results_data = []
        
        if direct_file:
            SPADES_FILE = sample_name.strip()
            sample_name = os.path.basename(sample_name)
            sample_name = sample_name[0:-len(".fasta")]
        else:
            sample_name = sample_name.strip()
            logger.debug("Processing sample %s", sample_name)
            SPADES_FILE = os.path.join(SPADES_FILES_PATH, f"{sample_name}.SPAdes.denovoassembly.fasta")
            
        logger.info("********* %s ***********************", sample_name)   
        logger.debug("Using SPAdes file: %s", SPADES_FILE)
        execute = True
        if not os.path.exists(SPADES_FILE):
            execute = False
            logger.error("You have to run first the spades process")
            logger.error("This file does not exist: %s", SPADES_FILE)
            errors.add(sample_name, "assembly not found")
        
        if execute:
            # First check with nucleotide
            PDC1N_PATH = os.path.join(os.path.dirname(PDC_DATABASE_PATH), "PDC-1nt.fasta")
            outputname = f"PDC-1nt"
            result = run_blast(sample_name, outputname, PDC1N_PATH, OUTPUT_PATH, SPADES_FILE, tblastn=False, BLAST_OPTIONS=["-evalue", "10"])
            if result:
                output_file_nucleotide = os.path.join(OUTPUT_PATH, "outputs", f"{sample_name}_{outputname}.json")
                results = analize_sample(output_file_nucleotide, outputname, "nucleotide", cover_limit=0, check_ends=True)
                differences_nt = results["differences"]
                # Check if array or string
                if isinstance(differences_nt, str):
                    differences_nt = [differences_nt]
                logger.info("Nucleotide PDC-1 results raw: %s", ",".join(differences_nt))
                
                non_functional = False
                for diff in differences_nt:
                    # GEt number after ins or del 
                    # If it is ins and not multiple of 3
                    if "ins" in diff:
                        ins_match = re.search(r'ins(\d+)', diff)
                        if ins_match:
                            ins_number = int(ins_match.group(1))
                            if ins_number % 3 != 0:
                                non_functional = True
                                logger.info("Nucleotide PDC-1 Non-Functional detected due to insertion: %s", diff)
                                break
                            else:
                                logger.debug("Nucleotide PDC-1 Functional insertion detected: %s", diff)
                                logger.debug("Insertion number %s is multiple of 3", ins_number)
                    elif "del" in diff:
                        del_match = re.search(r'del(\d+)', diff)
                        if del_match:
                            del_number = int(del_match.group(1))
                            if del_number % 3 != 0:
                                non_functional = True
                                logger.info("Nucleotide PDC-1 Non-Functional detected due to deletion: %s", diff) 
                                break
                            else:
                                logger.debug("Nucleotide PDC-1 Functional deletion detected: %s", diff)
                                logger.debug("Deletion number %s is multiple of 3", del_number)
                
                if results.get("not_complete"):
                    # PDC-1nt sin cubrir los extremos (p. ej. codón de inicio perdido): no se clasifica por proteína
                    logger.info("Nucleotide PDC-1 not complete in sample %s: %s", sample_name, ",".join(differences_nt))
                    results_data.append([sample_name, ",".join(differences_nt), "Not complete", results["bit_score"], results["gaps"], results["identity"]])
                elif non_functional:
                    logger.info("Nucleotide PDC-1 Non-Functional detected in sample %s", sample_name)
                    results_data.append([sample_name, f"Non-Functional ({','.join(differences_nt)})","Non-Functional", results["bit_score"], results["gaps"], results["identity"]])

                else:
                    PDC1 = {}
                    max_bitscore = {
                        "name": "deleted",
                        "value": -1,
                        "gaps":-1,
                        "identity": -1,
                        "hsps": -1,
                        "differences": "",
                        "path": ""
                    }
                    
                    
                    for index, file in enumerate(files):
                        file, name = files[index]
                        
                        if file.find(".fasta") == -1:
                            continue
                        
                        logger.debug("Processing sample %s", name)
                        file = os.path.join(PDC_DATABASE_PATH, file)
                        logger.debug("Using protein file: %s", file)
                        
                        output_file = os.path.join(OUTPUT_PATH, "outputs", f"{sample_name}_{name}.json")
                        os.makedirs(os.path.join(OUTPUT_PATH, "outputs"), exist_ok=True)
                        logger.debug("Output file %s", output_file)
                        
                        # This is for nucleotide
                        if extra_config["nucleotide"]:
                            command_protein = ["tblastn", "-query", file, "-subject", SPADES_FILE, "-out", output_file, "-outfmt", "15"] + TBLASTN_OPTIONS
                        # This is for protein
                        elif extra_config["protein"]:
                            command_protein = ["blastp", "-query", file, "-subject", SPADES_FILE, "-out", output_file, "-outfmt", "15"] + TBLASTN_OPTIONS
                        
                        
                        if extra_config["force"] or not os.path.exists(output_file):
                            logger.debug("Executing command: %s", " ".join(command_protein))
                            result = execute_command(command_protein)
                        else:
                            if os.path.exists(output_file):
                                logger.debug("Output file %s already exists", output_file)
                                result = True
                            else:
                                logger.error("Output file %s does not exist", output_file)
                                result = False
                    
                        if result:
                            # Read the json file and get the results
                            results = analize_sample(output_file, name, "protein", cover_limit=90)
                            
                            logger.debug("***********************************************")
                            logger.info("(%s/%s)) gaps: %s identity:%.2f  pdc %s againts %s ",index, len(files_protein), results["gaps"], results["identity"], name, sample_name)
                            logger.debug("***********************************************")
                            
                            bit_score = results["bit_score"]
                            gaps = results["gaps"]
                            identity = results["identity"]
                            
                            logger.debug("Gaps %s", gaps)
                            logger.debug("Bit score %s", bit_score)
                            logger.debug("Identity %s", identity)
                            
                            if name == "PDC-1":
                                logger.debug("PDC-1 found")
                                PDC1["path"] = file
                                PDC1["value"] = bit_score
                                PDC1["gaps"] = gaps
                                PDC1["identity"] = identity
                                PDC1["differences"] = results["differences"]
                                
                            if bit_score >= max_bitscore["value"]:
                                # read text from protein file
                                with open(file, "r") as f:
                                    # From first line >WP_063864573.1 extended-spectrum class C beta-lactamase PDC-2 [Pseudomonas aeruginosa] extract WP_063864573.1 
                                    protein_text = f.readline()
                                    # Example >WP_063864573.1 extended-spectrum class C beta-lactamase PDC-2 [Pseudomonas aeruginosa] extract WP_063864573.1 firts oart if split(" ")[0]
                                    full_name = "{} ({})".format(name, protein_text.split(" ")[0][1:])

                                # Save the max bitscore
                                max_bitscore["name"] = full_name
                                max_bitscore["path"] = file
                                max_bitscore["value"] = bit_score
                                max_bitscore["gaps"] = gaps
                                max_bitscore["identity"] = identity
                                max_bitscore["differences"] = results["differences"]
                            
                            if gaps == 0 and identity == 100:
                                # read text from protein file
                                with open(file, "r") as f:
                                    # From first line >WP_063864573.1 extended-spectrum class C beta-lactamase PDC-2 [Pseudomonas aeruginosa] extract WP_063864573.1 
                                    protein_text = f.readline()
                                    # Example >WP_063864573.1 extended-spectrum class C beta-lactamase PDC-2 [Pseudomonas aeruginosa] extract WP_063864573.1 firts oart if split(" ")[0]
                                    full_name = "{} ({})".format(name, protein_text.split(" ")[0][1:])
                                    
                                max_bitscore["name"] = full_name
                                max_bitscore["path"] = file
                                max_bitscore["value"] = bit_score
                                max_bitscore["gaps"] = gaps
                                max_bitscore["identity"] = identity
                                max_bitscore["differences"] = results["differences"]
                                logger.info("***********************************************")
                                logger.info("PDC found '%s' on sample %s", name, sample_name)
                                logger.info("***********************************************")
                                break
                        else:
                            logger.error("PDC failed assembly failed on sample %s", sample_name)

                    differences = PDC1.get("differences", [])
                    merged_differences = merge_deletions_preserve(differences)
                    
                    logger.debug("PDC-1 merged differences %s", ",".join(merged_differences))
                    PDC1["differences"] = merged_differences
                    
                    if max_bitscore["gaps"] == -1:
                        logger.warning("PDC failed assembly failed on sample %s", sample_name)
                        results_data.append([sample_name, "deleted", "deleted", max_bitscore["value"], max_bitscore["gaps"], max_bitscore["identity"]])
                    elif max_bitscore["gaps"] == 0 and max_bitscore["identity"] == 100:
                        logger.info("***********************************************")  
                        if ",".join(PDC1["differences"]) == "deleted":
                            max_bitscore["name"] = "deleted"
                        results_data.append([sample_name, ",".join(PDC1["differences"]), max_bitscore["name"],  max_bitscore["value"], max_bitscore["gaps"], max_bitscore["identity"]])
                    else:
                        if ",".join(PDC1["differences"]) == "deleted":
                            results_data.append([sample_name, "deleted", "deleted",  max_bitscore["value"], max_bitscore["gaps"], max_bitscore["identity"]])
                        else:
                            # Check if differences contains a value finished in X:
                            added = False
                            for diff in PDC1["differences"]:
                                if diff.endswith("X"):
                                    logger.info("***********************************************")  
                                    logger.info("PDC Non-Functional found '%s' on sample %s due to stop codon", diff, sample_name)
                                    logger.info("***********************************************")  
                                    results_data.append([sample_name, f"Non-Functional({','.join(PDC1['differences'])})", "Non-Functional",  max_bitscore["value"], max_bitscore["gaps"], max_bitscore["identity"]])
                                    added = True
                                    break
                            if not added:
                                results_data.append([sample_name, ",".join(PDC1["differences"]), "new type",  max_bitscore["value"], max_bitscore["gaps"], max_bitscore["identity"]])
            executed_samples.append(sample_name)
        return results_data

    sample_of = (lambda f: os.path.basename(f.strip())[:-len(".fasta")]) if direct_file else (lambda x: x.strip())

    results = run_parallel(errors.wrap(process_sample, sample_of), samples, extra_config.get("jobs", 1))

    errors.save()

    for rows in results:
        if rows:
            results_data.extend(rows)
    
    if executed_samples:
        # Crear y escribir en el archivo CSV usando punto y coma como delimitador
        filename = os.path.join(OUTPUT_PATH, f"{project_name}_PDC_results.csv")
        with open(filename, mode='w', newline='', encoding='utf-8') as file:
            writer = csv.writer(file, delimiter=';')
            writer.writerows(results_data)

        logger.info("PDC analysis finished: result in %s", filename)
        if not extra_config["keep_output"]:
            os.system(f"rm -r {os.path.join(OUTPUT_PATH, 'output')}")

    else:
        logger.error("PDC analysis finished but no results found")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Procesa algunos argumentos.')
    parser.add_argument('PROJECT_NAME', type=str, help='Nombre del projecto')
    parser.add_argument('--parse-output', action='store_true', help='Set the flag to not execute but only process json file')   
    parser.add_argument('--file', type=str, help='Path to the file', default=None)
    parser.add_argument('--json-config', type=str, help='Json file in the config directory', default=None)
    parser.add_argument('--log-level', type=str, help='Log levels DEBUG, INFO, WARNING, ERROR', default=None)
    parser.add_argument('--force', action='store_true', help='Force the execution of the program')
    parser.add_argument('--keep_output', action='store_true', help='Keep the output')
    # Define argumnents if we want to work in protein or nucleotide default is protein
    
    parser.add_argument('--protein', action='store_true', default=False, help='Set the flag to work with protein')
    parser.add_argument('--nucleotide', action='store_true', default=True, help='Set the flag to work with nucleotide')
                            
    args = parser.parse_args()
    project_name = args.PROJECT_NAME

    if args.json_config:
        config = init_configs(script_directory, f"{args.json_config}.json", required_keys=["TBLASTN_OPTIONS", "PROTEIN_PATH"])

    # Start the python logging variable to generate a file
    configure_logs(project_name, "PDC", config, log_level=args.log_level)

    logger = logging.getLogger(__name__)

    PDC_run(project_name, config, args.file, extra_config={"force": args.force, "keep_output": args.keep_output, "protein": args.protein, "nucleotide": args.nucleotide, "file": args.file})    



