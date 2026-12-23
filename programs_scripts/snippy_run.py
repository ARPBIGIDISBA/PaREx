"""
This software is licensed under the Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International (CC BY-NC-SA 4.0).
More details: https://creativecommons.org/licenses/by-nc-sa/4.0/"

This script is used to run the snippy program to get the polymorphisms of the samples
"""

import os
import argparse
import logging
from modules.general_functions import read_args, execute_command, run_parallel
from modules.general_functions import threads_per_job, memory_per_job_gb, with_option
from modules.general_functions import configure_logs, init_configs
from modules.sample_errors import StepErrors
import re
import pandas as pd
import traceback

logger = logging.getLogger(__name__)
script_path = os.path.abspath(__file__)
script_directory = os.path.dirname(script_path)

config = init_configs(script_directory, "snippy.json", required_keys=["SNIPPY_PATH", "SNIPPY_OPTIONS", "REFERENCE", "POLYMORPHISMS"])

amino_acids = {
    'Ala': 'A', 'Gly': 'G', 'Met': 'M', 'Ser': 'S',
    'Cys': 'C', 'His': 'H', 'Asn': 'N', 'Thr': 'T',
    'Asp': 'D', 'Ile': 'I', 'Pro': 'P', 'Val': 'V',
    'Glu': 'E', 'Lys': 'K', 'Gln': 'Q', 'Trp': 'W',
    'Phe': 'F', 'Leu': 'L', 'Arg': 'R', 'Tyr': 'Y',
    'fs':'fs', 'del':'del', 'ins':'ins', 'dup':'dup',
    'Ter':'Ter', "?": "", "ext": "ext", "*":"Stop", "Stop":"Stop"
}

def update_dataframe(df, sample_name, name, value):
    # Ensure sample_name exists in the DataFrame index
    if sample_name not in df.index:
        df.loc[sample_name] = pd.Series(dtype=object)  # Create a new row for sample_name
    
    # Ensure name exists in the DataFrame columns
    if name not in df.columns:
        df[name] = pd.Series(dtype=object)  # Create a new column for name

    # Append or assign value
    existing_value = df.loc[sample_name, name]
    if pd.notna(existing_value):  # Append to existing value if it's not NaN
        df.loc[sample_name, name] = f"{existing_value}, {value}"
    else:  # Assign new value if cell is empty
        df.loc[sample_name, name] = value

def translate_amino_acid(value, value_c=""):

    for key, translate in amino_acids.items():
        # Replace all the ocurrencies of the key in the string by its corresponding value
        value = value.replace(key, translate)

    # snpEff escribe el codón de parada de dos formas, p.Gln10* y p.Gln10Ter: las dos son un stop.
    # Ter se mantiene cuando abre la notación: Ter443ext (se pierde la parada) y Ter142Ter
    # (stop_retained, la parada sigue ahí; snpEff le da impacto LOW y se descarta antes).
    if value.endswith("Ter") and not value.replace("p.", "").startswith("Ter"):
        value = value[:-len("Ter")] + "Stop"

    try:
        if value.find("del") > 0 or value.find("ins") > 0:
            value = value.replace("p.", "")
            # Check if it is a deletion
            logger.debug("Processing deletion or insertion %s", value)
            if value.find("del") > 0:
                replace = "del"

            if value.find("ins") > 0:
                replace = value[value.find("ins"):]

            value = value.replace(replace, "")
            values = value.split("_")
            result = []
            for value in values:
                deletion = re.findall(r'([A-Za-z]{1})(\d+)', value)
                deletion = deletion[0]
                value = f"{amino_acids.get(deletion[0].capitalize(), deletion[0])}{deletion[1]}"
                result.append(value)
            
            return ["_".join(result)+replace]

        elif value.find("fs") > 0:
            value = value_c.replace("c.","")
            if value.find("del") > 0:
                # 240_247delGCCGGCCA add nt at the begining and remove letters after del nt240_247del
                value = f"nt{value[:value.find('del')]}del"
            elif value.find("ins") > 0:
                value = f"nt{value}"
            elif value.find("dup") > 0:
                value = f"nt{value}"
            return [value]
        elif value.find("?")>0 or value.find("ext")>0 or value.find("Stop")>0 \
                or value.replace("p.", "").startswith("Ter"):
            # Review with carla
            if value.find("extStop")>0:
                value = value.replace("extStop", "ext")
            value = value.replace("p.","")
            return [value]
        else:
            value = value.replace("p.","")
            parts = re.findall(r'(\d+)|([A-Za-z]{1}|\?)', value)
            if parts:
                previous = []
                after = []
                number = None
                for index, part in enumerate(parts):
                    if part[0]:
                        number = int(part[0])
                    if part[1]:
                        if number is None:
                            previous.append(part[1])
                        else:
                            after.append(part[1])

                result = []
                for index, part in enumerate(previous):
                    if index>=len(after):
                        result.append(f"{previous[index]}{number}")
                    else:
                        result.append(f"{previous[index]}{number}{after[index]}")
                    number+=1
                if len(result)>2:
                    result = [result[0], result[-1]]

                return result
            else:
                print("No match found", value)
                return value
    except Exception as e:
        traceback.print_exc()
        import sys
        sys.exit(1)
        return value


def read_data_from_file(filename):
    sheet_names = [
        'Extended_resistome',
        'Basic_resistome',
        'Cefidorocol_resistome',
        'Hypermutation'
    ]
    output = {}

    for sheet in sheet_names:
        df = pd.read_excel(filename, sheet_name=sheet).fillna('')
        df = df.rename(columns=lambda x: x.strip())
        data = {}
        for _, row in df.iterrows():
            locus = row['GENE_LOCUS']
            gene = row['GENE_NAME']
            polymorphisms = row['POLYMORPHISMS']
            if gene == "-":
                gene = ""
            # Split and clean polymorphisms
            polymorphisms = polymorphisms.rstrip('.').split(',')
            polymorphisms = [p.strip() for p in polymorphisms if p.strip()]
            cleaned_polymorphisms = [p.split(' (')[0].strip() for p in polymorphisms]
            data[locus] = {'gene': gene, 'polymorphisms': cleaned_polymorphisms}
        output[sheet] = data

    return output


def process_output(vcf_path, sample_name, output_path):
    import pysam
    import os
    import csv

    output_dir = os.path.join(output_path, "processed")
    os.makedirs(output_dir, exist_ok=True)
    csv_path = os.path.join(output_dir, f"{sample_name}_snippy.csv")
    if os.path.exists(csv_path):
        os.remove(csv_path)

    with open(csv_path, mode='w', newline='') as csv_file:
        csv_writer = csv.writer(csv_file, delimiter=";")
        # Puedes añadir aquí el filtro si quieres: ['locus', 'genes', ..., 'filter_name']
        csv_writer.writerow(['locus', 'genes', 'P.', 'changes', 'filtered_mutations', 'C.'])

        vcf_file = pysam.VariantFile(vcf_path)
        path = os.path.join(config.get("DATABASE_PATH"), "snippy", config.get("POLYMORPHISMS"))
        filter_dict = read_data_from_file(path)

        # Construir mapping: locus -> filtro
        locus_to_filter = {}
        for filter_name, loci in filter_dict.items():
            for locus in loci.keys():
                locus_to_filter[locus] = filter_name

        results = []
        for record in vcf_file:
            if 'ANN' in record.info:
                annotations = record.info['ANN']
                for annotation in annotations:
                    fields = annotation.split('|')
                    if len(fields) > 1 and fields[2] not in ('LOW', 'MODIFIER'):
                        locus = fields[3]
                        if locus in locus_to_filter:
                            filtro_actual = locus_to_filter[locus]
                            gene_name = filter_dict[filtro_actual][locus]['gene']
                            known_polymorphisms = filter_dict[filtro_actual][locus]['polymorphisms']
                            p = fields[10]
                            c = fields[9]
                            changes = translate_amino_acid(p, c)
                            filter_mutations = [m for m in changes if m not in known_polymorphisms]
                            row = [
                                locus,
                                gene_name,
                                p.replace("p.", ""),
                                ",".join(changes),
                                ",".join(filter_mutations),
                                c.replace("c.", "")
                                # Si quieres añadir el filtro, pon: , filtro_actual
                            ]
                            results.append(row)
                            csv_writer.writerow(row)

def combined_excel_files(samples, output_path, generate_full_hyperresistome=False):
    # Set paths and files
    output_dir = os.path.join(output_path, "processed")
    csv_output = os.path.join(output_path, "combined_snippy.xlsx")
    csv_output_full = os.path.join(output_path, "combined_snippy_full.xlsx")
    path = os.path.join(config.get("DATABASE_PATH"), "snippy", config.get("POLYMORPHISMS"))

    # Define tabs to filter by 
    filter = read_data_from_file(path)
    filter_names = ['Extended_resistome', 'Basic_resistome', 'Cefidorocol_resistome', 'Hypermutation']
    filters = {name: filter[name] for name in filter_names}

    columns_per_filter = {
        "Extended_resistome": ["locus", "genes", "changes", "filtered_mutations"],
        "Basic_resistome": ["locus", "genes", "changes", "filtered_mutations"],
        "Cefidorocol_resistome": ["locus", "genes", "filtered_mutations"],
        "Hypermutation": ["locus", "genes", "changes", "filtered_mutations"]
    }
    
    dataframes = {}
    for filter_name, loci in filters.items():
        columns = ["sample_name"] + [
            f"{locus}_{info['gene']}" for locus, info in loci.items()
        ]
        dataframes[filter_name] = pd.DataFrame(columns=columns).set_index("sample_name")
        dataframes[f"{filter_name}_clean"] = pd.DataFrame(columns=columns).set_index("sample_name")

    # Initialize dataframes with empty values
    for sample_name in samples:
        sample_name = sample_name.strip()
        csv_path = os.path.join(output_dir, f"{sample_name}_snippy.csv")
        if not os.path.exists(csv_path):
            logger.warning("The file %s does not exist", csv_path)
            continue
        df = pd.read_csv(csv_path, delimiter=";", na_values=["nan", "NaN"])
        df.replace("nan", pd.NA, inplace=True)
        df.replace("NaN", pd.NA, inplace=True)
        df = df.fillna('')
        

        for filter_name, loci in filters.items():
            columns = columns_per_filter[filter_name]
            for _, row in df.iterrows():
                locus = row['locus']
                gene = row['genes']
                changes = row.get('changes', '')
                filtered_mutations = row.get('filtered_mutations', '')
                
                colname = f"{locus}_{gene}"
                if locus in loci and colname in dataframes[filter_name].columns:
                    # cambios
                    prev = dataframes[filter_name].at[sample_name, colname] if sample_name in dataframes[filter_name].index else ''
                    # Quiero ordenar los cambios y el prev para que siempre salgan igual segun el numero primero de la lista
                    parts = [str(x) for x in [changes, prev] if not (pd.isna(x) or x in ['', 'nan', 'NaN'])]
                    # Is the parts that must be sorted
                    sorted_parts = sorted(parts, key=lambda x: [int(re.findall(r'\d+', part)[0]) for part in x.split(',') if re.findall(r'\d+', part)])
                    val = ",".join(sorted_parts)
                    
                    dataframes[filter_name].at[sample_name, colname] = val
                    # clean
                    prev_clean = dataframes[f"{filter_name}_clean"].at[sample_name, colname] if sample_name in dataframes[f"{filter_name}_clean"].index else ''
                    parts_clean = [str(x) for x in [filtered_mutations, prev_clean] if not (pd.isna(x) or x in ['', 'nan', 'NaN'])]
                    sorted_parts_clean = sorted(parts_clean, key=lambda x: [int(re.findall(r'\d+', part)[0]) for part in x.split(',') if re.findall(r'\d+', part)])
                    val_clean = ",".join(sorted_parts_clean)
                    dataframes[f"{filter_name}_clean"].at[sample_name, colname] = val_clean
                
    if os.path.exists(csv_output):
        os.remove(csv_output)
    
    with pd.ExcelWriter(csv_output, engine='openpyxl') as writer:
        dataframes['Extended_resistome'].to_excel(writer, sheet_name='Extended_resistome', index=True)
        dataframes['Extended_resistome_clean'].to_excel(writer, sheet_name='Extended_resistome_clean', index=True)
        dataframes['Basic_resistome'].to_excel(writer, sheet_name='Basic_resistome', index=True)
        dataframes['Basic_resistome_clean'].to_excel(writer, sheet_name='Basic_resistome_clean', index=True)
    logger.info("Saving the file %s", csv_output)  

    if generate_full_hyperresistome:
        if os.path.exists(csv_output_full):
            os.remove(csv_output_full)

        with pd.ExcelWriter(csv_output_full, engine='openpyxl') as writer:
            for name, df in dataframes.items():
                df.to_excel(writer, sheet_name=name, index=True)
        logger.info("Saving the file full hyperresistome %s", csv_output_full)  
        

def snippy_run(project_name, only_output=False,  config=config, extra_config={"force": False, "keep_output": True, "file": None, "add_full_hyperresistome": False}):
    '''
        this function is used to apply the Trimmomatic program to the fastq.gz files

        parameters:
            project_name (str): Name of the project<<3
            config_json (str): Path to the config file by default is trimmomatic_config.json

        results:
            Two files R1_001.fastq.gz and R2_001.fastq.gz written in
            PROJECTS_PATH/project_name/ANALYSIS_{project_name}/FASTQ_Trimmomatic
            filename format will be  sample_name_trim_R1.fastq.gz and sample_name_trim_R2.fastq.gz
    '''

    direct_file = None
    if extra_config.get("file") is not None:
        direct_file = extra_config.get("file")
        logger.debug("Direct file to process %s", direct_file)
    
    
    # Read command line arguments, sample list and config file  or direct file
    if not direct_file:
        samples = read_args(project_name, config)
    else:
        samples = [direct_file]

    logger.debug("Samples to process %s", samples)

    # Parametros de configuración de este script
    PROJECTS_PATH = config['PROJECTS_PATH']
    SNIPPY_PATH = config['SNIPPY_PATH']

    # Aqui puedes añadir opciones a trimomatic http://www.usadellab.org/cms/uploads/supplementary/Trimmomatic/TrimmomaticManual_V0.32.pdf
    SNIPPY_OPTIONS = config['SNIPPY_OPTIONS']
    SNIPPY_REFERENCE = os.path.join(config['DATABASE_PATH'], 'snippy', config['REFERENCE'])
    
    if not os.path.exists(SNIPPY_REFERENCE):
        logger.error("The reference file does not exist check snippy.json file")
        logger.error(f"This file does not exist:{SNIPPY_REFERENCE}")
        return False

    # Create project directory in case it is not created
    PROJECT_PATH = os.path.join(PROJECTS_PATH, project_name)
    os.makedirs(PROJECT_PATH, exist_ok=True)

    TRIMMOMATIC_FILES_PATH = os.path.join(PROJECT_PATH, f"ANALYSIS_{project_name}", "FASTQ_Trimmomatic")

    OUTPUT_PATH = os.path.join(PROJECT_PATH, f"ANALYSIS_{project_name}", "snippy_results")
    os.makedirs(OUTPUT_PATH, exist_ok=True)
    errors = StepErrors(os.path.join(PROJECT_PATH, f"ANALYSIS_{project_name}"), "snippy")

    # Hilos por muestra según -j (lo que traiga SNIPPY_OPTIONS tiene prioridad)
    SNIPPY_OPTIONS = with_option(SNIPPY_OPTIONS, "--cpus", threads_per_job(extra_config))
    SNIPPY_OPTIONS = with_option(SNIPPY_OPTIONS, "--ram", memory_per_job_gb(extra_config))

    def process(sample_name):
        # Limpiar por si hay espacios en blanco
        if direct_file:
            ORIGINAL_FILE = sample_name
            sample_name = os.path.basename(sample_name)
            sample_name = sample_name[0:-len(".fasta")]
        else:
            sample_name = sample_name.strip()
            logger.info("Processing %s", sample_name)

        # Definir los ficheros de entrada 1 y 2 
        input_r1_path = os.path.join(TRIMMOMATIC_FILES_PATH, f"{sample_name}_trim_R1.fastq")
        input_r2_path = os.path.join(TRIMMOMATIC_FILES_PATH, f"{sample_name}_trim_R2.fastq")
        execute = True
        if not os.path.exists(input_r1_path) or not os.path.exists(input_r2_path):
            logger.debug("You have to run first the trimmomatic process")
            if not os.path.exists(input_r1_path):
                execute = False
                logger.debug("This file does not exist: %s", input_r1_path)
            
            if not os.path.exists(input_r2_path):
                execute = False
                logger.debug("This file does not exist: %s", input_r2_path)
        
        if not execute:
            # Crear los paths de entrada y salida
            input_r1_path = os.path.join(PROJECT_PATH, f"FASTQ_{project_name}", f"{sample_name}_R1_001.fastq.gz")
            input_r2_path = os.path.join(PROJECT_PATH, f"FASTQ_{project_name}", f"{sample_name}_R2_001.fastq.gz")
            logger.debug("Files used: %s %s", input_r1_path, input_r2_path)
            if os.path.exists(input_r1_path) and os.path.exists(input_r2_path):
                execute = True
                logger.warning("Trimmed FASTQ not found for %s; running snippy on the raw FASTQ %s", sample_name, input_r1_path)
            else:
                input_r1_path = os.path.join(PROJECT_PATH, f"FASTQ_{project_name}", f"{sample_name}_R1_001.fastq")
                input_r2_path = os.path.join(PROJECT_PATH, f"FASTQ_{project_name}", f"{sample_name}_R2_001.fastq")
                logger.debug("Files used: %s %s", input_r1_path, input_r2_path)
                if os.path.exists(input_r1_path) and os.path.exists(input_r2_path):
                    execute = True
                    logger.warning("Trimmed FASTQ not found for %s; running snippy on the raw FASTQ %s", sample_name, input_r1_path)
                else:
                    logger.warning("Files used: %s %s", input_r1_path, input_r2_path)
                    execute = False

        if not execute:
            logger.error("No FASTQ found for %s (trimmed or raw); skipping snippy", sample_name)
            errors.add(sample_name, "FASTQ not found")
            return

        OUTPUT_RESULTS = os.path.join(OUTPUT_PATH, "output", sample_name)
        os.makedirs(OUTPUT_RESULTS, exist_ok=True)
        VCF_FILE = os.path.join(OUTPUT_RESULTS, f"snps.vcf")

        PROCESSED_RESULTS = os.path.join(OUTPUT_PATH, "processed")
        PROCESSED_FILE = os.path.join(PROCESSED_RESULTS, f"{sample_name}_snippy.csv")
        if only_output or (os.path.exists(PROCESSED_FILE) and not extra_config["force"]):
            if os.path.exists(VCF_FILE):
                result = True
            else:
                logger.warning(f"Output already generated using {sample_name}_snippy.csv")
                return
        else:
            # Ejecutar Trimmomatic
            command = [SNIPPY_PATH, "--outdir", OUTPUT_RESULTS, "--ref", SNIPPY_REFERENCE, "--R1", input_r1_path, "--R2", input_r2_path] + SNIPPY_OPTIONS
            result = execute_command(command)
            
        if result:
            logger.info("Snippy process for %s finished", sample_name)
            process_output(VCF_FILE, sample_name, OUTPUT_PATH)
        else:
            logger.error("Snippy failed on sample %s", sample_name)
            errors.add(sample_name, "snippy failed")
            # Con --force no debe quedar el resultado de una ejecución anterior: entraría en el Excel
            if os.path.exists(PROCESSED_FILE):
                os.remove(PROCESSED_FILE)
                logger.warning("Removed previous snippy result of %s: %s", sample_name, PROCESSED_FILE)

    sample_of = (lambda f: os.path.basename(f)[:-len(".fasta")]) if direct_file else (lambda s: s.strip())
    run_parallel(errors.wrap(process, sample_of), samples, extra_config.get("jobs", 1))
    errors.save()

    combined_excel_files(samples, OUTPUT_PATH, generate_full_hyperresistome=extra_config["add_full_hyperresistome"])

    if not extra_config["keep_output"]:
        os.system(f"rm -r {OUTPUT_PATH}/output")

if __name__ == "__main__":

    # Define the arguments that the program expects
    parser = argparse.ArgumentParser(description='Procesa algunos argumentos.')
    parser.add_argument('PROJECT_NAME', type=str, help='Nombre del projecto')
    parser.add_argument('--parse-output', action='store_true', help='Set the flag to not execute but only process output files')
    parser.add_argument('--json-config', type=str, help='Json file in the config directory', default=None)
    parser.add_argument('--force', action='store_true', help='Force the execution of the program')
    parser.add_argument('--keep-output', action='store_true', help='Force the execution of the program')
    parser.add_argument('--file', type=str, help='Direct file to process', default=None)
    parser.add_argument('--add-full-hyperresistome', action='store_true', help='Add the full hyperresistome to the output')
    args = parser.parse_args()
    PROJECT_NAME = args.PROJECT_NAME
    if args.json_config:
        config = init_configs(script_directory, args.json_config, required_keys=["SNIPPY_PATH", "SNIPPY_OPTIONS", "REFERENCE", "POLYMORPHISMS"])

    configure_logs(PROJECT_NAME, "snippy", config)
    logger = logging.getLogger(__name__)
    snippy_run(PROJECT_NAME, args.parse_output, config, extra_config={"force": args.force, "keep_output": args.keep_output, "file": args.file, "add_full_hyperresistome": args.add_full_hyperresistome})
