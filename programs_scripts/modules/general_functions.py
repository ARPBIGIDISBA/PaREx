'''
    Generic functions for the scripts
'''
import subprocess
import logging
import json
import os
import sys
import shutil
from concurrent.futures import ThreadPoolExecutor

logger = logging.getLogger(__name__)


def validate_config(config, required_keys, config_json):
    missing_keys = [key for key in required_keys if key not in config]
    if missing_keys:
        logger.error(f"Missing required config keys: {', '.join(missing_keys)}")
        logger.error(f"Check the config file: {config_json}")
        sys.exit(1)
    return True

def read_config(config_json, required_keys = []):
    # Check if the .json config file exists
    if not os.path.exists(config_json):
        # If not, look for the .json.sample file
        sample_path = f"{config_json}.sample"
        sample_path = sample_path.replace("configs/", "configs/samples/")
        if os.path.exists(sample_path):
            logger.warning(f"Config file '{config_json}' not found. Creating it from '{sample_path}'")
            try:
                shutil.copyfile(sample_path, config_json)
            except IOError as e:
                logger.error(f"Error creating config file from sample: {e}")
                sys.exit(1)
        else:
            logger.error(f"Neither config file '{config_json}' nor sample '{sample_path}' found.")
            sys.exit(1)
            
    with open(config_json, 'r') as file:
        config = json.load(file)
        validate_config(config, required_keys, config_json)
        return config

def check_project(project_path):
    if not os.path.exists(project_path):
        print("Project not found")
        print(f"Creating project root {project_path}")
        # Command line question if you are sure to continue
        print("Are you sure to continue? (y/n)")
        answer = input()
        if answer =="y":
            os.makedirs(project_path, exist_ok=True)
        else:
            print("Operation cancelled")
            sys.exit(1)
    if not os.path.exists(os.path.join(project_path, f"Logs")):
        os.makedirs(os.path.join(project_path, f"Logs"), exist_ok=True)

def read_args(project_name, config):
    ''' Función para leer los argumentos de la línea de comandos, el fichero de samples y la configuración del json
        arguments:
            project_name (str): Nombre del proyecto, carpeta con el mismo nombre en el PROJECTS_PATH definido en geneal.json
            fichero con el listado de samples y carpeta ANALYSIS_{project_name} en el PROJECTS_PATH con los fasta.gz de las muestras
            config (dict): Diccionario con los valores de configuración del json mezcla de general.json y bowtie.json

    '''

    # Create project directory in case it is not created
    project_path = os.path.join(config["PROJECTS_PATH"], project_name)
    os.makedirs(project_path, exist_ok=True)

    sample_file = os.path.join(project_path, f"SAMPLES_LIST_{project_name}")
    if os.path.exists(sample_file):
        with open(sample_file, 'r') as file:
            samples = file.readlines()

        return samples
    else:
        logger.error("Problem reading the sample list file ")
        logger.error(f"Not found {sample_file}")
        logger.error("Check the correct spelling of the project name")
        sys.exit(1)

    
def threads_per_job(extra_config):
    """CPU threads for each sample when `jobs` samples run at once: the --threads budget
    (default: every CPU) split between the jobs, at least 1."""
    total = extra_config.get("threads") or os.cpu_count() or 1
    return max(1, int(total) // max(1, int(extra_config.get("jobs", 1) or 1)))


def memory_per_job_gb(extra_config, fraction=0.85, minimum=4):
    """RAM limit in GB for each sample (SPAdes -m): `fraction` of the machine RAM split between the jobs."""
    try:
        with open("/proc/meminfo") as f:
            total_kb = next(int(l.split()[1]) for l in f if l.startswith("MemTotal:"))
    except (OSError, StopIteration, ValueError):
        return None
    jobs = max(1, int(extra_config.get("jobs", 1) or 1))
    return max(minimum, int(total_kb / 1024 / 1024 * fraction) // jobs)


def with_option(options, flag, value, *aliases):
    """Return options + [flag, value] unless the user already set flag (or an alias) in the config."""
    if any(o in options for o in (flag,) + aliases) or value is None:
        return list(options)
    return list(options) + [flag, str(value)]


def run_parallel(func, items, jobs=1):
    """Apply func to each item and return the results in input order.

    jobs > 1 runs the items in a thread pool: the heavy work of every step is an external
    process (BLAST, resfinder, mlst...), so threads are enough and share the caller's state.
    An item whose func raises is logged and gives None, so one bad sample does not stop the rest.
    """
    items = list(items)
    jobs = max(1, int(jobs or 1))

    def safe(item):
        try:
            return func(item)
        except Exception:
            logger.exception("Failed processing %s", str(item).strip())
            return None

    if jobs == 1 or len(items) < 2:
        return [safe(item) for item in items]
    logger.info("Processing %d samples with %d parallel jobs", len(items), jobs)
    with ThreadPoolExecutor(max_workers=jobs) as executor:
        return list(executor.map(safe, items))


# Execute a command and log the output
def execute_command(command, cwd=None):
    """Run command (list, no shell), stream its stdout+stderr to the debug log and return True on exit code 0.

    stderr is merged into stdout so a chatty tool cannot fill an unread pipe and block.
    """
    try:
        logger.debug("Executing command line: %s", ' '.join(command))
        with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              universal_newlines=True, cwd=cwd) as process:
            for line in process.stdout:
                logger.debug(line.rstrip())
            return_code = process.wait()
        if return_code != 0:
            logger.warning("Command %s exited with code %s", command[0], return_code)
        return return_code == 0
    except Exception as e:
        logger.error("Error executing command: %s", e)
        return False


def init_configs(script_directory, config_json=None, required_keys=[]):
    '''
        This function is used to initialize the config files
        parameters:
            script_directory (str): path to the directory where the script is
            config_json (str): path to the config file
        results:
            config (dict): dictionary with the config values of the specific json plus 
            the general values of the general.json file
    '''
    general_config = os.path.join(script_directory, os.path.join("configs","general.json"))
    config_general = read_config(general_config, ["PROJECTS_PATH", "DATABASE_PATH"])
    if config_json:
        default_config_json = os.path.join(script_directory, os.path.join("configs", config_json))
        config = read_config(default_config_json, required_keys=required_keys)
    else:
        config = {}
    config["PROJECTS_PATH"] = config_general["PROJECTS_PATH"]
    config["DATABASE_PATH"] = config_general["DATABASE_PATH"]
    return config


def configure_logs(project_name, script_name, config, log_mode="w", log_level="INFO"):
    log_levels = {
        "INFO": logging.INFO,
        "DEBUG": logging.DEBUG,
        "WARNING": logging.WARNING,
        "ERROR": logging.ERROR,
        "CRITICAL": logging.CRITICAL
    }
    level = log_levels.get(log_level.upper(), logging.INFO)
    log_path = os.path.join(config["PROJECTS_PATH"], project_name, "Logs")
    os.makedirs(log_path, exist_ok=True)
    log_file = os.path.join(log_path, f'{project_name}_{script_name}.log')

    logging.basicConfig(
        level=level,
        format='%(asctime)s-%(levelname)s- %(message)s - %(filename)s:%(lineno)d',
        datefmt='%H:%M:%S',
        handlers=[
            logging.FileHandler(log_file, mode=log_mode),
            logging.StreamHandler()
        ]
    )
    logger.info(f"Log file created: {log_file}")


def get_spades_file(sample_name, direct_file=False, SPADES_FILES_PATH=""):
    """ This function is used to get the SPAdes file for a sample
    return SPADES_FILE, sample_name, execute
    1. If direct_file is True, the sample_name is the path to the file
    2. If direct_file is False, the sample_name is the name of the sample
       and the SPADES file is in the SPADES_FILES_PATH with the name
       {sample_name}.SPAdes.denovoassembly.fasta    
    3. The function returns the SPADES_FILE path, the sample_name and
         a boolean execute indicating if the file exists

    """
    if direct_file:
        SPADES_FILE = sample_name
        sample_name = os.path.basename(sample_name)
        sample_name = sample_name[0:-len(".fasta")]
    else:
        sample_name = sample_name.strip()
        logger.debug("Processing sample %s", sample_name)
        SPADES_FILE = os.path.join(SPADES_FILES_PATH, f"{sample_name}.SPAdes.denovoassembly.fasta")

    logger.debug("Using SPAdes file: %s", SPADES_FILE)
    execute = True
    if not os.path.exists(SPADES_FILE):
        execute = False
        logger.error("You have to run first the SPades process or use a difect file --file path_to_file")
        logger.error("This file does not exist: %s", SPADES_FILE)

    return SPADES_FILE, sample_name, execute