'''
    Generic functions for the scripts
'''
import subprocess
import logging
import json
import os
import sys
import shutil
import signal
import threading
import time
from contextlib import contextmanager, nullcontext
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
    total_gb = total_kb / 1024 / 1024 * fraction
    if extra_config.get("step_cpus") and extra_config.get("cpus"):
        # Shared CPU pool: RAM in proportion to the CPUs each sample holds, so steps running at once fit
        return max(minimum, int(total_gb * extra_config["step_cpus"] / extra_config["cpus"]))
    jobs = max(1, int(extra_config.get("jobs", 1) or 1))
    return max(minimum, int(total_gb) // jobs)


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
    # Inside run_step: every sample takes its step's CPUs from the shared pool, so steps running
    # at once never use more than the -j budget, and the worker threads log with the step name
    step, cpus = getattr(_local, "step", None), getattr(_local, "cpus", None)

    def safe(item):
        if _stopping.is_set():
            return None
        _local.step, _local.cpus = step, cpus
        try:
            with _pool.take(cpus) if (_pool and cpus) else nullcontext():
                return func(item)
        except Exception:
            logger.exception("Failed processing %s", str(item).strip())
            return None

    if jobs == 1 or len(items) < 2:
        return [safe(item) for item in items]
    logger.info("Processing %d samples with %d parallel jobs", len(items), jobs)
    with ThreadPoolExecutor(max_workers=jobs) as executor:
        return list(executor.map(safe, items))


# ------------------------- shared CPU pool (-j) -------------------------
# CPUs each sample of a step uses; any other step uses 1
STEP_CPUS = {"trimmomatic": 4, "SPAdes": 8, "snippy": 4, "ariba": 4}

_local = threading.local()
_pool = None


class CpuPool:
    """CPU tokens shared by every step running at once: a sample waits until its CPUs are free."""

    def __init__(self, total):
        self.total = max(1, int(total))
        self.free = self.total
        self.cond = threading.Condition()

    @contextmanager
    def take(self, n):
        n = min(max(1, int(n)), self.total)
        with self.cond:
            self.cond.wait_for(lambda: self.free >= n)
            self.free -= n
        try:
            yield
        finally:
            with self.cond:
                self.free += n
                self.cond.notify_all()


def init_cpu_pool(total):
    """Create the pool for this run (parex.py -j). Without it run_parallel only uses `jobs`."""
    global _pool
    _pool = CpuPool(total)
    return _pool


def cpu_budget(extra_config):
    return max(1, int(extra_config.get("cpus") or os.cpu_count() or 1))


def step_config(extra_config, step):
    """Copy of extra_config for one step: each sample gets STEP_CPUS[step] CPUs and the step runs
    as many samples at once as fit in the -j budget (jobs * threads_per_job == CPUs used)."""
    budget = cpu_budget(extra_config)
    cost = min(STEP_CPUS.get(step, 1), budget)
    jobs = max(1, budget // cost)
    return dict(extra_config, cpus=budget, step=step, step_cpus=cost, jobs=jobs, threads=jobs * cost)


def run_step(step, func, project_name, extra_config):
    """Run one pipeline step (func(project_name, extra_config=...)) with its CPUs and log prefix."""
    cfg = step_config(extra_config, step)
    previous = getattr(_local, "step", None), getattr(_local, "cpus", None)
    _local.step, _local.cpus = step, cfg["step_cpus"]
    try:
        return func(project_name, extra_config=cfg)
    finally:
        _local.step, _local.cpus = previous


def run_phases(phases, project_name, extra_config, serial=False):
    """Run phases one after another; the steps of a phase at the same time (they do not depend on
    each other) sharing the CPU pool. serial=True keeps the old order, one step after another.
    A step that raises does not stop the rest of its phase; the first error is raised at its end."""
    for phase in phases:
        if serial or len(phase) == 1:
            for step, func in phase:
                run_step(step, func, project_name, extra_config)
            continue
        logger.info("Running at the same time: %s", ", ".join(step for step, _ in phase))
        with ThreadPoolExecutor(max_workers=len(phase)) as executor:
            futures = [executor.submit(run_step, step, func, project_name, extra_config) for step, func in phase]
        errors = [f.exception() for f in futures if f.exception() is not None]
        if errors:
            raise errors[0]


class StepLogFilter(logging.Filter):
    """Adds %(step_tag)s ("[SPAdes] ") to the records logged while a step runs."""

    def filter(self, record):
        step = getattr(_local, "step", None)
        record.step_tag = f"[{step}] " if step else ""
        return True


# Execute a command and log the output
# Commands started with new_session=True: Ctrl+C does not reach them, so stop_sessions() ends them
_sessions = set()
_sessions_lock = threading.Lock()
# Set on Ctrl+C: run_parallel skips the samples still queued and no new command starts
_stopping = threading.Event()


def stop_sessions(signum=signal.SIGTERM):
    """Send signum to every command running in its own session (and to its children)."""
    with _sessions_lock:
        processes = list(_sessions)
    for process in processes:
        try:
            os.killpg(process.pid, signum)
        except (ProcessLookupError, PermissionError):
            pass
    return len(processes)


def stop_sessions_on_interrupt():
    """Ctrl+C (or kill) also stops the detached commands, then interrupts parex as usual."""
    def handler(signum, frame):
        _stopping.set()
        if stop_sessions():
            logger.warning("Interrupted: stopping the running ARIBA processes")
            # ARIBA's worker processes may survive SIGTERM and keep the output pipe open
            for _ in range(30):
                if not _sessions:
                    break
                time.sleep(0.1)
            stop_sessions(signal.SIGKILL)
        if signum == signal.SIGINT:
            raise KeyboardInterrupt
        sys.exit(128 + signum)
    signal.signal(signal.SIGINT, handler)
    signal.signal(signal.SIGTERM, handler)


def execute_command(command, cwd=None, new_session=False):
    """Run command (list, no shell), stream its stdout+stderr to the debug log and return True on exit code 0.

    stderr is merged into stdout so a chatty tool cannot fill an unread pipe and block.
    new_session=True detaches the command from the terminal, so terminal signals (e.g. SIGWINCH when the
    window is resized) do not reach it: ARIBA stops on any signal it receives.
    """
    if _stopping.is_set():
        return False
    try:
        logger.debug("Executing command line: %s", ' '.join(command))
        with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              universal_newlines=True, cwd=cwd, start_new_session=new_session) as process:
            if new_session:
                with _sessions_lock:
                    _sessions.add(process)
            try:
                for line in process.stdout:
                    logger.debug(line.rstrip())
                return_code = process.wait()
            finally:
                if new_session:
                    with _sessions_lock:
                        _sessions.discard(process)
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