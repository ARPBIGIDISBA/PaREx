"""Per-sample failures of each pipeline step, so the summary Excel can show them ("Error en:" column).

Each step keeps the samples it could not process (tool failure, exception, missing input) and, at the end of
the run, writes them to ANALYSIS_<project>/sample_errors/<step>.csv. Every run of a step rewrites its own file,
so a sample that succeeds on a rerun is no longer reported.
"""
import csv
import logging
import os
import threading

logger = logging.getLogger(__name__)

# Order of the steps in the "Error en:" column
STEP_ORDER = ["trimmomatic", "SPAdes", "resfinder", "mlst", "oprD", "PDC", "gene_absence", "piuAD", "snippy"]
ERRORS_DIR = "sample_errors"


def errors_dir(analysis_path):
    return os.path.join(analysis_path, ERRORS_DIR)


class StepErrors:
    def __init__(self, analysis_path, step):
        self.path = os.path.join(errors_dir(analysis_path), f"{step}.csv")
        self.step = step
        self.samples = {}
        self.lock = threading.Lock()

    def add(self, sample, reason):
        with self.lock:
            self.samples.setdefault(sample.strip(), reason)

    def wrap(self, func, sample_of=lambda item: str(item).strip()):
        """func for run_parallel that also records the sample when func raises (run_parallel logs it)."""
        def wrapped(item):
            try:
                return func(item)
            except Exception as e:
                self.add(sample_of(item), f"{type(e).__name__}: {e}")
                raise
        return wrapped

    def save(self):
        if not self.samples:
            if os.path.exists(self.path):
                os.remove(self.path)
            return
        os.makedirs(os.path.dirname(self.path), exist_ok=True)
        with open(self.path, "w", newline="") as f:
            writer = csv.writer(f, delimiter=";")
            writer.writerow(["sample_name", "reason"])
            for sample, reason in sorted(self.samples.items()):
                writer.writerow([sample, reason])
        logger.error("%s failed for %d sample(s): %s (see %s)", self.step, len(self.samples),
                     ", ".join(sorted(self.samples)), self.path)


def read_errors(analysis_path):
    """{sample: [steps in STEP_ORDER]} from the files written by StepErrors.save."""
    result = {}
    folder = errors_dir(analysis_path)
    if not os.path.isdir(folder):
        return result
    steps = [f[:-len(".csv")] for f in os.listdir(folder) if f.endswith(".csv")]
    steps.sort(key=lambda s: (STEP_ORDER.index(s) if s in STEP_ORDER else len(STEP_ORDER), s))
    for step in steps:
        with open(os.path.join(folder, f"{step}.csv"), newline="") as f:
            for row in csv.DictReader(f, delimiter=";"):
                result.setdefault(row["sample_name"], []).append(step)
    return result
