"""-j como bolsa de CPUs: pasos independientes a la vez sin pasar del presupuesto, fases en orden, --serial."""
import logging
import threading
import time

import pytest

from modules import general_functions as gf
from modules.general_functions import (StepLogFilter, memory_per_job_gb, run_parallel, run_phases, run_step,
                                       step_config, threads_per_job)


@pytest.fixture
def pool():
    previous = gf._pool
    yield gf.init_cpu_pool
    gf._pool = previous


def test_step_config_splits_the_budget():
    spades = step_config({"cpus": 24}, "SPAdes")
    assert (spades["jobs"], spades["step_cpus"], threads_per_job(spades)) == (3, 8, 8)
    snippy = step_config({"cpus": 24}, "snippy")
    assert (snippy["jobs"], threads_per_job(snippy)) == (6, 4)
    assert step_config({"cpus": 24}, "mlst")["jobs"] == 24
    small = step_config({"cpus": 3}, "SPAdes")  # fewer CPUs than the step wants
    assert (small["jobs"], threads_per_job(small)) == (1, 3)


def test_step_config_does_not_touch_the_caller_config():
    base = {"cpus": 8, "jobs": 1, "nucleotide": True}
    cfg = step_config(base, "PDC")
    cfg["nucleotide"] = False
    assert base == {"cpus": 8, "jobs": 1, "nucleotide": True}


def test_memory_follows_the_cpus_held():
    whole = memory_per_job_gb({}, minimum=0)
    if whole is None:
        pytest.skip("no /proc/meminfo")
    spades = memory_per_job_gb(step_config({"cpus": 24}, "SPAdes"), minimum=0)
    assert abs(spades - whole * 8 / 24) <= 1


def test_concurrent_steps_never_exceed_the_budget(pool):
    pool(10)
    used, peak, lock = [0], [0], threading.Lock()

    def make_step(cpus):
        def sample(item):
            with lock:
                used[0] += cpus
                peak[0] = max(peak[0], used[0])
            time.sleep(0.02)
            with lock:
                used[0] -= cpus
        def step(project, extra_config):
            run_parallel(sample, range(6), extra_config["jobs"])
        return step

    run_phases([[("SPAdes", make_step(8)), ("snippy", make_step(4)), ("mlst", make_step(1))]], "P", {"cpus": 10})
    assert 0 < peak[0] <= 10


def test_steps_of_a_phase_run_at_the_same_time_and_phases_in_order(pool):
    pool(8)
    barrier = threading.Barrier(2, timeout=5)
    order = []

    def waits(name):
        def step(project, extra_config):
            barrier.wait()  # only passes if both steps of the phase are running at once
            order.append(name)
        return step

    run_phases([[("SPAdes", waits("a")), ("snippy", waits("b"))],
                [("generate_excel", lambda p, extra_config: order.append("excel"))]], "P", {"cpus": 8})
    assert sorted(order[:2]) == ["a", "b"] and order[2] == "excel"


def test_serial_keeps_the_order(pool):
    pool(8)
    order = []
    step = lambda name: (lambda p, extra_config: order.append(name))
    run_phases([[("SPAdes", step("SPAdes")), ("snippy", step("snippy"))], [("mlst", step("mlst"))]],
               "P", {"cpus": 8}, serial=True)
    assert order == ["SPAdes", "snippy", "mlst"]


def test_a_failing_step_lets_its_phase_finish_then_stops(pool):
    pool(4)
    done = []

    def boom(p, extra_config):
        raise RuntimeError("boom")

    with pytest.raises(RuntimeError):
        run_phases([[("SPAdes", boom), ("snippy", lambda p, extra_config: done.append("snippy"))],
                    [("mlst", lambda p, extra_config: done.append("mlst"))]], "P", {"cpus": 4})
    assert done == ["snippy"]


def test_log_lines_carry_the_step_name(pool, caplog):
    pool(4)
    log = logging.getLogger("step_test")
    caplog.handler.addFilter(StepLogFilter())

    def step(project, extra_config):
        log.warning("in step")
        run_parallel(lambda item: log.warning("sample %s", item), ["S1", "S2"], 2)

    with caplog.at_level(logging.INFO):
        run_step("snippy", step, "P", {"cpus": 4})
        log.warning("outside")
    tags = {r.getMessage(): r.step_tag for r in caplog.records if r.name == "step_test"}
    assert tags == {"in step": "[snippy] ", "sample S1": "[snippy] ", "sample S2": "[snippy] ", "outside": ""}


def test_parex_shares_the_pool_with_the_steps():
    """parex.py and the *_run.py must import the same general_functions module, or the pool is not shared."""
    import parex
    import snippy_run
    assert parex.run_step.__module__ == "modules.general_functions"
    assert snippy_run.run_parallel is gf.run_parallel
