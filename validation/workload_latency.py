"""Measure the same three queries in fresh processes and loaded runtimes."""
import os
from pathlib import Path
import math
import statistics
import subprocess
import sys
import tempfile
import time

import gx2
import numpy as np

from compare_external import RAYS
from make_references import HERE, from_binary64, write_csv
from sweep_external import bach_batch, load_workloads


COLD_PROCESSES = 3
WARM_REPETITIONS = 11
R_METHODS = ("joint", "mass", "ratio", "ratio_tight", "farebrother", "compquadform_davies")
PYTHON_METHODS = ("gx2_ruben", "gx2_sampled_4096", "gx2_native_route")


def sample_workload(method, jobs):
    values = []
    for i, (point, weights, df) in enumerate(jobs):
        q = from_binary64(point["q_binary64"])
        params = (q, weights, df, [0] * len(weights), 0, 0)
        if method == "gx2_ruben":
            value = gx2.cdf(*params, side="upper", method="ruben", n_ruben=1000)
        else:
            value = gx2.cdf(*params, side="upper", method="ray", precision="log",
                            force_mc=method == "gx2_sampled_4096", n_rays=RAYS,
                            rng=np.random.default_rng(321500 + i))
        values.append(float(np.asarray(value).reshape(-1)[0]))
    return np.array(values)


def number_of_hits(log_values, jobs):
    with np.errstate(over="ignore", invalid="ignore"):
        reference = np.array([float(row["log_reference"]) for row, _, _ in jobs])
        errors = abs(np.expm1(np.asarray(log_values, dtype=float) - reference))
    return int(np.count_nonzero(errors <= 1e-8))


def python_child(method, repetitions):
    jobs = load_workloads()
    first = sample_workload(method, jobs)
    times = []
    for _ in range(repetitions):
        start = time.perf_counter()
        value = sample_workload(method, jobs)
        times.append(1000 * (time.perf_counter() - start))
        assert np.array_equal(first, value, equal_nan=True)
    def log_estimate(x):
        if x < 0 and method != "gx2_ruben":
            return x * math.log(10)
        if 0 < x <= 1:
            return math.log(x)
        return math.nan

    hits = number_of_hits(list(map(log_estimate, first)), jobs)
    print(statistics.median(times) if times else 0, hits, repetitions)


def timed_process(argv):
    started = time.perf_counter()
    done = subprocess.run(argv, capture_output=True, text=True, check=True, timeout=90)
    elapsed = (time.perf_counter() - started) * 1000
    warmed, hits, repeats = done.stdout.split()
    return elapsed, float(warmed), int(hits), int(repeats)


def record(method, scope, elapsed, repetitions, jobs, hits):
    return {
        "method": method, "timing_scope": scope, "queries_per_workload": len(jobs),
        "workload_repetitions": repetitions, "median_workload_elapsed_ms": elapsed,
        "median_ms_per_query": elapsed / len(jobs),
        "queries_with_observed_relative_error_at_most_1e-8": hits,
    }


def main():
    jobs = load_workloads()
    rows = []
    for method in (*R_METHODS, *PYTHON_METHODS):
        if method in R_METHODS:
            prefix = ["Rscript", "--vanilla", "validation/workload_latency.R", method]
        else:
            prefix = [sys.executable, __file__, "--child", method]
        cold = [timed_process([*prefix, "0"]) for _ in range(COLD_PROCESSES)]
        _, warm, hits, repeats = timed_process([*prefix, str(WARM_REPETITIONS)])
        assert all(row[2] == hits for row in cold), method
        rows += [
            record(method, "fresh_process", statistics.median(r[0] for r in cold),
                   COLD_PROCESSES, jobs, hits),
            record(method, "warmed_in_process", warm, repeats, jobs, hits),
        ]
    executable = os.environ.get("QUADTAIL_BACH")
    if executable:
        with tempfile.TemporaryDirectory(prefix="bach-latency-") as path:
            for bits in (256, 512):
                timed = [
                    bach_batch(jobs, Path(executable).resolve(), Path(path), 8, bits=bits)
                    for _ in range(COLD_PROCESSES)
                ]
                hits = [number_of_hits([row["log_estimate"] for row in group], jobs)
                        for group, _ in timed]
                assert len(set(hits)) == 1, bits
                rows.append(record(f"bach_f{bits}", "fresh_process",
                                   statistics.median(t[1] for t in timed), COLD_PROCESSES,
                                   jobs, hits[0]))
    write_csv(HERE / "workload_latency.csv", rows)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--child":
        python_child(sys.argv[2], int(sys.argv[3]))
    else:
        main()
