"""Vary sampled rays and BACH's requested relative exponent on fixed workloads."""
import csv
import os
from pathlib import Path
import subprocess
import tempfile
import time

from compare_external import BACH_BITS, BACH_TIMEOUT, HERE, base_row, encode, run_bach, run_gx2
from make_references import from_binary64, point_inputs, write_csv


RAY_BUDGETS = (256, 1024, 4096, 16384, 65536)
RAY_REPEATS = 16
SWEEP_SEED = 162081
BACH_PRECISIONS = (4, 8, 12)


def load_workloads():
    with (HERE / "sweep_workloads.csv").open(newline="") as f:
        requested = list(csv.DictReader(f))
    with (HERE / "references.csv").open(newline="") as f:
        lookup = {(r["case"], from_binary64(r["q_binary64"])): r for r in csv.DictReader(f)}
    rows = [lookup[r["case"], float(r["q"])] for r in requested]
    return [
        (row, point_inputs(row)[1], list(map(int, point_inputs(row)[2])))
        for row in rows
    ]


def bach_batch(jobs, executable, work, precision, bits=BACH_BITS):
    rows = [base_row(point, "bach_amortized") for point, _, _ in jobs]
    if executable is None:
        for row in rows:
            row["status"] = "executable_unavailable"
        return rows, None
    lines = []
    for point, weights, df in jobs:
        coefficients = [f"{w:.17g}" for w, d in zip(weights, df, strict=True) for _ in range(d)]
        q = from_binary64(point["q_binary64"])
        lines.append(" ".join([*coefficients, f"{q:.17g}"]))
    (work / "in.txt").write_text("\n".join(lines) + "\n", encoding="ascii")
    output = work / "out.tsv"
    output.unlink(missing_ok=True)
    start = time.perf_counter()
    status = None
    try:
        done = subprocess.run(
            [str(executable), "-i", "in.txt", "-o", "out.tsv", "-e", str(precision),
             "-c", "17", "-f", str(bits)],
            cwd=work, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
            timeout=len(jobs) * BACH_TIMEOUT, check=False,
        )
        if done.returncode != 0:
            status = "nonzero_exit"
        else:
            with output.open(newline="") as f:
                reported = list(csv.DictReader(f, delimiter="\t"))
            if len(reported) != len(jobs):
                status = "unexpected_output_rows"
            else:
                for row, observed in zip(rows, reported, strict=True):
                    encode(row, float(observed["p-value"]))
    except subprocess.TimeoutExpired:
        status = "timeout"
    except (OSError, ValueError, KeyError):
        status = "error"
    elapsed_ms = 1000 * (time.perf_counter() - start)
    if status is not None:
        for row in rows:
            row["status"] = status
    return rows, elapsed_ms


def evidence(row, method, budget, unit, target=None, seed=None, records=None, process_ms=None):
    return {
        "point_id": row["point_id"], "method": method, "budget": budget, "budget_unit": unit,
        "requested_relative_target": target, "seed": seed, "log_estimate": row["log_estimate"],
        "status": row["status"], "terms": None, "truncation_target_met": None,
        "elapsed_ms": process_ms / records if process_ms is not None else row["elapsed_ms"],
        "timed_calls": row["timed_calls"], "package_records_per_process": records,
        "whole_process_ms": process_ms,
    }


def main():
    jobs = load_workloads()
    rows = []
    for i, (point, weights, df) in enumerate(jobs):
        for j, budget in enumerate(RAY_BUDGETS):
            offset = (i * len(RAY_BUDGETS) + j) * RAY_REPEATS + SWEEP_SEED
            for seed in range(offset, offset + RAY_REPEATS):
                ray = run_gx2(point, "gx2_log_ray", weights, df, seed=seed, n_rays=budget)
                rows.append(evidence(ray, "gx2_log_ray", budget, "sampled_rays", seed=seed))
    binary = os.environ.get("QUADTAIL_BACH")
    executable = Path(binary).resolve() if binary else None
    with tempfile.TemporaryDirectory(prefix="bach-sweep-") as name:
        work = Path(name)
        for precision in BACH_PRECISIONS:
            for point, weights, df in jobs:
                solo = run_bach(point, executable, work, weights, df, precision=precision)
                rows.append(evidence(
                    solo, "bach_process", precision, "relative_target_exponent",
                    target=10.0**-precision, records=1, process_ms=solo["elapsed_ms"],
                ))
            batched, elapsed = bach_batch(jobs, executable, work, precision)
            for row in batched:
                row["timed_calls"] = int(elapsed is not None)
                rows.append(evidence(
                    row, "bach_amortized", precision, "relative_target_exponent",
                    target=10.0**-precision, records=len(jobs), process_ms=elapsed,
                ))
    seeds = [row["seed"] for row in rows if row["seed"] is not None]
    assert len(seeds) == len(set(seeds)) == len(jobs) * len(RAY_BUDGETS) * RAY_REPEATS
    write_csv(HERE / "sweep_external.csv", rows)


if __name__ == "__main__":
    main()
