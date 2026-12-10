"""Compare pinned Python gx2 and the separately compiled BACH executable."""
import csv
import math
import os
import platform
import signal
import statistics
import subprocess
import tempfile
import time
import warnings
from importlib.metadata import version
from pathlib import Path

import gx2
import numpy as np

from make_references import from_binary64, point_inputs, write_csv

HERE = Path(__file__).resolve().parent
BACH_COMMIT = "13f3643008d5f3ac3f3f570eba408d2db9e7469c"
RAYS = 4096
SEED_BASE = 58013
SEEDS_PER_POINT = 8
BACH_TIMEOUT = 5
AUTO_RAY_TIMEOUT = 8
BACH_BITS = 512


def array_scalar(value):
    return None if value is None else float(np.asarray(value).reshape(-1)[0])


def base_row(point, method):
    return {
        "point_id": point["point_id"], "method": method, "log_estimate": None,
        "log_lower": None, "log_upper": None, "log_remainder_bound": None,
        "log_relative_bound": None, "terms": None,
        "log_guard_lower": None, "log_guard_upper": None, "roundoff_guard": None,
        "precision_limited": None, "roundoff_certified": None,
        "q_used_binary64": None, "weights_used_binary64": None,
        "df_used_binary64": None, "rel_tol_used_binary64": None,
        "tolerance_met": None, "status": "not_run", "elapsed_ms": None, "timed_calls": None,
        "raw_value": None, "raw_encoding": None, "fault": None, "reported_error": None,
        "integration_terms": None, "requested_abs_tol": None,
        "diagnostics": "", "settings": "",
    }


def encode(row, value, mixed_log10=False):
    if value is None or not math.isfinite(value):
        row.update(raw_value=value, raw_encoding="missing", status="non_finite")
    elif mixed_log10 and value < 0:
        row.update(raw_value=value, raw_encoding="log10", status="returned_log10",
                   log_estimate=value * math.log(10))
    elif 0 < value <= 1:
        row.update(raw_value=value, raw_encoding="probability", status="returned",
                   log_estimate=math.log(value))
    elif value == 0:
        row.update(raw_value=value, raw_encoding="probability", status="returned_zero",
                   log_estimate=float("-inf"))
    else:
        row.update(raw_value=value, raw_encoding="invalid_probability", status="invalid")


def alarm(_signum, _frame):
    raise TimeoutError


def run_gx2(point, method, weights, df, seed=None, n_rays=RAYS):
    row = base_row(point, method)
    ruben = method == "gx2_ruben"
    if not ruben and any(d != int(d) for d in df):
        row["status"] = "unsupported_fractional_df"
        return row
    dim = int(sum(df))
    auto = method == "gx2_log_ray_auto"
    force_mc = seed is not None and dim <= 4
    qt = from_binary64(point["q_binary64"])
    if ruben:
        row["settings"] = "method=ruben; n_ruben=1000; internal absolute mass tolerance"
    elif auto:
        row["settings"] = (
            "method=ray; precision=log; strategy=native deterministic; "
            f"default quadrature tolerances; time cap={AUTO_RAY_TIMEOUT}s"
        )
    else:
        row["settings"] = (
            f"method=ray; precision=log; strategy=sampled; force_mc={force_mc}; "
            f"n_rays={n_rays}"
        )

    def call():
        params = (qt, weights, df, [0] * len(weights), 0, 0)
        if ruben:
            return gx2.cdf(*params, side="upper", method="ruben",
                           full_output=True, n_ruben=1000)
        if auto:
            return gx2.cdf(*params, side="upper", method="ray", full_output=True,
                           precision="log")
        return gx2.cdf(*params, side="upper", method="ray", full_output=True,
                       precision="log", n_rays=n_rays,
                       rng=np.random.default_rng(seed), force_mc=force_mc)

    attempts = 3 if ruben else 1
    timing = []
    value = error = None
    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("always")
        for _ in range(attempts):
            start = time.perf_counter()
            if auto:
                signal.setitimer(signal.ITIMER_REAL, AUTO_RAY_TIMEOUT)
            try:
                raw_value, raw_error, _ = call()
                value = array_scalar(raw_value)
                error = array_scalar(raw_error)
            except Exception as failure:
                row["status"] = "timeout" if isinstance(failure, TimeoutError) else "error"
                row["diagnostics"] = type(failure).__name__
                break
            finally:
                if auto:
                    signal.setitimer(signal.ITIMER_REAL, 0)
                timing.append(1000 * (time.perf_counter() - start))
    if row["status"] == "not_run":
        encode(row, value, mixed_log10=not ruben)
    row["elapsed_ms"] = statistics.median(timing)
    row["timed_calls"] = len(timing)
    row["reported_error"] = error
    notes = list(dict.fromkeys(str(w.message).replace("\n", " ") for w in captured))
    row["diagnostics"] = " | ".join(filter(None, [row["diagnostics"], *notes]))
    return row


def point_seeds(point, point_index):
    start = SEED_BASE + (point_index + 1) * SEEDS_PER_POINT
    seeds = list(range(start, start + SEEDS_PER_POINT))
    if point["case"] == "near_equal_df2" and point["q"] == "600":
        # Preserve the pilot's scalar seed at this point for direct comparison.
        seeds[0] = SEED_BASE
    return seeds


def sampled_ray(point, weights, df, seeds):
    method = "gx2_log_ray"
    if any(d != int(d) for d in df):
        row = base_row(point, method)
        row["status"] = "unsupported_fractional_df"
        return row, []
    trials = [run_gx2(point, method, weights, df, seed) for seed in seeds]
    # Fix the representative estimate before seeing the accuracy. The timed
    # median uses all independent draws and the replicate table preserves them.
    row = trials[0].copy()
    row["elapsed_ms"] = statistics.median(t["elapsed_ms"] for t in trials)
    row["timed_calls"] = len(trials)
    row["settings"] += f"; representative seed={seeds[0]}; seeds={len(seeds)}"
    fields = ("point_id", "log_estimate", "status", "elapsed_ms", "raw_value",
              "raw_encoding", "reported_error", "diagnostics")
    evidence = [
        {**{key: trial[key] for key in fields}, "seed": seed, "n_rays": RAYS}
        for trial, seed in zip(trials, seeds, strict=True)
    ]
    return row, evidence


def run_bach(point, executable, work, weights, df, precision=8, bits=BACH_BITS):
    row = base_row(point, "bach" if bits == BACH_BITS else f"bach_f{bits}")
    if any(d != int(d) for d in df):
        row["status"] = "unsupported_fractional_df"
        return row
    if executable is None:
        row["status"] = "executable_unavailable"
        return row
    terms = [f"{w:.17g}" for w, d in zip(weights, df, strict=True) for _ in range(int(d))]
    infile, outfile = work / "in.txt", work / "out.tsv"
    q = from_binary64(point["q_binary64"])
    infile.write_text(" ".join([*terms, f"{q:.17g}"]) + "\n", encoding="ascii")
    outfile.unlink(missing_ok=True)
    row["settings"] = f"batch mode; -e {precision} -c 17 -f {bits}; time cap={BACH_TIMEOUT}s"
    start = time.perf_counter()
    try:
        proc = subprocess.run(
            [str(executable), "-i", "in.txt", "-o", "out.tsv", "-e", str(precision),
             "-c", "17", "-f", str(bits)],
            cwd=work, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True,
            check=False, timeout=BACH_TIMEOUT
        )
        row["fault"] = proc.returncode
        row["diagnostics"] = proc.stderr.strip().replace("\n", " | ")
        if proc.returncode != 0:
            row["status"] = "nonzero_exit"
        else:
            with outfile.open(newline="") as f:
                result = list(csv.DictReader(f, delimiter="\t"))
            if len(result) != 1:
                row["status"] = "unexpected_output_rows"
            else:
                encode(row, float(result[0]["p-value"]))
                row["reported_error"] = float(result[0]["error-bound"])
    except subprocess.TimeoutExpired:
        row["status"] = "timeout"
    except (OSError, ValueError, KeyError) as failure:
        row["status"] = "error"
        row["diagnostics"] = type(failure).__name__
    row["elapsed_ms"] = 1000 * (time.perf_counter() - start)
    row["timed_calls"] = 1
    return row


def main():
    signal.signal(signal.SIGALRM, alarm)
    bach_path = os.environ.get("QUADTAIL_BACH")
    executable = Path(bach_path).resolve() if bach_path else None
    if executable is not None and not os.access(executable, os.X_OK):
        raise FileNotFoundError("QUADTAIL_BACH does not name an executable")
    with (HERE / "cases.csv").open(newline="") as f:
        points = list(csv.DictReader(f))
    rows, ray_trials = [], []
    with tempfile.TemporaryDirectory(prefix="bach-") as name:
        work = Path(name)
        for i, point in enumerate(points):
            _, weights, df = point_inputs(point)
            rows.append(run_gx2(point, "gx2_ruben", weights, df))
            ray, trials = sampled_ray(point, weights, df, point_seeds(point, i))
            rows.append(ray)
            ray_trials.extend(trials)
            # The upstream ray method is deterministic through dimension four;
            # above that range the fixed-budget sampled row is the native route.
            if sum(df) <= 4:
                rows.append(run_gx2(point, "gx2_log_ray_auto", weights, df))
            rows.append(run_bach(point, executable, work, weights, df, bits=256))
            rows.append(run_bach(point, executable, work, weights, df))
    assert len({trial["seed"] for trial in ray_trials}) == len(ray_trials)
    write_csv(HERE / "external_results.csv", rows)
    write_csv(HERE / "ray_replicates_raw.csv", ray_trials)
    versions = [f"Python={platform.python_version()}"]
    packages = ("gx2", "mpmath", "numpy", "python-flint", "scipy")
    versions += [f"{pkg}={version(pkg)}" for pkg in packages]
    versions.append(f"BACH={BACH_COMMIT if executable is not None else 'unavailable'}")
    work = Path(os.environ.get("QUADTAIL_WORK", HERE.parent / ".work"))
    work.mkdir(parents=True, exist_ok=True)
    (work / "environment-python.txt").write_text("\n".join(versions) + "\n", encoding="ascii")


if __name__ == "__main__":
    main()
