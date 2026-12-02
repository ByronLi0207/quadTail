"""Hold the BACH workload and relative request fixed while varying work precision."""
import csv
import os
from pathlib import Path
import tempfile

from mpmath import mp

from compare_external import run_bach
from make_references import HERE, erlang_survival, point_inputs, write_csv


def main():
    executable = os.environ.get("QUADTAIL_BACH")
    if not executable:
        print("BACH precision regression requires the optional executable.")
        return
    with (HERE / "cases.csv").open(newline="") as stream:
        point = next(r for r in csv.DictReader(stream)
                     if r["case"] == "near_equal_df2" and r["q"] == "1200")
    qt, weights, df = point_inputs(point)
    with mp.workdps(70):
        reference = erlang_survival(list(map(mp.mpf, weights)), df, mp.mpf(qt))
        values = []
        with tempfile.TemporaryDirectory(prefix="bach-precision-") as temp:
            for bits in (256, 512):
                row = run_bach(point, Path(executable).resolve(), Path(temp), weights, df, bits=bits)
                assert row["status"] == "returned", row
                error = abs(mp.mpf(row["raw_value"]) / reference - 1)
                values.append({
                    "q": qt, "working_bits": bits, "requested_relative_target": "1e-8",
                    "probability": row["raw_value"], "reported_absolute_error": row["reported_error"],
                    "reference_probability": mp.nstr(reference, 35),
                    "relative_error": mp.nstr(error, 18), "elapsed_ms": row["elapsed_ms"],
                })
        assert mp.mpf(values[0]["relative_error"]) > mp.mpf("1e5")
        assert mp.mpf(values[1]["relative_error"]) < mp.mpf("1e-8")
    write_csv(HERE / "bach_precision_regression.csv", values)
    print("BACH 256/512-bit precision regression passed at q=1200.")


if __name__ == "__main__":
    main()
