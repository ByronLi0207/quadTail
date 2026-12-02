"""Compare the exact binary64 endpoints against the 35-digit log reference."""

import csv
from collections import Counter
from pathlib import Path

from mpmath import mp


HERE = Path(__file__).resolve().parent
METHODS = ("joint", "mass", "ratio", "ratio_tight")


def read_rows(name):
    with (HERE / name).open(newline="", encoding="utf-8") as source:
        return list(csv.DictReader(source))


def main():
    with mp.workdps(70):
        input_rows = {row["point_id"]: row for row in read_rows("references.csv")}
        reference = {key: mp.mpf(row["log_reference"]) for key, row in input_rows.items()}
        slack = mp.mpf("2e-11")
        rows = []
        strict = Counter()
        guarded = Counter()
        for row in read_rows("r_results.csv"):
            method = row["method"]
            if method not in METHODS:
                continue
            point_id = row["point_id"]
            # Audit values recorded at the package call boundary, rather
            # than comparing the text of the declared decimal inputs.
            for field in ("q", "weights", "df", "rel_tol"):
                assert row[f"{field}_used_binary64"] == input_rows[point_id][f"{field}_binary64"], (
                    point_id, method, field
                )
            value = reference[point_id]
            # Convert the round-tripped R double exactly before subtraction.
            low = mp.mpf(float(row["log_lower"])) - value
            high = mp.mpf(float(row["log_upper"])) - value
            contains = low <= 0 <= high
            guard_low = mp.mpf(float(row["log_guard_lower"])) - value
            guard_high = mp.mpf(float(row["log_guard_upper"])) - value
            contains_guarded = guard_low <= 0 <= guard_high
            strict[method] += contains
            guarded[method] += contains_guarded
            rows.append({
                "point_id": row["point_id"], "method": method,
                "input_bytes_match_reference": True,
                "log_lower_minus_reference": mp.nstr(low, 20),
                "log_upper_minus_reference": mp.nstr(high, 20),
                "relative_error_of_lower": mp.nstr(abs(mp.expm1(low)), 20),
                "inside": contains, "inside_with_log_slack": low <= slack and high >= -slack,
                "log_guard_lower_minus_reference": mp.nstr(guard_low, 20),
                "log_guard_upper_minus_reference": mp.nstr(guard_high, 20),
                "inside_guarded": contains_guarded,
                "log_slack": mp.nstr(slack),
            })
        assert len(rows) == len(reference) * len(METHODS)
        assert all(row["inside_with_log_slack"] for row in rows)

    with (HERE / "endpoint_precision.csv").open("w", newline="", encoding="utf-8") as target:
        writer = csv.DictWriter(target, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    counts = ", ".join(f"{method} {strict[method]}/{len(reference)}" for method in METHODS)
    guarded_counts = ", ".join(f"{method} {guarded[method]}/{len(reference)}" for method in METHODS)
    print(f"Strict comparisons to 35-digit references: {counts}.")
    print(f"All {len(rows)} endpoint pairs pass with 2e-11 log-scale slack.")
    print(f"All {len(rows)} package records use the exact reference input bytes.")
    print(f"Empirical guarded endpoints against 35-digit references: {guarded_counts}.")


if __name__ == "__main__":
    main()
