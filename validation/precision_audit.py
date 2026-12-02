"""Compare the guard cases with independent high-precision closed forms."""

import csv
from decimal import Decimal, localcontext
from pathlib import Path


HERE = Path(__file__).resolve().parent


def binary64(text):
    return Decimal.from_float(float(text))


def reference(row, digits):
    with localcontext() as context:
        context.prec = digits
        q = binary64(row["q"])
        w1 = binary64(row["weight1"])
        if row["weight2"] == "NA":
            return -q / (2 * w1)
        w2 = binary64(row["weight2"])
        exponent1, exponent2 = -q / (2 * w1), -q / (2 * w2)
        prefactor = (w2 - w1 * (exponent1 - exponent2).exp()) / (w2 - w1)
        return exponent2 + prefactor.ln()


def main():
    with (HERE / "precision_cases.csv").open(newline="") as handle:
        cases = list(csv.DictReader(handle))
    rows = []
    with localcontext() as context:
        context.prec = 100
        for case in cases:
            ref = reference(case, 100)
            assert abs(ref - reference(case, 80)) < Decimal("1e-70")
            lo = binary64(case["log_guard_lower"])
            hi = binary64(case["log_guard_upper"])
            assert lo <= ref <= hi, case["id"]
            delta = binary64(case["log_lower"]) - ref
            cut = (binary64(case["log_alpha"]) if case["alpha"] == "NA" else
                   binary64(case["alpha"]).ln())
            cutoff_lo, cutoff_hi = (binary64(case[field])
                                    for field in ("cutoff_lo", "cutoff_hi"))
            assert cutoff_lo <= cut <= cutoff_hi, case["id"]
            true_decision = "reject" if ref <= cut else "do_not_reject"
            assert case["decision"] in ("undecided", true_decision)
            if case["id"].endswith("_boundary"):
                assert case["roundoff_certified"] == "TRUE"
                assert true_decision == "do_not_reject" and case["decision"] == "undecided"
            if case["id"] == "log_alpha_below_probability_range":
                assert case["decision"] == "reject"
            if case["id"] == "near_normalization_limit":
                assert case["precision_limited"] == "TRUE" and case["roundoff_certified"] == "FALSE"
                assert binary64(case["log_upper"]) > binary64(case["log_lower"])
            rows.append({
                "id": case["id"],
                "independent_log_reference": str(ref),
                "observed_relative_error": str(abs(delta.exp() - 1)),
                "guard_contains_reference": True,
                "cutoff_contains_reference": True,
                "roundoff_certified": case["roundoff_certified"],
                "precision_limited": case["precision_limited"],
                "decision": case["decision"],
                "reference_decision": true_decision,
            })
    with (HERE / "precision_audit.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Independent precision audit passed for {len(rows)} cases.")


if __name__ == "__main__":
    main()
