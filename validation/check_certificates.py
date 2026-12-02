"""Verify the three former false rejections and the fixed-design example."""

import csv
from decimal import Decimal, localcontext
from pathlib import Path
import struct

from certify_tail import binary64, certify


HERE = Path(__file__).resolve().parent


def number(row, name):
    # Binary fields from the R export are used when present.
    exact = row.get(f"{name}_binary64") or row.get(f"{name}_hex")
    if exact:
        if exact.lower().lstrip("+-").startswith("0x"):
            return binary64(exact)
        if len(exact) == 16:
            return struct.unpack(">d", bytes.fromhex(exact))[0]
    return float(row[name])


def pair_reference(q, weights):
    with localcontext() as context:
        context.prec = 120
        a, b = map(Decimal.from_float, sorted(weights))
        x = Decimal.from_float(q)
        t1, t2 = -x / (2 * a), -x / (2 * b)
        return t2 + ((b - a * (t1 - t2).exp()) / (b - a)).ln()


def reproducible_cases():
    with (HERE / "ridge_inputs.csv").open(newline="") as stream:
        inputs = list(csv.DictReader(stream))
    q = number(inputs[0], "observed_q")
    w = [number(item, "weight") for item in inputs]
    df = [number(item, "df") for item in inputs]
    with (HERE / "references.csv").open(newline="") as stream:
        reference = next(row["log_reference"] for row in csv.DictReader(stream)
                         if row["case"] == "ridge_observed")
    yield ("near_tie", 1.0, [1., 240.], [2.], 256, None, -0.000443655672098,
           "do_not_reject", pair_reference(1., [1., 240.]))
    yield ("near_one", 2.0, [1., 50.], [2., 40.], 256, 1 - 1e-14, None,
           "do_not_reject", None)
    yield ("tiny_threshold", 1e-20, [0.5, 44.], [2.], 256, None, -2e-15,
           "do_not_reject", pair_reference(1e-20, [0.5, 44.]))
    yield ("longley_cap_4", q, w, df, 4, 1e-36, None, "undecided", reference)
    yield ("longley_cap_256", q, w, df, 256, 1e-36, None, "reject", reference)
    yield ("deep_log_cutoff", 6000., [2.9, 3.], [2.], 256, None, -921.0340371976183,
           "reject", pair_reference(6000., [2.9, 3.]))
    yield ("fractional_shape", 6000., [1., 2., 4.], [2.1, 2., 2.], 2550, None, -749.,
           "reject", "-749.004786643365684704")


def main():
    rows = []
    for label, q, w, df, terms, alpha, log_alpha, decision, ref in reproducible_cases():
        result = certify(q, w, df, terms=terms, alpha=alpha, log_alpha=log_alpha)
        assert result.decision == decision, label
        if ref is not None:
            assert Decimal.from_float(result.log_lower) <= Decimal(ref), label
            assert Decimal(ref) <= Decimal.from_float(result.log_upper), label
        rows.append({
            "case": label,
            "q_hex": q.hex(),
            "weights_hex": "|".join(x.hex() for x in w),
            "df_hex": "|".join(x.hex() for x in df),
            "alpha_hex": alpha.hex() if alpha is not None else "",
            "log_alpha_hex": log_alpha.hex() if log_alpha is not None else "",
            "term_cap": terms,
            **result.record(),
            "log_lower": result.log_lower,
            "log_upper": result.log_upper,
        })
    with (HERE / "tail_certificates.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Arb certificate regressions passed for {len(rows)} cases.")


if __name__ == "__main__":
    main()
