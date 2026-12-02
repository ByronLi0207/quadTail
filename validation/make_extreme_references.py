"""Write closed-form references for upper tails near one and for spread weights.

For distinct weights with two degrees of freedom each,
P(Q > q) = sum_i c_i exp(-q / (2 w_i)), with c_i = prod_{j != i} w_i / (w_i - w_j).
The sum cancels heavily near q = 0, so it is evaluated with 400 digits on
the binary64 inputs and written with 40.
"""

import csv
import random
from pathlib import Path

from mpmath import exp, log, mp, mpf

HERE = Path(__file__).resolve().parent
SPECTRA = [[1, 240], [1, 500], [1, 3], [2.9, 3], [1, 1.5, 4], [1, 20, 50], [0.5, 7, 9, 30],
           [1, 100, 10000], [1e-8, 1], [1e-6, 0.4, 1.3], [1, 64], [1, 2, 4, 8, 16], [3, 3.5, 900]]
EXPONENTS = [-12, -10, -8, -6, -4, -3, -2, -1.5, -1, -0.5, 0, 0.3, 0.7, 1, 1.3, 1.7, 2, 2.5, 3]
TOLERANCES = ["1e-8", "1e-12", "3e-15"]


def tail(q, weights):
    q = mpf(q)
    weights = [mpf(w) for w in weights]
    total = mpf(0)
    for i, a in enumerate(weights):
        coefficient = mpf(1)
        for j, b in enumerate(weights):
            if j != i:
                coefficient *= a / (a - b)
        total += coefficient * exp(-q / (2 * a))
    return total


def main():
    random.seed(20261202)
    rows = []
    for weights in SPECTRA:
        for exponent in EXPONENTS:
            q = float(10 ** exponent * max(weights) * random.uniform(0.8, 1.25))
            for tolerance in TOLERANCES:
                mp.dps = 400
                value = tail(q, weights)
                mp.dps = 300
                assert abs(value / tail(q, weights) - 1) < mpf(10) ** -100
                mp.dps = 400
                if 0 < value < 1:
                    rows.append([repr(q), "|".join(repr(float(w)) for w in weights),
                                 tolerance, mp.nstr(log(value), 40)])
    with (HERE / "extreme_references.csv").open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["q", "weights", "rel_tol", "log_reference"])
        writer.writerows(rows)
    print(f"{len(rows)} closed-form references for near-one and spread-weight cases.")


if __name__ == "__main__":
    main()
