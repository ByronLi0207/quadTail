"""Generate a fixed stress grid and independent arbitrary-precision log tails."""
import csv
from collections import defaultdict
from pathlib import Path
import struct

from mpmath import mp

HERE = Path(__file__).resolve().parent
REL_TOL = "1e-8"

# The cap is fixed by case and used by every QuadTail stopping rule.
# Thresholds are in the native units of Q, not standardized tail quantiles.
CASES = [
    ("equal_df1_df3", "equal", [3, 3], [1, 3], 512, "scaled chi-square",
     [1, 15, 60, 600, 4500, 6000]),
    ("near_equal_df2", "near_equal", [2.9, 3], [2, 2], 512, "Erlang residues",
     [15, 30, 60, 90, 120, 180, 240, 300, 450, 600, 900, 1200, 1800, 3000, 4500, 6000]),
    ("tiny_weight_df2", "tiny_weight", [0.001, 3], [2, 2], 512, "Erlang residues",
     [1, 6, 15, 60, 600, 6000]),
    ("wide_df2", "wide", [0.07, 1, 3], [2, 2, 2], 1024, "Erlang residues",
     [2, 10, 20, 60, 240, 600, 6000]),
    ("rank64", "high_rank", [0.6, 0.95, 1.25, 1.5], [16, 12, 20, 16], 2400,
     "Erlang residues", [45, 70, 100, 150, 300, 900, 3000]),
    ("rank24_distinct", "high_rank",
     [0.65, 0.7, 0.72, 0.81, 0.85, 0.94, 1, 1.16, 1.2, 1.31, 1.34, 1.5],
     [2] * 12, 2000, "Erlang residues", [12, 30, 60, 120, 240, 1200, 3000]),
    ("gaussian_ellipse", "mixed_df", [1, 3], [1, 1], 2400,
     "beta-gamma quadrature", [1, 6, 15, 45, 120, 600, 6000]),
    ("fractional_pair", "mixed_df", [1.7, 3], [0.75, 3.25], 2400,
     "beta-gamma quadrature", [1, 8, 20, 60, 240, 600, 6000]),
    ("tilt_tradeoff", "mixed_df", [0.5, 0.55, 1], [2, 50, 2], 1600,
     "Erlang residues", [20, 40, 80, 180, 600, 1800]),
    ("three_exponentials", "deep_multiscale", [1, 2, 3], [2, 2, 2], 4096,
     "Erlang residues", [3000, 6000, 9000]),
    ("high_shape", "deep_multiscale", [1.5, 2, 3], [20, 60, 140], 4096,
     "Erlang residues", [2500, 6000, 9000]),
    ("three_scales_joint", "deep_multiscale", [1, 2, 4], [2, 2, 2], 4096,
     "Erlang residues", [6000]),
]


def gamma_survival(shape, x):
    if shape == int(shape) and shape <= 128:
        # For an Erlang law, use the finite Poisson sum.
        term = mp.one
        terms = [term]
        for k in range(1, int(shape)):
            term *= x / k
            terms.append(term)
        return mp.exp(-x) * mp.fsum(terms)
    return mp.gammainc(shape, x, mp.inf, regularized=True)


def erlang_survival(weights, df, q):
    """Invert the finite rational Laplace transform by repeated-pole residues."""
    grouped = defaultdict(int)
    for weight, freedom in zip(weights, df, strict=True):
        assert freedom % 2 == 0
        grouped[mp.one / (2 * weight)] += int(freedom / 2)

    terms = []
    for rate, power in grouped.items():
        # Expand (s + rate)^power times the Laplace transform at s = -rate.
        coefficients = [rate ** power] + [mp.zero] * (power - 1)
        for other, other_power in grouped.items():
            if other == rate:
                continue
            gap = other - rate
            series = [(other / gap) ** other_power]
            for k in range(1, power):
                series.append(-series[-1] * (other_power + k - 1) / (gap * k))
            coefficients = [
                mp.fsum(coefficients[i] * series[k - i] for i in range(k + 1))
                for k in range(power)
            ]
        for k, coefficient in enumerate(coefficients):
            shape = power - k
            terms.append(coefficient * gamma_survival(shape, rate * q) / rate ** shape)
    return mp.fsum(terms)


def beta_pair(weights, df, q):
    """Use the independent total and fraction of two unit-scale gamma variables."""
    w1, w2 = weights
    a, b = [d / mp.mpf(2) for d in df]
    shape = a + b
    lead = gamma_survival(shape, q / (2 * max(weights)))
    half = mp.mpf("0.5")

    def left(t):
        u = half * t ** (1 / a)
        scale = 2 * ((1 - u) * w2 + u * w1)
        return ((1 - u) ** (b - 1)) * (gamma_survival(shape, q / scale) / lead)

    def right(t):
        u = half * t ** (1 / b)
        scale = 2 * ((1 - u) * w1 + u * w2)
        return ((1 - u) ** (a - 1)) * (gamma_survival(shape, q / scale) / lead)

    # Each change of variable removes the corresponding beta endpoint singularity.
    mass = half ** a * mp.quad(left, [0, half, 1]) / a
    mass += half ** b * mp.quad(right, [0, half, 1]) / b
    return lead * mass / mp.beta(a, b)


def laplace_survival(weights, df, q):
    """Independently invert the Laplace transform of an exponentially tilted tail."""
    tilt = max(0, mp.one / (2 * max(weights)) - 1 / q)

    def tail_transform(z):
        s = z - tilt
        log_laplace = -mp.fsum(
            d / 2 * mp.log1p(2 * w * s) for w, d in zip(weights, df, strict=True)
        )
        if s == 0:
            return mp.fsum(w * d for w, d in zip(weights, df, strict=True))
        return -mp.expm1(log_laplace) / s

    return mp.exp(-tilt * q) * mp.invertlaplace(tail_transform, q, method="dehoog")


def binary64(value):
    return struct.pack(">d", float(value)).hex()


def from_binary64(value):
    return struct.unpack(">d", bytes.fromhex(value))[0]


def point_inputs(row):
    q = from_binary64(row["q_binary64"])
    weights = [from_binary64(w) for w in row["weights_binary64"].split("|")]
    df = [from_binary64(d) for d in row["df_binary64"].split("|")]
    return q, weights, df


def binary64_values(values):
    # The values at this point were constructed once or decoded from bytes.
    return [mp.mpf(float(value)) for value in values]


def log_reference(weights, df, q, method, digits):
    with mp.workdps(digits):
        q = mp.mpf(float(q))
        weights = binary64_values(weights)
        df = binary64_values(df)
        if method == "scaled chi-square":
            p = gamma_survival(sum(df) / 2, q / (2 * weights[0]))
        elif method == "Erlang residues":
            p = erlang_survival(weights, df, q)
        elif method == "beta-gamma quadrature":
            p = beta_pair(weights, df, q)
        elif method == "tilted Laplace inversion":
            p = laplace_survival(weights, df, q)
        else:
            raise ValueError(method)
        if not 0 < p <= 1:
            raise ArithmeticError(f"Invalid reference {method}, q={q}: {p}")
        return mp.log(p)


def read_ridge_case():
    with (HERE / "ridge_inputs.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    weights = [from_binary64(r["weight_binary64"]) for r in rows]
    q = from_binary64(rows[0]["observed_q_binary64"])
    return ("ridge_observed", "ridge", weights, [1] * len(rows),
            1000, "tilted Laplace inversion", [q])


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    inputs = []
    references = []
    for name, family, weights, df, cap, method, thresholds in CASES + [read_ridge_case()]:
        for index, q in enumerate(thresholds, start=1):
            point_id = f"{name}/{index}"
            lo = log_reference(weights, df, q, method, 55)
            hi = log_reference(weights, df, q, method, 85)
            with mp.workdps(85):
                gap = abs(hi - lo)
                if gap > mp.mpf("1e-25"):
                    raise ArithmeticError(f"Precision rerun disagrees at {point_id}: {gap}")
                row = {
                    "point_id": point_id, "case": name, "family": family,
                    "q": q, "weights": "|".join(map(str, weights)), "df": "|".join(map(str, df)),
                    "max_terms": cap, "rel_tol": REL_TOL,
                    "q_binary64": binary64(q),
                    "weights_binary64": "|".join(map(binary64, weights)),
                    "df_binary64": "|".join(map(binary64, df)),
                    "rel_tol_binary64": binary64(REL_TOL),
                }
                inputs.append(row)
                references.append({
                    **row, "reference_method": method, "log_reference": mp.nstr(hi, 35),
                    "log10_reference": mp.nstr(hi / mp.log(10), 35),
                    "precision_comparison_log_gap": mp.nstr(gap, 12),
                })
    write_csv(HERE / "cases.csv", inputs)
    write_csv(HERE / "references.csv", references)


if __name__ == "__main__":
    main()
