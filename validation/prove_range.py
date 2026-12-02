"""Verify a continuous stopping advantage using exact rational comparisons."""

import csv
from fractions import Fraction as F
from math import log
from pathlib import Path


def exp_bounds(x, pieces=2048, degree=12):
    """Return rational bounds for exp(x) by Taylor expansion on [0, 1]."""
    y = x / pieces
    assert 0 <= y <= 1
    term = partial = F(1)
    for j in range(1, degree + 1):
        term *= y / j
        partial += term
    first_omitted = term * y / (degree + 1)
    # The residual Taylor terms have successive ratios at most y / (degree + 2).
    upper = partial + first_omitted / (1 - y / (degree + 2))
    return partial**pieces, upper**pieces


def log_fraction(x):
    return log(x.numerator) - log(x.denominator)


def coefficients(n):
    # G(z) = ((3/4)/(1-z/4))^30 * ((1/2)/(1-z/2))^70.
    # (1 - 3z/4 + z^2/8) G'(z) = (85/2 - 25z/2) G(z).
    mass = [(F(3, 4) ** 30) * (F(1, 2) ** 70)]
    for k in range(n):
        previous = mass[k - 1] if k else F(0)
        mass.append(((F(85, 2) + F(3, 4) * k) * mass[k] -
                     (F(25, 2) + F(1, 8) * (k - 1)) * previous) / (k + 1))
    assert all(a > 0 for a in mass)
    return mass


def partial_without_exponential(x, shape, mass):
    # For integer shape a, exp(x) S_a(x) = sum_{j=0}^{a-1} x^j/j!.
    power = partial = F(1)
    for j in range(1, shape):
        power *= x / j
        partial += power
    weighted = mass[0] * partial
    for k, a in enumerate(mass[1:], start=1):
        power *= x / (shape + k - 1)
        partial += power
        weighted += a * partial
    return weighted


def main():
    n, r = 1286, 110
    q_low, q_high = 5990, 6010
    x_low, x_high = F(q_low, 3), F(q_high, 3)
    tol = F(1, 10**8)
    v, u = F(19, 10), F(7, 10)
    assert 1 <= u * v and v < 2
    masses = coefficients(n)
    partial_low = partial_without_exponential(x_low, r, masses[:n])
    partial_high = partial_without_exponential(x_high, r, masses[:n])

    pgf_v = (F(3, 4) / (1 - v / 4)) ** 30 * (F(1, 2) / (1 - v / 2)) ** 70
    joint_prefactor = pgf_v / (v**n * u**(r + n))
    _, joint_exp_upper = exp_bounds(x_high - x_low * (1 - u))
    joint_ratio_upper = joint_prefactor * joint_exp_upper / partial_high
    mass_exp_lower, _ = exp_bounds(x_low)
    mass_ratio_lower = masses[n] * mass_exp_lower / partial_low
    rho_lower = F(1, 2) * (1 + F(99, n + 1)) * (1 + x_low / (r + n))

    assert joint_ratio_upper < tol < mass_ratio_lower
    assert rho_lower >= 1
    row = {
        "weights": "1.5,2,3", "df": "20,60,140",
        "q_low": q_low, "q_high": q_high, "terms": n,
        "joint_log_relative_upper": f"{log_fraction(joint_ratio_upper):.8f}",
        "mass_log_relative_lower": f"{log_fraction(mass_ratio_lower):.8f}",
        "ratio_factor_lower": f"{float(rho_lower):.8f}",
        "target": "1e-8", "comparison": "exact rational inequalities",
    }
    path = Path(__file__).resolve().with_name("range_proof.csv")
    with path.open("w", newline="", encoding="utf-8") as stream:
        out = csv.DictWriter(stream, fieldnames=list(row), lineterminator="\n")
        out.writeheader()
        out.writerow(row)
    print(f"Exact comparisons passed for q in [{q_low}, {q_high}] at n={n}.")


if __name__ == "__main__":
    main()
