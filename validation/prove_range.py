"""Verify two continuous stopping comparisons with exact rational arithmetic."""

import csv
from fractions import Fraction as F
from math import log
from pathlib import Path


def exp_bounds(x, degree=12):
    """Return rational bounds for exp(x) using a Taylor series on [0, 1]."""
    pieces = 2048 if x <= 2048 else 4096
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


def pgf(v, p, shape):
    p1, p2 = p
    r1, r2 = shape
    return ((1 - p1) / (1 - p1 * v)) ** r1 * ((1 - p2) / (1 - p2 * v)) ** r2


def coefficients(n, p, shape):
    # Multiply G'/G by (1-p1*z)*(1-p2*z) and compare coefficients.
    p1, p2 = p
    r1, r2 = shape
    mass = [pgf(F(0), p, shape)]
    for k in range(n):
        previous = mass[k - 1] if k else F(0)
        mass.append(
            (((r1 + k) * p1 + (r2 + k) * p2) * mass[k] -
             p1 * p2 * (r1 + r2 + k - 1) * previous) / (k + 1)
        )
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


def rho_four(x, n, r, pmax, active_shape):
    a = r + n
    poly = term = F(1)
    for j in range(1, 4):
        term *= F(a - j) / x
        poly += term
    return pmax * max(1, F(active_shape + n, n + 1)) * (1 + x / (a * poly))


def count_mean(v, p, shape):
    return sum(a * pi * v / (1 - pi * v) for pi, a in zip(p, shape))


def joint_wins(low, high, tol):
    n, r = 2651, 3
    p, shape = (F(1, 2), F(3, 4)), (1, 1)
    x_low, x_high = F(low, 2), F(high, 2)
    v, u = F(133283, 100000), F(177, 200)
    assert 1 <= u * v and v < 1 / max(p)
    masses = coefficients(n, p, shape)
    lower_partial = partial_without_exponential(x_low, r, masses[:n])
    upper_partial = partial_without_exponential(x_high, r, masses[:n])

    # One fixed tilt bounds the whole interval from above.
    joint_prefactor = pgf(v, p, shape) / (v**n * u**(r + n))
    _, joint_exp_upper = exp_bounds(x_high - x_low * (1 - u))
    joint_ratio_upper = joint_prefactor * joint_exp_upper / upper_partial

    # All earlier omitted masses include a_n, while L_k(q) <= L_n(q_low).
    mass_exp_lower, _ = exp_bounds(x_low)
    mass_ratio_lower = masses[n] * mass_exp_lower / lower_partial
    rho_lower = rho_four(x_low, n, r, max(p), sum(shape))
    assert joint_ratio_upper < tol < mass_ratio_lower
    assert rho_lower >= 1
    return {
        "case": "joint_wins", "weights": "1,2,4", "df": "2,2,2", "terms": n,
        "joint_log_relative_upper": f"{log_fraction(joint_ratio_upper):.8f}",
        "mass_log_relative_lower": f"{log_fraction(mass_ratio_lower):.8f}",
        "rho_at_endpoint": f"{float(rho_lower):.8f}",
    }


def ratio_wins(low, high, tol):
    n, r = 1168, 110
    p, shape = (F(1, 4), F(1, 2)), (30, 70)
    x_mid, x_high = F(low + high, 6), F(high, 3)
    masses = coefficients(n + 1, p, shape)
    high_partial = partial_without_exponential(x_high, r, masses[:n])
    high_omitted = partial_without_exponential(x_high, r + n, [masses[n]])
    rho_upper = rho_four(x_high, n, r, max(p), sum(shape))

    # The ratio envelope relative to L_n increases with the threshold.
    assert rho_upper < 1
    ratio_upper = high_omitted / ((1 - rho_upper) * high_partial)
    assert ratio_upper < tol

    # Lower-bound even the separately optimized Chernoff factors at midpoint.
    # Count mean brackets the minimizer and G increases on the bracket.
    v_low, v_high = F(1884419, 10**6), F(1884420, 10**6)
    assert count_mean(v_low, p, shape) < n < count_mean(v_high, p, shape)
    u = F(r + n) / x_mid
    assert 0 < u < 1
    mid_partial = partial_without_exponential(x_mid, r, masses[:n])
    # Every active negative-binomial shape is at least one, so both the
    # count coefficients and the integer-shape gamma sequence are log concave.
    assert min(shape) >= 1
    mid_omitted = partial_without_exponential(x_mid, r + n, [masses[n]])
    mid_next = partial_without_exponential(x_mid, r + n + 1, [masses[n + 1]])
    rho_adjacent = mid_next / mid_omitted
    assert rho_adjacent < 1
    conditional_ratio = mid_omitted / ((1 - rho_adjacent) * mid_partial)
    assert conditional_ratio < tol

    exp_joint_lower, _ = exp_bounds(x_mid * u)
    joint_ratio_lower = pgf(v_low, p, shape) * exp_joint_lower / (
        v_high**n * u**(r + n) * mid_partial
    )
    exp_mass_lower, _ = exp_bounds(x_mid)
    mass_ratio_lower = masses[n] * exp_mass_lower / mid_partial
    assert tol < min(joint_ratio_lower, mass_ratio_lower)
    return {
        "case": "ratio_wins", "weights": "1.5,2,3", "df": "20,60,140", "terms": n,
        "joint_log_relative_lower_at_midpoint": f"{log_fraction(joint_ratio_lower):.8f}",
        "mass_log_relative_lower": f"{log_fraction(mass_ratio_lower):.8f}",
        "rho_at_endpoint": f"{float(rho_upper):.8f}",
        "ratio_log_relative_upper": f"{log_fraction(ratio_upper):.8f}",
        "conditional_ratio_log_relative_at_midpoint":
            f"{log_fraction(conditional_ratio):.8f}",
    }


def main():
    q_low, q_high = 5990, 6010
    tol = F(1, 10**8)
    rows = [
        {"q_low": q_low, "q_high": q_high, **comparison(q_low, q_high, tol),
         "target": "1e-8"}
        for comparison in (joint_wins, ratio_wins)
    ]
    fields = list(dict.fromkeys(key for row in rows for key in row))
    path = Path(__file__).resolve().with_name("range_proof.csv")
    with path.open("w", newline="", encoding="utf-8") as stream:
        out = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    print(f"Exact comparisons passed for q in [{q_low}, {q_high}].")
    print("Joint bound passes by 2651 terms when mass and ratio cannot certify at that cap.")
    print("Four-term ratio passes by 1168 terms while mass and joint fail at the midpoint.")
    print("The conditional adjacent-term envelope also passes at the midpoint.")


if __name__ == "__main__":
    main()
