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


def optimized_joint_lower(x, n, r, p, shape, partial):
    # The unique count minimizer is bracketed by the derivative signs.
    v_low, v_high = F(1), 1 / max(p)
    assert count_mean(v_low, p, shape) < n
    for _ in range(25):
        v_mid = (v_low + v_high) / 2
        if count_mean(v_mid, p, shape) < n:
            v_low = v_mid
        else:
            v_high = v_mid
    u = min(1, F(r + n) / x)
    exp_joint_lower, _ = exp_bounds(x * u)
    return pgf(v_low, p, shape) * exp_joint_lower / (
        v_high**n * u**(r + n) * partial
    )


def adjacent_relative(x, n, r, masses, partial):
    omitted = partial_without_exponential(x, r + n, [masses[n]])
    following = partial_without_exponential(x, r + n + 1, [masses[n + 1]])
    rho = following / omitted
    assert rho < 1
    return omitted / ((1 - rho) * partial)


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
        "case": "joint_vs_four_term", "weights": "1,2,4", "df": "2,2,2", "terms": n,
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

    mid_partial = partial_without_exponential(x_mid, r, masses[:n])
    conditional_ratio = adjacent_relative(x_mid, n, r, masses, mid_partial)
    assert conditional_ratio < tol

    joint_ratio_lower = optimized_joint_lower(x_mid, n, r, p, shape, mid_partial)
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


def reviewer_adjacent(q, n, tol):
    r = 3
    p, shape = (F(1, 2), F(3, 4)), (1, 1)
    x = F(q, 2)
    masses = coefficients(n + 1, p, shape)
    partial = partial_without_exponential(x, r, masses[:n])
    adjacent = adjacent_relative(x, n, r, masses, partial)
    joint_lower = optimized_joint_lower(x, n, r, p, shape, partial)
    exp_mass_lower, _ = exp_bounds(x)
    mass_lower = masses[n] * exp_mass_lower / partial
    rho = rho_four(x, n, r, max(p), sum(shape))
    assert adjacent < tol < min(joint_lower, mass_lower)
    assert rho >= 1
    return {
        "q_low": q, "q_high": q, "case": "adjacent_wins",
        "weights": "1,2,4", "df": "2,2,2", "terms": n,
        "mass_log_relative_lower": f"{log_fraction(mass_lower):.8f}",
        "rho_at_endpoint": f"{float(rho):.8f}",
        "joint_log_relative_lower_at_midpoint": f"{log_fraction(joint_lower):.8f}",
        "conditional_ratio_log_relative_at_midpoint":
            f"{log_fraction(adjacent):.8f}",
        "target": "1e-8",
    }


def main():
    q_low, q_high = 5990, 6010
    tol = F(1, 10**8)
    rows = [
        {"q_low": q_low, "q_high": q_high, **comparison(q_low, q_high, tol),
         "target": "1e-8"}
        for comparison in (joint_wins, ratio_wins)
    ]
    rows.extend(reviewer_adjacent(q, n, tol) for q, n in ((6000, 2550), (6010, 2540)))
    fields = list(dict.fromkeys(key for row in rows for key in row))
    path = Path(__file__).resolve().with_name("range_proof.csv")
    with path.open("w", newline="", encoding="utf-8") as stream:
        out = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    print(f"Exact comparisons passed for q in [{q_low}, {q_high}].")
    print("Joint passes by 2651 terms when mass and four-term ratio cannot certify.")
    print("Four-term ratio passes by 1168 terms while mass and joint fail at the midpoint.")
    print("The conditional adjacent-term envelope passes the reviewer caps 2550 and 2540.")


if __name__ == "__main__":
    main()
