"""Find Longley critical points by independent high-precision Laplace inversion."""
import math

from mpmath import mp

from make_references import HERE, binary64, laplace_survival, read_ridge_case, write_csv


def invert(weights, df, alpha_text, interval, digits):
    with mp.workdps(digits):
        weights = list(map(mp.mpf, weights))
        df = list(map(mp.mpf, df))
        target = mp.log(mp.mpf(alpha_text))

        def residual(q):
            return mp.log(laplace_survival(weights, df, q)) - target

        root = mp.findroot(residual, interval, tol=mp.mpf(10) ** (10 - digits), verify=True)
        return root, residual(root)


def main():
    _, _, weights, df, _, _, _ = read_ridge_case()
    rows = []
    for alpha, start in (("0.05", (10, 12)), ("0.01", (14, 17))):
        low_precision, _ = invert(weights, df, alpha, start, 55)
        critical, residual = invert(weights, df, alpha, start, 85)
        with mp.workdps(85):
            gap = abs(critical - low_precision)
            assert gap < mp.mpf("1e-28")
            center = float(critical)
            lo, hi = math.nextafter(center, -math.inf), math.nextafter(center, math.inf)
            target = mp.mpf(alpha)
            decoded_weights = list(map(mp.mpf, weights))
            # Independent numerical sign checks on outward binary64 points.
            p_lo = laplace_survival(decoded_weights, df, mp.mpf(lo))
            p_hi = laplace_survival(decoded_weights, df, mp.mpf(hi))
            assert p_lo > target > p_hi
            rows.append({
                "alpha": alpha, "q_reference": mp.nstr(critical, 35),
                "q_reference_binary64": binary64(center),
                "q_reference_lower_binary64": binary64(lo),
                "q_reference_upper_binary64": binary64(hi),
                "log_residual": mp.nstr(residual, 10),
                "precision_agreement_q": mp.nstr(gap, 15),
                "p_lower_threshold_minus_alpha": mp.nstr(p_lo - target, 14),
                "p_upper_threshold_minus_alpha": mp.nstr(p_hi - target, 14),
                "method": "tilted Laplace inversion and independent root solve",
            })
    write_csv(HERE / "ridge_critical_references.csv", rows)
    print("Independent high-precision Longley critical root brackets checked.")


if __name__ == "__main__":
    main()
