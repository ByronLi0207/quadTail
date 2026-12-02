"""Optional certified decisions for binary64 weighted chi-square inputs.

FLINT/Arb encloses every operation. The positive series uses a fixed number
of terms and bounds all omitted mass by a complement or a feasible tilt.
This verifier has no role in the pure-R evaluator's floating-point guard.
"""

import argparse
from dataclasses import dataclass
from fractions import Fraction
import json
import math

from flint import arb, ctx


def ball(value):
    rational = Fraction(value)
    return arb(rational.numerator) / rational.denominator


def gamma_tail(x, shape):
    return ball(x).gamma_upper(ball(shape), regularized=1)


def real_bounds(value):
    if not value.is_finite():
        return arb(0), arb(1)
    return max(arb(0), value.lower()), min(arb(1), value.upper())


def two_exponential_tail(q, weights):
    a, b = sorted(weights)
    # Factored closed form with a positive correction and stable expm1.
    return (-ball(q / (2 * b))).exp() * (
        1 - ball(a / (b - a)) * (-ball(q * (b - a) / (2 * a * b))).expm1()
    )


def tilted_remainder_bound(p, shapes, count, x, total_shape):
    # Fractions select feasible tilt witnesses. Accuracy of their selection
    # affects tightness only. Arb evaluates the bound at each exact witness.
    radius = 1 / max(p)
    best = arb(1)
    for k in range(1, 17):
        v = 1 + (1 - Fraction(1, 2**k)) * (radius - 1)
        u = min(Fraction(1), max(1 / v, (total_shape + count) / x))
        log_bound = ball((u - 1) * x) - count * ball(v).log() - (
            ball(total_shape) + count
        ) * ball(u).log()
        for prob, shape in zip(p, shapes, strict=True):
            log_bound += ball(shape) * ball((1 - prob) / (1 - prob * v)).log()
        candidate = log_bound.exp()
        if candidate.is_finite():
            best = min(best, candidate.upper())
    return best


def mixture_bounds(q, weights, shapes, terms):
    b = min(weights)
    r = sum(shapes)
    x = q / (2 * b)
    if all(w == b for w in weights):
        return (*real_bounds(gamma_tail(x, r)), "single_scale", 1)
    if len(weights) == 2 and shapes == [1, 1]:
        return (*real_bounds(two_exponential_tail(q, weights)), "two_exponentials", 0)

    active = [(1 - b / w, a) for w, a in zip(weights, shapes, strict=True) if w > b]
    p, a = zip(*active, strict=True)
    weights_in_series = [arb(1)]
    for prob, shape in active:
        weights_in_series[0] *= ball(1 - prob) ** ball(shape)
    beta = []
    powers = [arb(1) for _ in p]
    prob_balls = [ball(prob) for prob in p]
    shape_balls = [ball(shape) for shape in a]
    partial = count_mass = arb(0)
    x_ball, r_ball = ball(x), ball(r)
    for k in range(terms):
        if k:
            powers = [power * prob for power, prob in zip(powers, prob_balls, strict=True)]
            beta.append(sum(s * v for s, v in zip(shape_balls, powers, strict=True)))
            weights_in_series.append(
                sum(coeff * series for coeff, series in zip(beta, reversed(weights_in_series),
                                                            strict=True)) / k
            )
        coef = weights_in_series[k]
        count_mass += coef
        partial += coef * x_ball.gamma_upper(r_ball + k, regularized=1)

    marginal = max(real_bounds(gamma_tail(q / (2 * w), a))[0]
                   for w, a in zip(weights, shapes, strict=True))
    if not partial.is_finite() or not count_mass.is_finite():
        return marginal, arb(1), "marginal_only", terms

    mass_bound = max(arb(0), (1 - count_mass).upper())
    remainder = min(mass_bound, tilted_remainder_bound(p, a, terms, x, r))
    lo = max(arb(0), marginal, partial.lower())
    hi = min(arb(1), (partial + remainder).upper())
    if not lo <= hi:
        raise ArithmeticError("The computed enclosure is inconsistent.")
    return lo, hi, "positive_mixture", terms


def outward_log(endpoint, lower):
    if endpoint == 0:
        return -math.inf
    if endpoint == 1:
        return 0.0
    value = endpoint.log()
    exact_endpoint = value.lower() if lower else value.upper()
    if not lower and exact_endpoint >= 0:
        return 0.0
    # float() can round either way. Step one binary64 value outward, and
    # independently verify that the returned float is on the required side.
    target = -math.inf if lower else math.inf
    result = math.nextafter(float(exact_endpoint), target)
    if not lower:
        result = min(0.0, result)
    if not math.isfinite(result):
        return -math.inf if lower else 0.0
    checked = ball(result)
    if not (checked <= exact_endpoint if lower else checked >= exact_endpoint):
        raise ArithmeticError("Could not serialize the endpoint outward.")
    return result


@dataclass(frozen=True)
class Certificate:
    log_lower: float
    log_upper: float
    decision: str
    method: str
    terms: int
    bits: int

    def record(self):
        return {
            "log_lower_hex": self.log_lower.hex(),
            "log_upper_hex": self.log_upper.hex(),
            "decision": self.decision,
            "method": self.method,
            "terms": self.terms,
            "bits": self.bits,
        }


def certify(q, weights, df, *, terms=256, bits=256, alpha=None, log_alpha=None):
    weights = [float(w) for w in weights]
    df = [float(a) for a in df]
    if len(df) == 1:
        df *= len(weights)
    if (not weights or len(df) != len(weights)
            or not all(math.isfinite(x) and x > 0 for x in weights + df)):
        raise ValueError("Weights and degrees of freedom must be finite and positive.")
    if math.isnan(q) or not 1 <= terms <= 4096 or not 64 <= bits <= 4096:
        raise ValueError("Supply a nonmissing q, 1–4096 terms and 64–4096 precision bits.")
    if (alpha is None) == (log_alpha is None):
        raise ValueError("Supply exactly one of alpha or log_alpha.")
    if ((alpha is not None and not 0 < alpha < 1)
            or (log_alpha is not None and not (math.isfinite(log_alpha) and log_alpha < 0))):
        raise ValueError("Use 0 < alpha < 1 or a finite negative log_alpha.")

    previous = ctx.prec
    try:
        ctx.prec = bits
        if q <= 0:
            lo = hi = arb(1)
            method, used = "support", 0
        elif q == math.inf:
            lo = hi = arb(0)
            method, used = "support", 0
        else:
            lo, hi, method, used = mixture_bounds(
                Fraction(q), list(map(Fraction, weights)), [Fraction(a) / 2 for a in df], terms
            )
        decision = "undecided"
        if alpha is not None:
            cutoff = ball(alpha)
            if hi <= cutoff:
                decision = "reject"
            elif lo > cutoff:
                decision = "do_not_reject"
        else:
            cutoff = ball(log_alpha)
            if hi == 0 or hi.log() <= cutoff:
                decision = "reject"
            elif lo > 0 and lo.log() > cutoff:
                decision = "do_not_reject"
        return Certificate(outward_log(lo, True), outward_log(hi, False),
                           decision, method, used, bits)
    finally:
        ctx.prec = previous


def binary64(text):
    if text.lower().lstrip("+-").startswith("0x"):
        return float.fromhex(text)
    return float(text)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--q", type=binary64, required=True)
    parser.add_argument("--weights", type=binary64, nargs="+", required=True)
    parser.add_argument("--df", type=binary64, nargs="+", default=[1])
    parser.add_argument("--terms", type=int, default=256)
    parser.add_argument("--bits", type=int, default=256)
    cutoff = parser.add_mutually_exclusive_group(required=True)
    cutoff.add_argument("--alpha", type=binary64)
    cutoff.add_argument("--log-alpha", type=binary64)
    args = parser.parse_args()
    record = certify(**vars(args)).record()
    record.update(q_hex=args.q.hex(), weights_hex=[w.hex() for w in args.weights],
                  df_hex=[float(d).hex() for d in args.df],
                  cutoff_kind="alpha" if args.alpha is not None else "log_alpha",
                  cutoff_hex=(args.alpha if args.alpha is not None else args.log_alpha).hex())
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
