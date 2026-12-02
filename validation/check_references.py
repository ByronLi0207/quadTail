"""Small independent checks on the validation reference evaluators."""
from mpmath import mp

from make_references import beta_pair, erlang_survival, gamma_survival, laplace_survival


with mp.workdps(60):
    # The partial fractions must reduce to a single Erlang survival.
    x = mp.mpf(15)
    base = gamma_survival(3, x / 6)
    assert abs(erlang_survival([3, 3], [2, 4], x) / base - 1) < mp.mpf("1e-55")

    # For independent exponentials of rates 1/2 and 1/6, integrate the
    # convolution explicitly. Keep the log comparison beyond binary64 range.
    x = mp.mpf(6000)
    exact = (3 * mp.exp(-x / 6) - mp.exp(-x / 2)) / 2
    assert abs(erlang_survival([1, 3], [2, 2], x) / exact - 1) < mp.mpf("1e-55")
    assert abs(beta_pair([1, 3], [2, 2], x) / exact - 1) < mp.mpf("1e-38")

    # Independent tilted inversion at a non-integer shape reproduces the
    # equal-weight closed form, with no mixture coefficients anywhere.
    x = mp.mpf(600)
    df = [mp.mpf("0.75"), mp.mpf("1.25")]
    exact = mp.exp(-x / 6)
    assert abs(laplace_survival([3, 3], df, x) / exact - 1) < mp.mpf("1e-35")

    weights = [mp.mpf("1.5"), mp.mpf(2), mp.mpf(3)]
    df = [mp.mpf(20), mp.mpf(60), mp.mpf(140)]
    x = mp.mpf(6000)
    residue_tail = erlang_survival(weights, df, x)
    inversion_tail = laplace_survival(weights, df, x)
    assert abs(residue_tail / inversion_tail - 1) < mp.mpf("1e-28")
