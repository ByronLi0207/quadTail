# Numerical validation

The stress grid has 76 threshold evaluations across equal weights, nearly equal weights, width ratios up to 3,000, high rank, fractional degrees of freedom, and a public fixed-design ridge statistic. The smallest reference has `log10(p) = -650.788510`. Each point lists its exact binary64 inputs, a fixed mixture term cap, and a relative truncation target of `1e-8`. The grid is a collection of test cases. Its fraction of passes describes these inputs and caps.

From the repository root, `make all` regenerates this evidence using the locked comparison environment. For an existing installation and comparison environment, set `QUADTAIL_WORK` to its directory and run `sh validation/run.sh`.

## Independent tails and endpoint checks

[references.csv](references.csv) gives the method, natural log, base-10 log and precision agreement at every point.

- Equal weights use a single scaled chi-square tail.
- Even degrees of freedom give Erlang laws. Given rates λ and integer shapes, the transform of the sum is a rational function. The code expands it at each pole, inverts the resulting powers of `s + rate`, and sums the corresponding scaled Erlang survival functions at the threshold.
- For two overlapping arbitrary shapes, let `U = Y1 / (Y1 + Y2)` where the independent `Yi` are unit-scale gamma variables. The total and fraction are independent. Integrate the gamma survival at the conditional scale against the beta density of `U`. The change of variable in each half of the integral removes the endpoint singularity.
- For the observed ridge statistic, the transform of the survival function is `(1 - M(-s)) / s`, where `M` is the moment-generating function. The reference inverts the transform after an exponential tilt to keep the integral on scale.

The reference generator reruns every point at 55 and 85 decimal digits and requires the two log tails to agree within `1e-25`. The independent cross-checks include a two-exponential tail below ordinary floating-point range and a high-shape example checked by both residues and tilted Laplace inversion. See [make_references.py](make_references.py) and [check_references.py](check_references.py).

[accuracy.csv](accuracy.csv) gives pointwise errors as `abs(expm1(log_estimate - log_reference))`. It also records endpoint checks on the binary64 log scale and checks with a `2e-11` additive allowance. [endpoint_precision.csv](endpoint_precision.csv) compares each returned endpoint with the 35-digit log reference before rounding that reference to binary64. Exact arithmetic underlies the truncation bound. The software evaluates the terms and endpoints in binary64. A strict endpoint can miss an independent reference by roundoff, including the coincident endpoints for an exact equal-weight formula. The empirical allowance in this comparison is separate from the pointwise truncation target and provides no floating-point certificate.

Calls that exhaust the term budget still return their current interval. An empirical error below the requested target can coexist with `tolerance_met = FALSE` when the bound is too wide to justify stopping. [summary.csv](summary.csv)

## Stopping rules and other implementations

The same QuadTail evaluator uses the same budget and checkpoint schedule for the joint, omitted-mass and adjacent-term rules. The mass rule uses an exact count tail when available and a count Chernoff bound otherwise. The adjacent-term rule adds the option of a geometric bound when the factor controlling successive omitted terms is below one. [Technical derivation](../paper/truncation.md)

At `q = 600` for `2.9 chi-square(2) + 3 chi-square(2)`, the three rules use 22, 34 and 18 terms. At `q = 6000` for weights `(1.5, 2, 3)` and degrees `(20, 60, 140)`, the counts are 1,196, 1,486 and 1,486. The finite-grid results and elapsed times are in [paired_work.csv](paired_work.csv), with a separate [exact rational comparison](range_proof.csv) on a continuous threshold interval.

![Matched term counts and scalar elapsed times](performance.png)

The term count measures survival terms included in the partial sum. Bound evaluations can require extra work, including the first omitted term under the adjacent-term rule. R scalar timings include all work inside one call. A warm-up sets the repetition count, followed by three timed batches. The table gives the median per-call wall time. A zero wall-time reading is below the clock's resolution for the timed batch. The method order rotates between thresholds. [batch_timings.csv](batch_timings.csv) measures the same point set in one vector call and checks the results against scalar calls. [tilt_profile.csv](tilt_profile.csv) measures the inclusive CPU time sampled in `tilt_root`, a subset of the effort spent evaluating bounds. Timing and profiling depend on the host and load.

The external implementations use different work units and precision criteria. The table retains raw values, fault codes, reported errors, settings and diagnostics where provided. The `within_reference_target` column applies the same independent point-error threshold to every method. Their internal error outputs retain their individual meanings.

- Farebrother, direct Davies, and the `mgcv` Davies wrapper target absolute accuracy. The wrapper can fall back to a moment approximation, which is visible in its fault and diagnostics fields.
- The `gx2` main ray comparison requests log precision and uses a fixed 4,096-ray budget and seed when sampling. Dimension two uses the upstream deterministic quadrature. Dimensions three and four use explicitly forced sampling in the main grid. Two additional calls use the native adaptive rule on the four-dimensional near-equal example. That rule returns an accurate value at `q = 600` and a numeric zero at `q = 4500`. The sampled log branch returns a finite log at the latter point, with about 7.9% observed relative error.
- BACH uses its batch interface with `-e 8` and `-c 17`. Each timed call starts the executable and has a 5-second cap. The table marks timeouts and preserves returned zeros and absolute error reports. At `q = 4500` in the same example, BACH reports about `1.49e-78` with a zero error indicator. The reference has `log10(p) = -324.24374`.

The software versions, individual method contracts and source links are in [environment.txt](environment.txt) and [comparison-software.md](comparison-software.md).

## Longley ridge statistic and calibration

[The data script](get_data.R) reads the R-distributed public Longley regression benchmark, takes `Employed` as the response and standardizes the remaining columns. It uses the smallest squared singular value as the ridge penalty. With an intercept-only null and known independent Gaussian noise of standard deviation one in the response units, the centered ridge quadratic has weights `s²/(s² + penalty)`. Only derived quantities are written to this repository. [R dataset documentation](https://stat.ethz.ch/R-manual/R-devel/library/datasets/html/longley.html), [R license](https://www.r-project.org/Licenses/), [NIST benchmark provenance](https://www.itl.nist.gov/div898/strd/general/faq.html).

The observed statistic is `q = 183.81304` and the independent tail gives `log10(p) = -37.57566`. The 5% decision is to reject. At an illustrative cutoff of `1e-36` used to stress an extreme multiplicity scenario, the four-term interval straddles the cutoff. With a cap of 1,000, the interval clears the cutoff after 169 terms. Farebrother's returned point estimate would lead to a different decision at this illustrative cutoff. The data example assumes the Gaussian error scale for illustration. [ridge_decisions.csv](ridge_decisions.csv)

The fixed-design calibration uses 200,000 draws at seed 58013. The 5% rejection rate is 0.05031 with Monte Carlo standard error 0.000489. The exact binomial interval, 1% trial and calculated critical values are recorded in [ridge_calibration.csv](ridge_calibration.csv). This simulation measures calibration at ordinary levels. Independent numerical references check the deep tails.
