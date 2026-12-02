# Numerical validation

The stress grid has 77 threshold evaluations across equal weights, nearly equal weights, width ratios up to 3,000, high rank, fractional degrees of freedom, and a public fixed-design ridge statistic. The smallest reference has `log10(p) = -650.788510`. Each point lists its exact binary64 inputs, a fixed mixture term cap, and a relative truncation target of `1e-8`. The grid is a collection of test cases. Its fraction of passes describes these inputs and caps.

From the repository root, `make all` regenerates this evidence using the locked comparison environment. For an existing installation and comparison environment, set `QUADTAIL_WORK` to its directory and run `sh validation/run.sh`.

## Independent tails and endpoint checks

[references.csv](references.csv) gives the method, natural log, base-10 log and precision agreement at every point.

- Equal weights use a single scaled chi-square tail.
- Even degrees of freedom give Erlang laws. Given rates λ and integer shapes, the transform of the sum is a rational function. The code expands it at each pole, inverts the resulting powers of `s + rate`, and sums the corresponding scaled Erlang survival functions at the threshold.
- For two overlapping arbitrary shapes, let `U = Y1 / (Y1 + Y2)` where the independent `Yi` are unit-scale gamma variables. The total and fraction are independent. Integrate the gamma survival at the conditional scale against the beta density of `U`. The change of variable in each half of the integral removes the endpoint singularity.
- For the observed ridge statistic, the transform of the survival function is `(1 - M(-s)) / s`, where `M` is the moment-generating function. The reference inverts the transform after an exponential tilt to keep the integral on scale.

The reference generator reruns every point at 55 and 85 decimal digits and requires the two log tails to agree within `1e-25`. The independent cross-checks include a two-exponential tail below ordinary floating-point range and a high-shape example checked by both residues and tilted Laplace inversion. See [make_references.py](make_references.py) and [check_references.py](check_references.py).

[accuracy.csv](accuracy.csv) gives pointwise errors as `abs(expm1(log_estimate - log_reference))`. [endpoint_precision.csv](endpoint_precision.csv) compares raw and empirically guarded endpoints with the 35-digit log reference before rounding that reference to binary64. It also records the original raw-endpoint comparison with a `2e-11` additive allowance on the natural-log scale. Exact arithmetic underlies the truncation bound. The software evaluates the terms and endpoints in binary64. A strict endpoint can miss an independent reference by roundoff, including the coincident endpoints for an exact equal-weight formula. The empirical guard and the validation allowance are distinct from the pointwise truncation target. [Independent precision audit](precision_audit.csv)

Calls that exhaust the term budget still return their current interval. An empirical error below the requested target can coexist with `tolerance_met = FALSE` when the bound is too wide to justify stopping. [summary.csv](summary.csv)

## Stopping rules and other implementations

The same QuadTail evaluator uses the same budget and checkpoint schedule for the joint, omitted-mass and two adjacent-term rules. The mass rule uses an exact count tail when available and a count Chernoff bound otherwise. The adjacent rules add geometric bounds. When the active coefficient shapes and the total Gamma shape meet the stated conditions, `ratio_tight` evaluates the ratio of the first two omitted terms and bounds all successive ratios by it. Outside that domain it uses the four-term bound when available. [Technical derivation](../paper/truncation.md)

At `q = 600` for `2.9 chi-square(2) + 3 chi-square(2)`, joint, mass, four-term adjacent and tight adjacent use 22, 34, 18 and 18 terms. At `q = 6000` for weights `(1, 2, 4)` and degrees `(2, 2, 2)`, their counts are 2,651, 2,850, 2,850 and 2,651 under the default checkpoints. At a cap of 2,550, only the tight adjacent rule among these four reaches the requested tolerance. [Paired grid measurements](paired_work.csv), [exact rational comparisons](range_proof.csv)

![Matched term counts and scalar elapsed times](performance.png)

The term count measures survival terms included in the partial sum. Bound evaluations can require extra work, including the first omitted term under the adjacent-term rule. R scalar timings include all work inside one call. A warm-up sets the repetition count, followed by three timed batches. The table gives the median per-call wall time. A zero wall-time reading is below the clock's resolution for the timed batch. The method order rotates between thresholds. [batch_timings.csv](batch_timings.csv) measures the same point set in one vector call and checks the results against scalar calls. [tilt_profile.csv](tilt_profile.csv) measures the inclusive CPU time sampled in `tilt_root`, a subset of the effort spent evaluating bounds. Timing and profiling depend on the host and load.

The external implementations use different work units and precision criteria. The table retains raw values, fault codes, reported errors, settings and diagnostics where provided. The `within_reference_target` column applies the same independent point-error threshold to every method. Their internal error outputs retain their individual meanings.

[Matched timing rows](matched_accuracy_timing.csv) record scalar wall times on identical inputs when both methods produced independently measured relative error at most `1e-8` and returned a usable status. The sampled method must meet the target on every recorded seed to qualify. [Matched timing summary](matched_accuracy_summary.csv) reports the number of eligible pairs and their median elapsed times per competitor. The qualified sets differ across competitors. Read the elapsed times with the counts and settings.

The budget sweep keeps all results on three fixed inputs, including reached term caps, zeros and failed calls. It varies each native method's cap at a truncation target of `1e-12`, and varies sampled rays from 256 to 65,536 with 16 unique seeds per input and ray budget. The figure displays median relative error against median elapsed time, with sampled extrema shown by bars. The table retains the exact settings and independently verified counts at relative error `1e-8`. [Sweep inputs](sweep_workloads.csv), [all runs](accuracy_sweep.csv), [summary](accuracy_sweep_summary.csv)

![Observed error and wall time across term caps, ray counts, and BACH requests](accuracy_sweep.png)

BACH is swept over requested relative targets of `1e-4`, `1e-8` and `1e-12`. The single mode launches one process per point. The batch mode sends the same three inputs to one process and divides its whole elapsed time by three for the figure. The comparison measures the workflow cost of process reuse, including launch and library initialization. The elapsed-time difference can also include internal batch effects. [Whole-process timing](bach_process_timings.csv)

- Farebrother, direct Davies, and the `mgcv` Davies wrapper target absolute accuracy. The wrapper can fall back to a moment approximation, which is visible in its fault and diagnostics fields.
- The `gx2_log_ray_auto` rows use native deterministic ray integration through dimension four, with default quadrature tolerances and an 8-second per-call cap. The `gx2_log_ray` rows use a 4,096-ray budget on each of eight distinct fixed seeds per point. Each point has its own seed stream. Sampling is the native algorithm above dimension four and a forced mode at lower dimensions. The accuracy table reports the preselected first seed and median time across all eight seeds. It retains seed 58013 at the `q = 600` pilot point. At that point native deterministic integration agrees to about `6e-10` relative error, and sampled errors range from 0.156% to 2.63%. The native branch returns zero at `q = 4500`. The sampled branch returns finite logs with relative errors from 0.212% to 8.91% across seeds. [Individual ray calls](ray_replicates.csv), [seed variability](ray_variability.csv)
- BACH uses its batch interface with `-e 8` and `-c 17`. Each timed call starts the executable and has a 5-second cap. The table marks timeouts and preserves returned zeros and absolute error reports. At `q = 4500` in the same example, BACH reports about `1.49e-78` with a zero error indicator. The reference has `log10(p) = -324.24374`.

The software versions, individual method contracts and source links are in [environment.txt](environment.txt) and [comparison-software.md](comparison-software.md).

## Longley ridge statistic and calibration

[The data script](get_data.R) reads the R-distributed public Longley regression benchmark, takes `Employed` as the response and standardizes the remaining columns. It uses the smallest squared singular value as the ridge penalty. With an intercept-only null and known independent Gaussian noise of standard deviation one in the response units, the centered ridge quadratic has weights `s²/(s² + penalty)`. Only derived quantities are written to this repository. [R dataset documentation](https://stat.ethz.ch/R-manual/R-devel/library/datasets/html/longley.html), [R license](https://www.r-project.org/Licenses/), [NIST benchmark provenance](https://www.itl.nist.gov/div898/strd/general/faq.html).

The observed statistic is `q = 183.81304` and the independent tail gives `log10(p) = -37.57566`. The 5% decision is to reject. At the illustrative cutoff `1e-36`, the four-term interval straddles the cutoff. With a cap of 1,000, the interval clears the cutoff after 169 terms. The shared decision helper applies the `p <= alpha` convention to the guarded log endpoints and leaves near-cutoff cases unresolved. Callers can supply a log cutoff directly when an ordinary probability would underflow.

The external rows record the raw comparisons and their limitations. Davies returns numerical zeros here and Farebrother returns a value below its own requested absolute accuracy. Both leave the illustrative decision unresolved under the recorded diagnostic rule. A reported absolute target can support a provisional estimate comparison when the result is positive, above the target, and separated from the cutoff by more than that target. Other external results are included as numerical comparisons. The Gaussian error scale is assumed for illustration. [Decision rows](ridge_decisions.csv), [boundary and zero regressions](check_decisions.R)

The original spectrum-only calibration uses 200,000 draws at seed 58013. At 5% it rejects 10,062 times, giving a rate of 0.05031 with Monte Carlo standard error 0.000489. The separate end-to-end experiment draws 12,000 Gaussian response vectors at seed 904231, removes the fitted intercept by centering each vector, projects through the fixed design, evaluates the resulting scores with QuadTail and calls the installed decision helper. At 5% it rejects 580 times and leaves zero unresolved, with Monte Carlo standard error 0.00196. The projected and direct dense-matrix quadratic forms agree within `1.43e-14`.

Both tables report the exact binomial interval and whether it includes the nominal level. Sampling variation can produce an interval that misses the nominal level even under the simulated null. The regression checks exercise this reporting case without treating noncoverage as a build failure. Deep tails use independent numerical reference calculations.
[Spectrum simulation](ridge_calibration.csv), [response-to-decision simulation](ridge_response_calibration.csv), [calibration regressions](check_ridge_calibration.R)
