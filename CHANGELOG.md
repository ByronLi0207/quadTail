# quadTail 0.1.4

- Sum the lower-tail series as well when the upper tail exceeds one half.
  Tails within 1e-20 of one are now resolved. The upper-tail series alone
  returned an error of 1e-14 to 1e-11 in the log tail for such inputs without
  a precision flag.
- Add split bounds for rows that stop at the term limit or fall outside the
  scaling range when the smallest weight is at most one sixteenth of the
  next one. For `q = 1000` and weights `(1, 100, 10000)` the probability
  interval changes from [0.348, 1] to [0.9608, 0.9618]. The new status is
  `split`.
- Include an estimate of accumulated coefficient rounding in the reserve,
  using the measured defect of the coefficient total where it is observable.
  On 741 closed-form stress cases every widened interval now contains the
  reference. The previous release missed it in 70.
- Recognize one scale with two total degrees of freedom as exponential after
  pooling, so equal weights entered separately get the same certificate.
- Compare decisions from the widened interval with the independent critical
  values in the ridge simulation. Parse stored 17-digit decimals exactly in
  the presentation build. Keep the target line of the demo's bound chart
  fixed across rules.

# quadTail 0.1.3

- Restrict the example's decisions to certified endpoints. Add a separate
  Arb verifier for weighted mixtures and resolve the false-rejection fixtures.
- Extend tight adjacent stopping to eligible real Gamma shapes.
- Match reference inputs by exact binary64 bytes. Add BACH precision
  comparisons, common-workload latency and independent ridge critical values.
- Round displayed interval endpoints outward, expose the budget effect,
  and check the interface at 320 pixels.
- Add build and browser regression targets and a minimum-R CI job.

# quadTail 0.1.2

- Document that a rebuild rewrites machine-dependent timing columns while
  accuracy columns are reproduced exactly, and build under a UTF-8 locale so
  the package installs from non-ASCII paths in a C-locale shell.
- Separate truncation status from a log-scale precision reserve and certify
  guarded intervals for exact support and the single exponential law.
- Guard near-cutoff decisions and accept a log cutoff below probability
  range in the installed example.
- Add a tight adjacent-term rule on the proven log-concave domain.
- Compare accuracy across computational budgets and independently simulate
  the ridge response-to-decision workflow.
- Render the analytic reference curve continuously and resolve relative
  work directories before staging a package build.

# quadTail 0.1.1

- Flag normalized thresholds outside the supported numerical range and
  unrepresentable shape or scale parameters as numeric limits.
- Tighten the adjacent-term bound using up to four gamma survival terms.
- Align the Longley interval decision convention and preserve unreliable
  baseline exits as undecided at the stress cutoff.
- Report matched-accuracy comparisons and fixed-budget ray variability.
- Isolate source package builds from browser profiles and work files.
- Improve the mobile demo and render figures with the documented template.

# quadTail 0.1.0

- Add vectorized log upper-tail evaluation for independent, positive weighted
  central chi-square sums.
- Return the truncation interval, relative bound, number of terms and status
  at every threshold.
- Provide three stopping rules, independent pointwise reference comparisons,
  a fixed-design ridge example and an offline demonstration.
