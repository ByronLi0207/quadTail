# quadTail: Weighted chi-square upper tails

![Upper-tail estimates for two weighted chi-square variables against a closed-form reference](docs/hero.png)

<sub>Closed-form reference and measured package output. [Pointwise data](validation/demo_parity.csv) · [Offline interactive demo](docs/index.html) · [Longley ridge score test](#fixed-design-ridge-score-test) · [R source](R/quad_tail.R)</sub>

quadTail computes log right-tail intervals for positive weighted central chi-square sums and reports whether series truncation meets a relative error target. At <em>q</em> = 600, quadTail, native gx2 log-Ray and BACH each agree with the closed-form tail of 1.08 × 10<sup>−42</sup> to the tested relative target of 10<sup>−8</sup>, while Farebrother was run with an absolute target of 10<sup>−12</sup>. Call `quad_tail()` with the threshold, weights and degrees of freedom to get the log endpoints, stopping status and a separate precision diagnostic.

## Installation and use

From the repository root, install into a local R library and open R with that
library on its search path.

```sh
make install
R_LIBS_USER="$PWD/.work/library" R --vanilla
```

```r
library(quadTail)
quad_tail(q = c(600, 6000), weights = c(2.9, 3), df = 2)
quad_tail(q = 600, weights = c(2.9, 3), df = 2, max_terms = 4)
```

Use `?quad_tail` for arguments and return values. Use the log endpoints
directly when the probability underflows. `status` reports `converged`,
`term_limit`, `exact`, `split` or `numeric_limit`. For `exact`, the series was
unnecessary, for example with equal weights. For `split`, the series stopped
at the term limit or the scaling was out of range, and the interval comes
from bounds that leave out a smallest weight at most one sixteenth of the
next one. When the upper tail exceeds one half, the lower-tail series is
summed as well, so a tail such as 1 − 2.5 × 10<sup>−24</sup> keeps its digits. `tolerance_met` covers series
truncation and the endpoints are evaluated in double precision. Positive
finite thresholds with a normalized value below the normal double range or
at least $2^{26}$ return `numeric_limit` and the trivial probability
interval if no terms were evaluated and the split bounds do not apply. The `log_guard_lower` and
`log_guard_upper` fields widen the returned endpoints as a precision diagnostic.
`precision_limited` identifies when the log-scale reserve reaches the
requested error budget. The `roundoff_certified` flag applies to exact
support values and a one-weight chi-square with two degrees of freedom in
binary64 round-to-nearest. The example decision helper requires that flag
and returns undecided for diagnostic intervals.

## Method

For $Q=\sum_i w_i X_i$, where $X_i\sim\chi^2_{\nu_i}$ independently,
take $b=\min_i w_i$, $r_i=\nu_i/2$, $r=\sum_i r_i$ and
$p_i=1-b/w_i$. The positive mixture has a count $N$ with probability
generating function $G(v)=\prod_i ((1-p_i)/(1-p_iv))^{r_i}$ and
$Q\mid N=k\sim\mathrm{Gamma}(r+k,2b)$.

The log survival sum includes indices $0$ through $n-1$, defining
$L_n$. For $a,t\ge 0$ with $2bt<1$ and $v=e^a/(1-2bt)$ in the
domain of $G$, the omitted contribution satisfies

$$
R_n=P(N\ge n,\ Q>q)
\le \exp(-an-tq)(1-2bt)^{-r}G(v)=B_n.
$$

The exact-arithmetic interval is $[L_n,\min(1,L_n+B_n)]$. The bound
$B_n/L_n$ controls the relative truncation error and determines when
each threshold stops. The mass and adjacent-term rules use the same
coefficients and survival evaluator. The adjacent-term rule uses up to
four terms from integration by parts of the gamma integral and may
evaluate the first omitted term at a checkpoint. The tight variant checks
the first two omitted terms on the eligible log-concave domain, including
positive real Gamma shapes. The
[technical note](paper/truncation.md) derives the stopping rules and
documents when each comparison applies.

## Validation

The grid goes below 10<sup>−650</sup> and includes wide spectra that
exhaust the term budget. Exact binary64 input fields are shared by R and
the reference generators. The [high-precision endpoint audit](validation/endpoint_precision.csv)
compares the computed endpoints to 35-digit log references. The
[decision precision audit](validation/precision_audit.csv) independently
checks a near-limit weighted tail, two near-cutoff exponential cases and a
cutoff below the ordinary probability range.

At the highlighted threshold, the joint, mass, four-term ratio and tight
ratio rules include 22, 34, 18 and 18 terms. In the three-scale example at
$q = 6000$, the tight ratio rule meets the target at a cap of 2,550 terms
and the joint rule exhausts that budget. The [exact comparisons](validation/range_proof.csv)
include cases where joint stopping improves upon the simpler rules and
cases where the tight ratio improves upon joint stopping.

Read the [pointwise estimates, faults and measurements](validation/accuracy.csv)
and the [validation protocol](validation/README.md). The comparisons include
higher-precision independent references, CompQuadForm Farebrother and Davies,
mgcv Davies, gx2 Ruben and log-Ray, and BACH. The benchmark records each
implementation's settings and errors so the truncation target can be read
alongside the absolute tolerances and ray budgets of the comparison routines.
At the plotted threshold, native gx2 log-Ray and BACH both have measured
relative error below 10<sup>−8</sup>. The Farebrother gap is small on its
requested absolute scale. The [matched-accuracy timing table](validation/matched_accuracy_timing.csv)
pairs timings only where both methods meet the independent relative target.
[Ray variability](validation/ray_variability.csv) gives the separate
fixed-budget results across independent draws. The [accuracy–time sweep](validation/accuracy_sweep.png)
retains unmet targets and varies native term caps, ray counts, and BACH
relative targets with separate single-process and batch timings. The
[common-workload benchmark](validation/workload_latency.csv)
separates fresh process, loaded and batch timing scopes. The
[BACH precision regression](validation/bach_precision_regression.csv) tests 256 and
512 bits on identical inputs.

### Certified decisions

The installed R decision helper compares certified support or exponential
bounds with the cutoff. It also encloses the log of a binary64 probability
input. Use `log_alpha` when the cutoff is already in log space.

```r
source(system.file("examples", "decision-rule.R", package = "quadTail"))
interval_decision(quad_tail(6000, 3, df = 2), log_alpha = -400 * log(10))
```

For a weighted mixture, the optional [Arb verifier](validation/certify_tail.py)
computes a separate enclosure with arbitrary-precision ball arithmetic.
As one of the [review regressions](validation/tail_certificates.csv), the
following call resolves a cutoff close to the true tail. It reads
decimal or hexadecimal binary64 inputs and returns its decision with
outward-rounded endpoints.

```sh
.work/venv/bin/python validation/certify_tail.py \
  --q 1 --weights 1 240 --df 2 --log-alpha=-0.000443655672098
```

### Fixed-design ridge score test

The [Longley example](inst/examples/longley-ridge.R) centers the public
predictors and uses the eigenweights of a ridge smoother under independent
Gaussian errors with known variance. The installed R predicate abstains
for this mixture. For the observed statistic at a stress cutoff of
10<sup>−36</sup>, Arb is undecided with four terms and certifies rejection
with 256. [Certified checks](validation/tail_certificates.csv)

The two calibration simulations use [independent reference critical
values](validation/ridge_critical_references.csv). One draws weighted
chi-square variables, and the other generates full Gaussian responses,
centers and projects them and checks decisions against the reference
brackets. At 5%, the simulations rejected in 10,062 of 200,000 and 580 of
12,000 replicates, respectively. [Spectrum simulation](validation/ridge_calibration.csv)
· [Response simulation](validation/ridge_response_calibration.csv)

## Reproduction

```sh
make all
```

The full rebuild uses R 4.5.2, mgcv 1.9-3 and CPython 3.13.14.
It needs uv, make and a C/C++ toolchain for external baselines.
The locked validation environment includes python-flint 0.9.0. The [comparison setup](validation/setup-comparisons.sh) runs automatically.
It keeps libraries, downloads and package check outputs in `.work/`. The
[validation protocol](validation/README.md) lists the version pins, reference
methods and timing policies. `make check` runs the source-package check with
no validation-tool downloads. It stages only the package source files so
builds can run while a browser profile is active in `.work/`. With
pdfLaTeX on the path, run
`make CHECK_FLAGS= check` to include manual generation. Run `make test-build`
for the isolation regression and `make test-browser` for the offline
interface checks with local Chrome. The [R check workflow](.github/workflows/r-check.yml)
covers the 4.1 series and current release.

A rebuild rewrites the timing and profiling columns (every `*_ms` and `*_sec`
column, timed call counts, CPU shares, and the ratios and figures derived from
them) with values from the current machine. On the pinned toolchain every
accuracy column is reproduced exactly.

## Scope and prior work

The interval bounds omitted positive mixture terms in exact arithmetic.
The mixture guard is a floating-point diagnostic. The certified guarded
cases are marked explicitly in the output. Very wide spectra can exhaust the term budget, and the general coefficient
recurrence has quadratic time cost. The model requires independent central
chi-square variables and strictly positive weights.

- Ruben supplies the gamma mixture. The Farebrother wrapper in CompQuadForm
  takes the complement of a lower-tail series, and Davies uses
  characteristic-function inversion with a numerical accuracy setting.
  [Ruben](https://doi.org/10.1214/aoms/1177704580) · [Farebrother](https://search.r-project.org/CRAN/refmans/CompQuadForm/html/farebrother.html) · [Davies](https://search.r-project.org/CRAN/refmans/CompQuadForm/html/davies.html)
- gx2 provides direct survival summation and log-precision ray integration.
  BACH exposes a relative error goal for weighted sums of one-degree
  chi-square variables. [gx2 methods](https://arxiv.org/abs/2404.05062) · [BACH](https://github.com/haplotype/BACH)
- Related gamma-mixture work optimizes an omitted-mass exponential bound
  for a uniform absolute truncation criterion. QuadTail applies the joint
  count and tail event to pointwise relative stopping.
  [Gamma-mixture truncation analysis](https://arxiv.org/html/2611.08689v1#S3.SS3)

## License and citation

[MIT license](LICENSE.md) · [Citation metadata](CITATION.cff)
