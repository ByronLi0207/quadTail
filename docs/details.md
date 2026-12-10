# quadTail: details

Return values, the method, the validation runs and related software.

## Get a p-value in R

[Install quadTail](../README.md#install), then run these examples in R.

```r
library(quadTail)

# p-value for an observed statistic of 30; weights 3, 2, 1 with one degree of freedom each
quad_pvalue(30, weights = c(3, 2, 1))
#> [1] 0.00386192

# far tail
quad_pvalue(600, weights = c(2.9, 3), df = 2)
#> [1] 1.081716e-42

# keep the result on the log scale to avoid underflow
quad_pvalue(6000, weights = c(2.9, 3), df = 2, log.p = TRUE)
#> [1] -996.5988
```

`quad_pvalue()` returns the midpoint of the probability interval. It warns if the truncation target (`rel_tol`, default 1e-8) was missed. For `numeric_limit` it warns and returns `NA` on either scale. Use `quad_tail()` to see the interval and status.

## Read the bounds and status

```r
quad_tail(c(600, 6000), weights = c(2.9, 3), df = 2)[, c("q", "log_lower", "log_upper", "terms", "status")]
#>      q  log_lower  log_upper terms    status
#> 1  600  -96.63003  -96.63003    22 converged
#> 2 6000 -996.59880 -996.59880    88 converged
```

| `status` | Meaning |
| --- | --- |
| `converged` | the series reached the requested truncation target |
| `exact` | no series was needed, for example with equal weights |
| `term_limit` | the term budget ran out before the truncation target was reached |
| `split` | the interval comes from bounds that leave out a very small weight |
| `numeric_limit` | the calculation could not resolve the tail in double precision |

`log_lower` and `log_upper` give the natural-log truncation interval in exact arithmetic, including when the budget runs out. For general mixtures, the `log_guard_*` columns widen that interval as a floating-point diagnostic. They do not certify coverage.

See `?quadTail::quad_tail` for all arguments and columns.

## Run score tests from a CSV

This example downloads [the sample CSV](../examples/score-tests.csv) and runs the installed script.

```sh
curl -fsSLo score-tests.csv https://raw.githubusercontent.com/ByronLi0207/quadTail/main/examples/score-tests.csv
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' score-tests.csv
```

```csv
"test_id","p_upper","log_lower","log_upper","status","tolerance_met","precision_limited"
"chr1_101000_131000",0.0551016706267581,-2.89857525171524,-2.89857524337804,converged,TRUE,FALSE
"chr2_212000_259000",0.023087154535959,-3.76847890273703,-3.76847889681901,converged,TRUE,FALSE
"chr3_311000_366000",0,-996.598802618338,-996.598802618052,converged,TRUE,FALSE
```

Use one test per line in a UTF-8 CSV with columns `test_id`, `statistic`, `weights` and optional `df`. A UTF-8 BOM and blank lines are allowed. Header capitalization and surrounding spaces are ignored. Extra named columns are allowed.

Separate weights or degrees of freedom with semicolons inside a field. Use one `df` or one per weight. Omit the `df` column to use 1 for every weight. Fill every required cell and every `df` cell when that column is present. Put fields with thousands separators in double quotes, as in `"6,000"`.

Output goes to standard output in input order. For very small tails, read `log_upper` first and check `status`, `tolerance_met` and `precision_limited`. A zero `p_upper` with a finite `log_upper`, as in the last row, means the probability-scale upper endpoint underflowed.

## See what happens at the numerical limit

For a result outside the numerical range, try this input.

```sh
printf '%s\n' 'test_id,statistic,weights' 'no_resolution,15,1e-10;1e-9;1e-8;1;2;3' > no-resolution.csv
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' no-resolution.csv
```

```csv
"test_id","p_upper","log_lower","log_upper","status","tolerance_met","precision_limited"
"no_resolution",NA,-Inf,0,numeric_limit,FALSE,TRUE
```

```text
No p-value for 1 test(s). See rows with status numeric_limit in the CSV output.
```

In R, `quad_pvalue(15, c(1e-10, 1e-9, 1e-8, 1, 2, 3))` prints `[1] NA` and warns that the numerical limit was reached.

If any row has status `numeric_limit`, the script writes the full CSV, prints the diagnostic to standard error and exits with code 2. Usage and input errors exit with code 1. Other results exit with code 0. Pass `--help` in place of the CSV path to list the inputs and options. Add `--details` to include the `terms` column. Prefix a path that starts with `-` with `./`.

## See the batch options

Run the help command by itself. Run the second command after downloading the sample CSV.

```sh
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --help
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --details score-tests.csv
```

## Raise the term budget

For the CSV row `wide_spectrum,10000,1;10;100,1`, the default budget gives `term_limit` with probability endpoints about 425-fold apart. Add `--max-terms 10000` to reach convergence in 7846 terms.

```sh
printf '%s\n' 'test_id,statistic,weights,df' 'wide_spectrum,10000,1;10;100,1' > wide-spectrum.csv
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' wide-spectrum.csv
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --max-terms 10000 --details wide-spectrum.csv
```

## Get p-values from genotypes

Run from the root of a local clone. The synthetic data use a Gaussian null model with an intercept, age and known residual variance 1. The two linked variants produce a zero eigenvalue that `quad_weights()` drops. Each retained weight has one degree of freedom.

```sh
Rscript --vanilla -e '
d <- read.csv("examples/genotype-score.csv")
x <- model.matrix(~ age, d)
g <- as.matrix(d[c("snp1", "snp2", "snp3")])
r <- lm.fit(x, d$trait)$residuals
q <- sum(crossprod(g, r)^2) / 1
w <- quadTail::quad_weights(design = g, null_design = x)
write.csv(data.frame(test_id = "region_1", log_p = quadTail::quad_pvalue(q, w, log.p = TRUE),
                     statistic = q, weights = paste(w, collapse = ";"), df = 1), row.names = FALSE)'
```

```csv
"test_id","log_p","statistic","weights","df"
"region_1",-1.92035063105068,8.98652759925984,"3.53143823323306;1.1284641556701",1
```

## See the tail plot

The plot shows an upper tail for a weighted sum of independent central chi-square variables.

Sums of this kind are the null distribution of many quadratic-form statistics, such as score and kernel tests. Algorithms that control absolute error cannot resolve a tail below their error target, which matters when a p-value is compared with a very small threshold or corrected for many tests.

![Log upper-tail probability against the threshold. quadTail follows the closed-form line down to 1e-64; Farebrother's method with a 1e-12 absolute target flattens near 1e-15.](hero.png)

The example is Q = 2.9χ²₂ + 3χ²₂, which has a closed form (black line). quadTail (blue) stays on it. Farebrother's algorithm run with an absolute target of 1e-12 (open circles) flattens near 1e-15.

Open [the demo page](index.html) from a local clone in a browser for a small illustration with fixed inputs.

## Run the tests

Clone the source repository to run its tests.

```sh
git clone https://github.com/ByronLi0207/quadTail.git
cd quadTail
make test check
```

This installs into a project-local library, runs the test scripts and then `R CMD check`. Bare `make` runs the source-package check.

## Local install and return values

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
truncation and the endpoints are evaluated in double precision. The
truncation interval applies in exact arithmetic even when the term limit
is reached. Positive finite thresholds with a normalized value below the normal double range or
at least $2^{26}$ return `numeric_limit` and the trivial probability
interval if no terms were evaluated and the split bounds do not apply.
`quad_pvalue()` returns `NA` for `numeric_limit` thresholds.
The `log_guard_lower` and `log_guard_upper` fields widen the returned
endpoints as a precision diagnostic.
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
[technical note](../paper/truncation.md) derives the stopping rules and
documents when each comparison applies.

## Validation

The grid goes below 10<sup>−650</sup> and includes wide spectra that
exhaust the term budget. Exact binary64 input fields are shared by R and
the reference generators. The [high-precision endpoint audit](../validation/endpoint_precision.csv)
compares the computed endpoints to 35-digit log references. The
[decision precision audit](../validation/precision_audit.csv) independently
checks a near-limit weighted tail, two near-cutoff exponential cases and a
cutoff below the ordinary probability range.

At the highlighted threshold, the joint, mass, four-term ratio and tight
ratio rules include 22, 34, 18 and 18 terms. In the three-scale example at
$q = 6000$, the tight ratio rule meets the target at a cap of 2,550 terms
and the joint rule exhausts that budget. The [exact comparisons](../validation/range_proof.csv)
include cases where joint stopping improves upon the simpler rules and
cases where the tight ratio improves upon joint stopping.

Read the [pointwise estimates, faults and measurements](../validation/accuracy.csv)
and the [validation protocol](../validation/README.md). The comparisons include
higher-precision independent references, CompQuadForm Farebrother and Davies,
mgcv Davies, gx2 Ruben and log-Ray, and BACH. The benchmark records each
implementation's settings and errors so the truncation target can be read
alongside the absolute tolerances and ray budgets of the comparison routines.
At the plotted threshold, native gx2 log-Ray and BACH both have measured
relative error below 10<sup>−8</sup>. The Farebrother gap is small on its
requested absolute scale. The [matched-accuracy timing table](../validation/matched_accuracy_timing.csv)
pairs timings only where both methods meet the independent relative target.
[Ray variability](../validation/ray_variability.csv) gives the separate
fixed-budget results across independent draws. The [accuracy–time sweep](../validation/accuracy_sweep.png)
retains unmet targets and varies native term caps, ray counts, and BACH
relative targets with separate single-process and batch timings. The
[common-workload benchmark](../validation/workload_latency.csv)
separates fresh process, loaded and batch timing scopes. The
[BACH precision regression](../validation/bach_precision_regression.csv) tests 256 and
512 bits on identical inputs.

### Certified decisions

The installed R decision helper compares certified support or exponential
bounds with the cutoff. It also encloses the log of a binary64 probability
input. Use `log_alpha` when the cutoff is already in log space.

```r
source(system.file("examples", "decision-rule.R", package = "quadTail"))
interval_decision(quad_tail(6000, 3, df = 2), log_alpha = -400 * log(10))
```

For a weighted mixture, the optional [Arb verifier](../validation/certify_tail.py)
computes a separate enclosure with arbitrary-precision ball arithmetic.
As one of the [review regressions](../validation/tail_certificates.csv), the
following call resolves a cutoff close to the true tail. It reads
decimal or hexadecimal binary64 inputs and returns its decision with
outward-rounded endpoints.

Run it from a local clone after setting up the [validation environment](#reproduction).

```sh
.work/venv/bin/python validation/certify_tail.py \
  --q 1 --weights 1 240 --df 2 --log-alpha=-0.000443655672098
```

### Fixed-design ridge score test

The [Longley example](../inst/examples/longley-ridge.R) centers the public
predictors and uses the eigenweights of a ridge smoother under independent
Gaussian errors with known variance. The installed R predicate abstains
for this mixture. For the observed statistic at a stress cutoff of
10<sup>−36</sup>, Arb is undecided with four terms and certifies rejection
with 256. [Certified checks](../validation/tail_certificates.csv)

The two calibration simulations use [independent reference critical
values](../validation/ridge_critical_references.csv). One draws weighted
chi-square variables, and the other generates full Gaussian responses,
centers and projects them and checks decisions against the reference
brackets. At 5%, the simulations rejected in 10,062 of 200,000 and 580 of
12,000 replicates, respectively. [Spectrum simulation](../validation/ridge_calibration.csv)
· [Response simulation](../validation/ridge_response_calibration.csv)

## Reproduction

```sh
make all
```

Bare `make` runs the source-package check. The explicit rebuild above
updates the validation tables and the demonstration files in the source tree.
It uses R 4.5.2, mgcv 1.9-3 and CPython 3.13.14.
It needs uv, make and a C/C++ toolchain for external baselines.
The locked validation environment includes python-flint 0.9.0. The [comparison setup](../validation/setup-comparisons.sh) runs automatically.
It keeps libraries, downloads and package check outputs in `.work/`. The
[validation protocol](../validation/README.md) lists the version pins, reference
methods and timing policies. `make check` runs the source-package check with
no validation-tool downloads. It stages only the package source files so
builds can run while a browser profile is active in `.work/`. With
pdfLaTeX on the path, run `make CHECK_FLAGS= check` to include manual
generation. Run `make test-browser` for the offline interface checks with
local Chrome. After `make install`, compare the existing demonstration data
with fresh R results using
`R_LIBS_USER="$PWD/.work/library" Rscript --vanilla validation/build_presentation.R --verify`.
The [R check workflow](../.github/workflows/r-check.yml) covers R 4.1.3
and the current release. On release it also runs the CSV example with the installed package.

A rebuild rewrites the timing columns (every `*_ms` and `*_sec`
column, timed call counts, and the ratios and figures derived from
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
