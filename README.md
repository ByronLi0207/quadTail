# quadTail: Weighted chi-square upper tails

![Upper-tail estimates for two weighted chi-square variables against a closed-form reference](docs/hero.png)

<sub>Closed-form reference and measured package output. [Pointwise data](validation/demo_parity.csv) · [Offline interactive demo](docs/index.html) · [R source](R/quad_tail.R)</sub>

quadTail computes log right-tail intervals for positive weighted central chi-square sums and reports whether series truncation meets a relative error target. Here the closed-form probability is 1.08 × 10<sup>−42</sup>, and the joint rule meets a relative truncation target of 10<sup>−8</sup> in 22 terms, while Farebrother returns 1.89 × 10<sup>−15</sup> at a requested absolute accuracy of 10<sup>−12</sup>. Pass a threshold, weights and degrees of freedom to `quad_tail()` and read the two log endpoints together with the stopping status.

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
`term_limit`, `exact` or `numeric_limit`. For `exact`, the series was
unnecessary, for example with equal weights. `tolerance_met` covers series
truncation and the endpoints are evaluated in double precision. Positive
finite thresholds with a normalized value below the normal double range or
at least $2^{26}$ return `numeric_limit` and the trivial probability
interval if no terms were evaluated.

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
evaluate the first omitted term at a checkpoint. The [technical note](paper/truncation.md)
derives all three rules, explains the optimizer, and proves examples
where either the joint rule or the tighter ratio rule wins.

## Validation

The joint, mass and ratio rules met the relative truncation target at 65,
64 and 67 of 77 reference points, respectively. The grid goes below
10<sup>−650</sup> and includes wide spectra
that exhaust the term budget. The pointwise data report raw endpoint
comparisons and comparisons with a stated floating-point slack. The
[high-precision endpoint audit](validation/endpoint_precision.csv) uses
the 35-digit log references without rounding them to binary64.

At the threshold in the main figure, joint, mass and ratio stopping
include 22, 34 and 18 terms, respectively. At the high-shape stress point,
a cap of 1,168 terms is enough for the tightened ratio rule, while the joint
rule needs a larger budget. With a different three-scale spectrum, joint
stopping meets the target at 2,651 terms, while both alternatives exceed
that budget. The [exact comparisons](validation/range_proof.csv) certify both term budgets. The [performance figure](validation/performance.png)
and [paired benchmark](validation/paired_work.csv) show how the elapsed
cost changes across spectra and thresholds.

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
fixed-budget results across independent draws.

### Fixed-design ridge score test

The [Longley example](inst/examples/longley-ridge.R) centers the public predictors
and uses the eigenweights of a ridge smoother under independent Gaussian errors
with known variance. At a stress cutoff of
10<sup>−36</sup>, the four-term interval straddles the cutoff and the
tightened interval lies entirely below it. For the external methods, a zero,
an unreliable exit or a value near an absolute accuracy limit is left
undecided. The interval decision uses the convention $p\le\alpha$. The
[decision cases](validation/ridge_decisions.csv) record both endpoints
and the comparator statuses. At the ordinary 5% level, the
[null simulation](validation/ridge_calibration.csv) rejected in 10,062
of 200,000 replicates, with Monte Carlo standard error 0.00049.

## Reproduction

```sh
make all
```

The full rebuild uses R, a pinned Python environment managed by uv, a C/C++
toolchain for the external baselines, and the [comparison setup](validation/setup-comparisons.sh).
It keeps libraries, downloads and package check outputs in `.work/`. The
[validation protocol](validation/README.md) lists the version pins, reference
methods and timing policies. `make check` runs the source-package check with
no validation-tool downloads. It stages only the package source files so
builds can run while a browser profile is active in `.work/`. With
pdfLaTeX on the path, run
`make CHECK_FLAGS= check` to include manual generation.

## Scope and prior work

The interval bounds omitted positive mixture terms in exact arithmetic.
The finite-precision endpoints have no outward rounding guarantee. Very
wide spectra can exhaust the term budget, and the general coefficient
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
