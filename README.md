# quadTail

An R package for the upper tail P(Q > q) of a weighted sum of independent chi-square variables, Q = w₁X₁ + … + wₖXₖ with positive weights. It works on the log scale, so it gives usable values far into the tail, and it reports a bound on its own truncation error.

Sums of this kind are the null distribution of many quadratic-form statistics, such as score and kernel tests. Algorithms that control absolute error cannot resolve a tail below their error target, which matters when a p-value is compared with a very small threshold or corrected for many tests.

![Log upper-tail probability against the threshold. quadTail follows the closed-form line down to 1e-64; Farebrother's method with a 1e-12 absolute target flattens near 1e-15.](docs/hero.png)

The example is Q = 2.9χ²₂ + 3χ²₂, which has a closed form (black line). quadTail (blue) stays on it. Farebrother's algorithm run with an absolute target of 1e-12 (open circles) flattens near 1e-15.

## Install

```r
if (!requireNamespace("remotes", quietly = TRUE)) {
    install.packages("remotes", repos = "https://cloud.r-project.org")
}
remotes::install_github("ByronLi0207/quadTail")
```

Needs R 4.1 or newer. The package uses base R only.

## Use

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

`quad_pvalue()` returns the midpoint of the probability interval. It warns if the requested relative error (`rel_tol`, default 1e-8) was not reached. `quad_tail()` returns the bounds and status.

```r
quad_tail(c(600, 6000), weights = c(2.9, 3), df = 2)[, c("q", "log_lower", "log_upper", "terms", "status")]
#>      q  log_lower  log_upper terms    status
#> 1  600  -96.63003  -96.63003    22 converged
#> 2 6000 -996.59880 -996.59880    88 converged
```

| `status` | Meaning |
| --- | --- |
| `converged` | the series reached the requested relative error |
| `exact` | no series was needed, for example with equal weights |
| `term_limit` | `max_terms` was reached first; the interval is still valid but wider |
| `split` | the interval comes from bounds that leave out a very small weight |
| `numeric_limit` | the threshold is outside the range the series can be evaluated at |

See `?quadTail::quad_tail` for all arguments and columns.

## Batch score tests from CSV

This example downloads [the sample CSV](examples/score-tests.csv) and runs the installed script.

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

Output goes to standard output in input order. `p_upper` is the probability-scale upper endpoint and can underflow to zero. Use `log_upper` for small tails and check `tolerance_met` and `precision_limited` before using an endpoint.

## Limits

- Positive weights and central chi-squares only. Differences of chi-squares and noncentral terms are not covered.
- The series needs more terms when the weights differ by large ratios. Check `status`, or raise `max_terms`.
- The reported bound is for series truncation in exact arithmetic. Rounding error is reported separately in the `roundoff_guard` and `log_guard_*` columns.

## More

- [docs/details.md](docs/details.md): return values, the method, the comparison runs against gx2, BACH and Farebrother, and related software.
- [paper/truncation.md](paper/truncation.md): the proof of the truncation bound.
- [docs/index.html](docs/index.html): a small page that plots the comparison; it runs from a local copy.

## Tests

Clone the source repository to run its tests.

```sh
git clone https://github.com/ByronLi0207/quadTail.git
cd quadTail
make test check
```

This installs into a project-local library, runs the test scripts and then `R CMD check`.

MIT license.

Developed with AI coding assistants under the author's direction.
