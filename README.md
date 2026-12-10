# quadTail

Use this R package to recompute very small p-values for score or kernel tests when you have the observed statistic and the positive weights of its null distribution. It evaluates the upper tail of a weighted sum of independent central chi-square variables.

![Log upper-tail probability against the threshold. quadTail follows the closed-form line down to 1e-64; Farebrother's method with a 1e-12 absolute target flattens near 1e-15.](docs/hero.png)

## Install

```r
if (!requireNamespace("remotes", quietly = TRUE)) {
    install.packages("remotes", repos = "https://cloud.r-project.org")
}
remotes::install_github("ByronLi0207/quadTail")
```

Needs R 4.1 or newer. The package uses base R only.

## Get a p-value in R

```r
library(quadTail)

# p-value for an observed statistic of 30; weights 3, 2, 1 with one degree of freedom each
quad_pvalue(30, weights = c(3, 2, 1))
#> [1] 0.00386192
```

A statistic of 30 or greater has a probability of about 0.00386 under this null distribution.
The result is the midpoint of the probability interval.
Use `quad_tail()` to see the interval and whether the requested tolerance was met.

## More commands

The batch commands below run from the root of a local clone after the R package is installed.
The guide also shows how to run the installed script from any directory.

| Task | Command | Guide |
| --- | --- | --- |
| Get a p-value far into the tail | `quad_pvalue(600, weights = c(2.9, 3), df = 2)` | [R examples](docs/details.md#get-a-p-value-in-r) |
| Keep a tiny p-value on the log scale | `quad_pvalue(6000, weights = c(2.9, 3), df = 2, log.p = TRUE)` | [R examples](docs/details.md#get-a-p-value-in-r) |
| Read the bounds at a given truncation tolerance | `quad_tail(c(600, 6000), weights = c(2.9, 3), df = 2, rel_tol = 1e-8)` | [Bounds and status](docs/details.md#read-the-bounds-and-status) |
| Look up the R arguments and return values | `?quadTail::quad_tail` | [Bounds and status](docs/details.md#read-the-bounds-and-status) |
| Download the sample CSV | `curl -fsSLo score-tests.csv https://raw.githubusercontent.com/ByronLi0207/quadTail/main/examples/score-tests.csv` | [Sample download](docs/details.md#run-score-tests-from-a-csv) |
| Run score tests from a CSV | `Rscript --vanilla inst/scripts/quad-tail-batch.R examples/score-tests.csv` | [CSV output](docs/details.md#run-score-tests-from-a-csv) |
| Create a CSV that hits the numerical limit | `printf '%s\n' 'test_id,statistic,weights' 'no_resolution,15,1e-10;1e-9;1e-8;1;2;3' > no-resolution.csv` | [Example input](docs/details.md#see-what-happens-at-the-numerical-limit) |
| Check the batch result at the numerical limit | `Rscript --vanilla inst/scripts/quad-tail-batch.R no-resolution.csv` | [Batch output and exit codes](docs/details.md#see-what-happens-at-the-numerical-limit) |
| See the R warning at the numerical limit | `quad_pvalue(15, c(1e-10, 1e-9, 1e-8, 1, 2, 3))` | [R warning](docs/details.md#see-what-happens-at-the-numerical-limit) |
| List the batch options | `Rscript --vanilla inst/scripts/quad-tail-batch.R --help` | [Batch options](docs/details.md#see-the-batch-options) |
| Show how many terms were used | `Rscript --vanilla inst/scripts/quad-tail-batch.R --details examples/score-tests.csv` | [Batch options](docs/details.md#see-the-batch-options) |
| Retry with a larger term budget | `Rscript --vanilla inst/scripts/quad-tail-batch.R --max-terms 10000 --details wide-spectrum.csv` | [Wide spectrum example](docs/details.md#raise-the-term-budget) |
| Convert genotypes to weights and get a p-value | `quad_weights(design = g, null_design = x)` | [Genotype example](docs/details.md#get-p-values-from-genotypes) |
| Install into a local R library | `make install` | [Local install](docs/details.md#local-install-and-return-values) |
| Check a cutoff on the log scale | `interval_decision(quad_tail(6000, 3, df = 2), log_alpha = -400 * log(10))` | [Certified decisions](docs/details.md#certified-decisions) |
| View the fixed-input demo | Open `docs/index.html` in a browser | [Plot and demo](docs/details.md#see-the-tail-plot) |
| Check the source package | `make` | [Test setup](docs/details.md#run-the-tests) |
| Rebuild the validation results | `make all` | [Reproduction steps](docs/details.md#reproduction) |

## Inputs

- In R, give the observed statistic and the positive null weights.
- Use one degree of freedom per weight by default. Supply one `df` or one per weight.
- In a UTF-8 CSV, use one row per test and include `test_id`, `statistic`, and `weights`.
- Separate weights and optional `df` values with semicolons. See the [CSV format](docs/details.md#run-score-tests-from-a-csv).

## Limits

- Positive weights and central chi-squares only. Differences of chi-squares and noncentral terms are not covered.
- The chi-square variables must be independent.
- A wide spread of weights can exhaust the term budget.
- The truncation bounds apply in exact arithmetic. The floating-point guard is a diagnostic for general mixtures.
- A tail can underflow on the probability scale. Read the log endpoints for very small p-values.
- For `numeric_limit`, `quad_pvalue()` warns and returns `NA` on either scale.

## Tests

From a local clone, run `make test check`.
This runs the R test scripts and checks the source package.

## Method and data

- [Method, validation results, and comparisons](docs/details.md#method)
- [Proof of the truncation bound](paper/truncation.md)
- [Longley data and licensing](validation/README.md#longley-ridge-statistic-and-calibration) for the ridge example.

MIT license.

Developed with AI coding assistants under the author's direction.
