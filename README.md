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
Use `quad_tail()` to see the interval and whether the truncation target was met.

## More commands

Run the R calls after `library(quadTail)`. Run the sample CSV command after installation, in a shell with `curl` and `Rscript`. Run the SKAT export, cutoff review, and SAT commands from the root of a local clone with quadTail installed. The SKAT export also needs SKAT.

| Task | Command | Guide |
| --- | --- | --- |
| Keep a tiny p-value on the log scale | `quad_pvalue(6000, weights = c(2.9, 3), df = 2, log.p = TRUE)` | [R examples](docs/details.md#get-a-p-value-in-r) |
| Read the bounds and status | `quad_tail(c(600, 6000), weights = c(2.9, 3), df = 2)[, c("q", "log_lower", "log_upper", "terms", "status")]` | [Bounds and status](docs/details.md#read-the-bounds-and-status) |
| Run the sample CSV | `curl -fsSL -o quadtail-sample.csv https://raw.githubusercontent.com/ByronLi0207/quadTail/main/examples/score-tests.csv && Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' quadtail-sample.csv` | [CSV format and output](docs/details.md#run-score-tests-from-a-csv) |
| Export the sample continuous SKAT tests | `Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --skat-export examples/skat/phenotypes.csv examples/skat/dosages.csv examples/skat/variants.csv skat-input.csv --trait LDL_C_mg_dL --unit mg/dL --covariates age_years,sex --factors sex` | [SKAT export and review](docs/details.md#export-and-review-continuous-skat-tests) |
| Review tests at the original scan cutoff | `Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' examples/skat-review-batch.csv > review-tail.csv && Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --review --markdown examples/skat-review-batch.csv review-tail.csv review-handoff.md --cutoff 2.5e-6` | [Review at the original scan cutoff](docs/details.md#review-at-the-original-scan-cutoff) |
| Compare SAT coaching effects across trials | `Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' examples/coaching-q.csv` | [SAT coaching trials](docs/case-sat-coaching.md) |
| Check an exponential tail against a log cutoff | `source(system.file("examples", "decision-rule.R", package = "quadTail", mustWork = TRUE)); interval_decision(quad_tail(6000, 3, df = 2), log_alpha = -400 * log(10))` | [Certified decisions](docs/details.md#certified-decisions) |

## Inputs

- In R, give the observed statistic and the positive null weights.
- Use one degree of freedom per weight by default. Supply one `df` or one per weight.
- In a UTF-8 CSV, use one row per test and include `test_id`, `statistic`, and `weights`.
- Separate weights and optional `df` values with semicolons. See the [CSV format](docs/details.md#run-score-tests-from-a-csv).
- Use a decimal point in CSV numbers. Quote fields with thousands separators, as in `"6,000"`.
- Change the units of the statistic and all weights together before conversion if a positive input is below the normal double range. See [bounds and status](docs/details.md#read-the-bounds-and-status).

## Limits

- Positive weights and central chi-squares only. Differences of chi-squares and noncentral terms are not covered.
- The chi-square variables must be independent.
- A wide spread of weights can exhaust the term budget.
- The truncation bounds apply in exact arithmetic. The floating-point guard is a diagnostic for general mixtures.
- A tail can underflow on the probability scale. Read the log endpoints for very small p-values.
- For `numeric_limit`, `quad_pvalue()` warns and returns `NA` on either scale.

## Tests

From a local clone, run `make check` to check the source package and run its R tests.

## Method and data

- [Method, validation results, and comparisons](docs/details.md#method)
- [Proof of the truncation bound](paper/truncation.md)
- [Longley data and licensing](validation/README.md#longley-ridge-statistic-and-calibration) for the ridge example.

MIT license.

Developed with AI coding assistants under the author's direction.
