# quadTail

Use this R package to recompute very small p-values for score or kernel tests when you have the observed statistic and the positive weights of its null distribution. It evaluates the upper tail of a weighted sum of independent central chi-square variables.

[Open the tail-bound demo](https://byronli0207.github.io/quadTail/).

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

## More commands

Install quadTail, then run the R calls after `library(quadTail)`.
Run the `Rscript` commands in a shell from the root of a local clone.

| Task | Command | Guide |
| --- | --- | --- |
| Read bounds and status | `quad_tail(30, c(3, 2, 1))` | [Bounds](docs/details.md#read-the-bounds-and-status) |
| Keep a p-value on the log scale | `quad_pvalue(6000, weights = c(2.9, 3), df = 2, log.p = TRUE)` | [R examples](docs/details.md#get-a-p-value-in-r) |
| Run the sample CSV | `Rscript --vanilla inst/scripts/quad-tail-batch.R examples/score-tests.csv` | [CSV format](docs/details.md#run-score-tests-from-a-csv) |
| Compare SAT coaching effects | `Rscript --vanilla inst/scripts/quad-tail-batch.R examples/coaching-q.csv` | [SAT coaching trials](docs/case-sat-coaching.md) |

In R, `quad_pvalue()` returns the midpoint of the p-value interval. The batch CSV reports the upper endpoint as `p_upper` and includes both endpoints on the log scale.

To recheck p-values from an earlier SKAT scan, [save the original scan files](docs/details.md#save-an-earlier-skat-scan), [export the saved scan](docs/details.md#export-a-saved-skat-scan), then [review it at the original cutoff](docs/details.md#review-at-the-original-scan-cutoff). [Run the saved-scan review in one command](docs/details.md#review-a-saved-skat-scan-in-one-command).

## Inputs and limits

Use positive weights for independent central chi-squares. See the [CSV format](docs/details.md#run-score-tests-from-a-csv) and [numerical limits](docs/details.md#read-the-bounds-and-status).

## Tests

From a local clone, run `make check` to check the source package and run its R tests.

## Method and data

- [Method, validation results, and comparisons](docs/details.md#method)
- [Proof of the truncation bound](paper/truncation.md)
- [Longley data and licensing](validation/README.md#longley-ridge-statistic-and-calibration) for the ridge example.

MIT license.

Developed with AI coding assistants under the author's direction.
