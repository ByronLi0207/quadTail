# quadTail

Use this R package to recompute very small p-values for score or kernel tests when you have the observed statistic and the positive weights of its null distribution. It evaluates the upper tail of a weighted sum of independent central chi-square variables.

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

`quad_pvalue()` returns the midpoint of the probability interval. It warns if the truncation target (`rel_tol`, default 1e-8) was missed. For `numeric_limit` it warns and returns `NA` on either scale. Use `quad_tail()` to see the interval and status.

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

Output goes to standard output in input order. For very small tails, read `log_upper` first and check `status`, `tolerance_met` and `precision_limited`. A zero `p_upper` with a finite `log_upper`, as in the last row, means the probability-scale upper endpoint underflowed.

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

## Genotypes to p-values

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

## Limits

- Positive weights and central chi-squares only. Differences of chi-squares and noncentral terms are not covered.
- For the CSV row `wide_spectrum,10000,1;10;100,1`, the default budget gives `term_limit` with probability endpoints about 425-fold apart. Add `--max-terms 10000` to reach convergence in 7846 terms.

## More

- [docs/details.md](docs/details.md): return values, the method, the comparison runs against gx2, BACH and Farebrother, and related software.
- [paper/truncation.md](paper/truncation.md): the proof of the truncation bound.
- [Longley data and licensing](validation/README.md#longley-ridge-statistic-and-calibration) for the ridge example.
- Open `docs/index.html` from a local clone in a browser for a small illustration with fixed inputs.

## Tests

Clone the source repository to run its tests.

```sh
git clone https://github.com/ByronLi0207/quadTail.git
cd quadTail
make test check
```

This installs into a project-local library, runs the test scripts and then `R CMD check`. Bare `make` runs the source-package check.

MIT license.

Developed with AI coding assistants under the author's direction.
