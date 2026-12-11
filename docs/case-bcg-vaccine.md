# BCG vaccine trials

Thirteen trials compared tuberculosis cases in people given the BCG vaccine
and in unvaccinated controls. A public health analyst pooling them may first
ask whether the trials disagree more than chance would explain.
[Original meta-analysis](https://doi.org/10.1001/jama.1994.03510330076038)

The effect in each trial is the log risk ratio of tuberculosis, vaccinated
over control. Its variance comes from the 2x2 counts. The test is the same
equal-weight heterogeneity test as in the [SAT coaching case](case-sat-coaching.md),
here on a medical outcome with larger trials.

## Prepare the input

Follow the [installation instructions](../README.md#install), then install
the data package: `install.packages("metadat")`. The trial counts ship as
`dat.bcg` in metadat 1.6-0 on CRAN under GPL (>= 2), read on 2026-12-11.
[metadat on CRAN](https://cran.r-project.org/package=metadat)
Save these lines as `prep.R` in an empty directory.

```r
d <- metadat::dat.bcg
y <- log(d$tpos / (d$tpos + d$tneg)) - log(d$cpos / (d$cpos + d$cneg))
v <- 1 / d$tpos - 1 / (d$tpos + d$tneg) + 1 / d$cpos - 1 / (d$cpos + d$cneg)
q <- sum((y - mean(y))^2)
w <- quadTail::quad_weights(kernel = diag(v), null_design = matrix(1, length(y), 1))
write.csv(data.frame(test_id = "bcg-vaccine", statistic = q,
                     weights = paste(sprintf("%.17g", w), collapse = ";")),
          "bcg-q.csv", row.names = FALSE)
```

## Run the test

```sh
Rscript --vanilla prep.R
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' bcg-q.csv
```

```csv
"test_id","p_upper","log_lower","log_upper","status","tolerance_met","precision_limited","log10_p_upper"
"bcg-vaccine",0.00684469253188153,-4.98428174287286,-4.98428173989464,converged,TRUE,FALSE,-2.16464605588738
```

## How to read it

The statistic is 5.78 on the squared log risk ratio scale, with 12 positive
weights. The p-value is about 0.0068, so the trials disagree more than
sampling error would explain. The lower and upper ends of the interval agree
to eight significant digits. The `davies()` and `imhof()` functions in the CompQuadForm
package both gave 0.0068446925117, inside the reported interval.

## What it cannot answer

The test says the effects differ. It does not say why. Trials farther from
the equator show larger benefits (correlation -0.55 between log risk ratio and
absolute latitude); testing that needs a meta-regression.
The p-value relies on the normal approximation for each log risk ratio and
treats the variances as fixed. It does not give the overall vaccine effect.
