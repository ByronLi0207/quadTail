# SAT coaching trials

Eight randomized trials reported effects of SAT coaching on verbal scores,
with standard errors in score points. A meta-analyst might ask whether the
spread in the reported effects is larger than sampling error would explain.
[Original study](https://www.ets.org/research/policy_research_reports/publications/article/1981/btic.html)

This is an equal-weight heterogeneity test. It sums squared deviations from
the average effect estimate. Under a common true effect and independent normal
estimates, the statistic has a weighted chi-square distribution. The reported
standard errors are treated as fixed. [Generalized heterogeneity test](https://doi.org/10.1002/jrsm.1081)

## Prepare the input

Follow the [installation instructions](../README.md#install). In an empty
directory, download the trial summaries and make the input CSV.
`quad_weights()` gets the weights from the squared standard errors after
accounting for the average effect estimated from the same trials. Both the
statistic and the weights are in squared score points.

```sh
curl -fsSL -o coaching-data.R https://raw.githubusercontent.com/stan-dev/example-models/master/misc/eight_schools/eight_schools.data.R
Rscript --vanilla -e '
source("coaching-data.R")
q <- sum((y - mean(y))^2)
w <- quadTail::quad_weights(kernel = diag(sigma^2), null_design = matrix(1, J, 1))
write.csv(data.frame(test_id = "sat-coaching", statistic = q,
                     weights = paste(sprintf("%.17g", w), collapse = ";")),
          "coaching-q.csv", row.names = FALSE)
'
```

The summaries came from the Stan example models repository, downloaded on
2026-12-10 under its [BSD 3-Clause license](https://github.com/stan-dev/example-models#licensing).
The [derived CSV](../examples/coaching-q.csv) contains the statistic and
positive null weights computed above.

## Run the test

With quadTail installed, run this command from the root of a local clone.

```sh
Rscript --vanilla inst/scripts/quad-tail-batch.R examples/coaching-q.csv
```

If you prepared the CSV in an empty directory, run the installed script there.

```sh
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' coaching-q.csv
```

```csv
"test_id","p_upper","log_lower","log_upper","status","tolerance_met","precision_limited","log10_p_upper"
"sat-coaching",0.680491431347262,-0.384940052215012,-0.384940048671198,converged,TRUE,FALSE,-0.16717733900147
```

The upper end of the tail interval is `p_upper`. The two log endpoints are
close and the truncation target was met. The result gives little evidence
that true gains differ across trials under this model.

The result depends on the normal approximation and the reported standard
errors. Estimating an overall coaching effect or the size of the variation
between trials requires a separate analysis.
