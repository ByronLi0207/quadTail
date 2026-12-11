# NIST load cell calibration

NIST recorded three readings at each of 11 known loads on one load cell.
A calibration engineer may ask whether a straight line is a good fit
within each operating band, with more weight on the higher loads.
[NIST data and background](https://www.itl.nist.gov/div898/handbook/mpc/section3/mpc3651.htm)

This example splits the loads into 2–10 and 12–21. In each band, an F-test
compares a straight line with a separate mean at each load. The repeats
provide a measure of noise. This assumes independent normal errors with
constant variance within each band. [NIST calibration guide](https://www.itl.nist.gov/div898/handbook/mpc/section3/mpc365.htm)

We give the two bands weights 1 and 2 as an example of a fixed priority.
Under the null, the two p-values are independent and uniform. Each
`-2 * log(p)` then has a chi-square distribution with 2 degrees of freedom.
quadTail gives the tail of their weighted sum.
[Weighted combination of independent p-values](https://doi.org/10.1111/j.2517-6161.1955.tb00201.x)

## Prepare the input

Follow the [installation instructions](../README.md#install). Run these
commands in an empty directory. The NIST text file is 1,214 bytes.
[NIST reuse terms](https://www.nist.gov/copyrights-disclaimers)

```sh
curl -fsSL -o loadcell.dat https://www.itl.nist.gov/div898/handbook/datasets/LOADCELL.DAT
Rscript --vanilla -e '
d <- read.table("loadcell.dat", skip = 25, col.names = c("load", "response"))
p <- vapply(split(d, d$load >= 12), function(band) {
  fit <- anova(lm(response ~ load, band), lm(response ~ factor(load), band))
  fit[["Pr(>F)"]][2]
}, numeric(1))
q <- -2 * sum(c(1, 2) * log(p))
write.csv(data.frame(test_id = "loadcell", statistic = q, weights = "1;2", df = 2),
          "loadcell-q.csv", row.names = FALSE)
'
```

## Run the test

```sh
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' loadcell-q.csv
```

```csv
"test_id","p_upper","log_lower","log_upper","status","tolerance_met","precision_limited","log10_p_upper"
"loadcell",4.82244339402853e-06,-12.2422298330716,-12.2422298301248,converged,TRUE,FALSE,-5.31673286141458
```

## How to read it

The combined statistic is 51.74. The p-value is about 0.00000482, evidence
that at least one band departs from a straight line under the model.
`p_upper` is the upper endpoint of the reported p-value interval.
`converged` means the calculation met its truncation target.

The combined result leaves open which band needs attention. The size of
the calibration error and the choice of a replacement curve require
separate checks against the readings and the engineering tolerances.
