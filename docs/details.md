# quadTail: details

Return values, the method, the validation runs and related software.

The guide also covers [SKAT export](#export-and-review-continuous-skat-tests), [review at the original scan cutoff](#review-at-the-original-scan-cutoff), [certified decisions](#certified-decisions), and the [SAT coaching case](case-sat-coaching.md#run-the-test).

Another worked case tests whether BCG vaccine trials disagree. [BCG vaccine trials](case-bcg-vaccine.md#run-the-test)

For a calibration example, check straight-line fits in two load bands. [NIST load cell](case-load-cell.md)

## Get a p-value in R

[Install quadTail](../README.md#install) and try the [first p-value example](../README.md#get-a-p-value-in-r). These examples go further into the tail.

```r
library(quadTail)

# far tail
quad_pvalue(600, weights = c(2.9, 3), df = 2)
#> [1] 1.081716e-42

# keep the result on the log scale to avoid underflow
quad_pvalue(6000, weights = c(2.9, 3), df = 2, log.p = TRUE)
#> [1] -996.5988
```

`quad_pvalue()` returns the midpoint on the probability scale. With `log.p = TRUE`, it returns the natural log of that midpoint. Use `quad_tail()` to see the interval and status.

## Read the bounds and status

```r
quad_tail(30, c(3, 2, 1))
#>    q log_lower log_upper log_remainder_bound log_relative_bound terms
#> 1 30 -5.556591 -5.556591           -24.03141          -18.47482    66
#>   tolerance_met    status roundoff_guard precision_limited log_guard_lower
#> 1          TRUE converged   1.105523e-13             FALSE       -5.556591
#>   log_guard_upper roundoff_certified
#> 1       -5.556591              FALSE
```

Select the log bounds and status columns to compare several thresholds.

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
| `split` | a fallback tightened the bounds after a term or numerical limit. Check `log_lower` and `log_upper`. |
| `numeric_limit` | the calculation could not resolve the tail in double precision |

`log_lower` and `log_upper` bound the natural log of the p-value, apart from rounding error. The calculation reports both bounds even when it reaches the term limit.

`tolerance_met` indicates whether the final bounds reached the truncation target (`rel_tol`, default 1e-8), including for `split` results. `quad_pvalue()` warns when the target was missed and returns `NA` on either scale for `numeric_limit`. A statistic that is very small or very large relative to the smallest weight can give `numeric_limit`.

R may lose significant digits in numbers whose magnitude falls below `.Machine$double.xmin`. A positive statistic below that cutoff gives `numeric_limit`. A weight below the cutoff has the same effect for any positive finite statistic. Rescale the statistic and all weights by the same factor before storing them as numbers in R. Rescaling already rounded values cannot recover lost digits.

`log_guard_lower` and `log_guard_upper` widen the log interval to allow for rounding error. `precision_limited` is `TRUE` when that allowance is at least as large as the requested tolerance or the calculation could not resolve the tail.

When `roundoff_certified` is `TRUE`, the widened interval is proven to contain the log p-value. This applies when the threshold makes the probability exactly zero or one. With standard double-precision rounding, it also applies to a single weighted chi-square term with two degrees of freedom, including after equal weights are combined. For general mixtures, the widened interval only estimates the effect of rounding. The [decision helper](#certified-decisions) returns `undecided` when `roundoff_certified` is `FALSE`.

See `?quadTail::quad_tail` for all arguments and columns.

## Run score tests from a CSV

With quadTail installed, run the batch script from the root of a local clone.

```sh
Rscript --vanilla inst/scripts/quad-tail-batch.R examples/score-tests.csv
```

To run the same example from an empty directory, download [the sample CSV](../examples/score-tests.csv) and use the installed script.

```sh
curl -fsSL -o quadtail-sample.csv https://raw.githubusercontent.com/ByronLi0207/quadTail/main/examples/score-tests.csv
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' quadtail-sample.csv
```

```csv
"test_id","p_upper","log_lower","log_upper","status","tolerance_met","precision_limited","log10_p_upper"
"chr1_101000_131000",0.0551016706267581,-2.89857525171524,-2.89857524337804,converged,TRUE,FALSE,-1.25883523358046
"chr2_212000_259000",0.023087154535959,-3.76847890273703,-3.76847889681901,converged,TRUE,FALSE,-1.63662959005735
"chr3_311000_366000",0,-996.598802618338,-996.598802618052,converged,TRUE,FALSE,-432.817360648408
```

Use one test per line in a UTF-8 CSV with columns `test_id`, `statistic`, `weights` and optional `df`. A UTF-8 BOM and blank lines are allowed. Header capitalization and surrounding spaces are ignored. Extra named columns are allowed. If a standard header is absent, `Test ID`, `Gene`, `Gene ID`, `Region`, `Region ID` or `Set ID` can provide `test_id`, `Q`, `SKAT Q`, `Q Statistic` or `Test Statistic` can provide `statistic`, and `Eigenvalues`, `Eigen Values` or `Lambda` can provide `weights`. Aliases accept spaces, hyphens or underscores between words, the selected headers are reported on standard error, and competing aliases for a missing header cause an error.

Separate weights or degrees of freedom with semicolons inside a field. An eigenvalue alias also accepts an ungrouped comma list inside quotes, such as `"2,0.001,0"`. If the whole field also looks like a thousands-grouped number, such as `"1,250"`, enter `1250` for a single weight or `1;250` for two weights. Use one `df` or one per weight. Omit the `df` column to use 1 for every weight. Fill every required cell and every `df` cell when that column is present.

In quoted numeric fields, use commas for thousands and a decimal point for fractions, as in `"1,250.5"`. A grouped number may start with a sign. The first group has one to three digits without a leading zero, and each later group has exactly three digits.

The script rejects nonzero statistics, retained weights and degrees of freedom whose magnitude is below `.Machine$double.xmin`. If needed, rescale the statistic and all weights by the same factor before export. Degrees of freedom are unitless and keep their original scale.

The script writes the CSV to standard output in input order. `p_upper` is the upper bound on the p-value. In R, `quad_pvalue()` gives the interval midpoint. The CSV includes both natural-log bounds as `log_lower` and `log_upper`. Read `log10_p_upper` when `p_upper` underflows to zero, as in the last row, and check `status`, `tolerance_met` and `precision_limited`.

Use a unique `test_id` to match rows after sorting or joining the output. Include both cohort and region, for example `EUR:chr6:32576199-32610230` and `AFR:chr6:32576199-32610230`. Extra input columns are omitted from the output.

### Review a tab-separated item export

Use a `.tsv` filename for a UTF-8 tab-separated batch in the calculation and as the first input to `--review`. Use a decimal point in numbers and keep the tail output in CSV.

```sh
printf '%b\n' 'Test ID\tTest Statistic\tEigenvalues\tdf\tItem Code\tLanguage Pair\tReported p-value\tP-value Cutoff' \
  '0017\t15.25\t0.75;1.25\t2;2\tR7-041\tEN/FR\t0.012\t0.01' \
  '0018\t11.50\t0.75;1.25\t2;2\tR7-052\tEN/FR\t0.009\t0.01' \
  '0019\t6.00\t1;1\t2;2\tM7-114\tEN/FR\t0.21\t0.01' > weekly-item-review.tsv
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' weekly-item-review.tsv > item-tails.csv
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --review weekly-item-review.tsv item-tails.csv item-review.csv
```

```text
Review: 1 at or below cutoff, 2 above cutoff, 0 need review (cutoff 0.01).
Wrote item-review.csv
```

### Keep degrees of freedom from a retrieval export

When `df` is absent, the batch accepts `Degrees of Freedom`. The satellite retrieval example uses one value per weight and reports the selected header on standard error.

```sh
cat > retrieval-week.csv <<'CSV'
Test ID,Test Statistic,Eigenvalues,Degrees of Freedom,Reported p-value,P-value Cutoff
RET-042,36,2;2,2;4,0.008,0.01
RET-057,32,2;2,2;4,0.009,0.01
RET-083,18,2;2,2;4,0.17,0.01
CSV
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' retrieval-week.csv > retrieval-tails.csv
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --review --markdown --focus retrieval-week.csv retrieval-tails.csv retrieval-handoff.md
```

| Test ID | Old p | Upper p bound | Old call | New call |
| --- | --- | --- | --- | --- |
| RET-042 | 0.008 | 0.0062322 | at or below | at or below |
| RET-057 | 0.009 | 0.013754 | at or below | above |

### Review a weekly test bench export

The review accepts `Reported p-value` for `old_p_value` and `P-value Cutoff` for `scan_cutoff` when the corresponding standard header is absent. Use the same saved cutoff on every row to compare the original and recomputed calls.

The Markdown handoff includes the station for each test when the input has `station_id` or its fallback `Station ID`.

```sh
cat > bench-tests.csv <<'CSV'
Test ID,Test Statistic,Eigenvalues,df,Station ID,Reported p-value,P-value Cutoff
0031,18,0.5;1.5,2;2,BENCH-07,0.014,0.01
0035,15,0.5;1.5,2;2,BENCH-12,0.009,0.01
0050,6,0.5;1.5,2;2,BENCH-07,0.23,0.01
CSV
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' bench-tests.csv > bench-tails.csv
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --review --markdown --focus bench-tests.csv bench-tails.csv bench-handoff.md
```

| Test ID | Station ID | Old p | Upper p bound | Old call | New call |
| --- | --- | --- | --- | --- | --- |
| 0031 | BENCH-07 | 0.014 | 0.00371812 | above | at or below |
| 0035 | BENCH-12 | 0.009 | 0.0101068 | at or below | above |

### Compute and review a weekly batch in one command

Use `--batch-review` when IDs recur across exports. It computes tail bounds from the supplied CSV or TSV and writes a full CSV review. Add `--markdown --focus` for the handoff.

```sh
cat > current-week.csv <<'CSV'
test_id,statistic,weights,df,collection_date,model,cohort,old_p_value,scan_cutoff
007004,15,0.75;1.25,2;2,2026-12-11,Card-not-present residuals v2,New merchants,0.014,0.01
007091,8,0.75;1.25,2;2,2026-12-11,Card-not-present residuals v2,Subscription merchants,0.005,0.01
008012,5,0.75;1.25,2;2,2026-12-11,Card-not-present residuals v2,Marketplace merchants,0.2,0.01
CSV
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --batch-review --markdown --focus current-week.csv fresh-handoff.md
```

| Test ID | Old p | Upper p bound | Old call | New call |
| --- | --- | --- | --- | --- |
| 007004 | 0.014 | 0.00612878 | above | at or below |
| 007091 | 0.005 | 0.0946636 | at or below | above |

### Review weekly air monitoring comparisons

In `--markdown` reports from `--batch-review` or `--review`, `sampling_point` and `analyte_pair` identify each comparison. `Sampling Point` and `Analyte Pair` are fallback headers when the corresponding standard header is absent.

Save this synthetic score-test export as `weekly-air.tsv`.

```tsv
Test ID	Test Statistic	Eigenvalues	df	Sampling Point	Analyte Pair	Reported p-value	P-value Cutoff
AIR-074	12	1;2	2	007	PM10 / inhalable dust	0.078	0.01
AIR-073	28	1;2	2	007	PM2.5 / respirable dust	0.021	0.01
AIR-120	22	1;2	2	012	PM2.5 / respirable dust	0.006	0.01
```

```sh
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --batch-review --markdown weekly-air.tsv air-handoff.md
```

| test_id | Sampling Point | Analyte Pair | Old p | Upper p | Old call | New call |
| --- | --- | --- | --- | --- | --- | --- |
| AIR-073 | 007 | PM2.5 / respirable dust | 0.021 | 0.00182293 | above | at or below |
| AIR-120 | 012 | PM2.5 / respirable dust | 0.006 | 0.00815684 | at or below | at or below |
| AIR-074 | 007 | PM10 / inhalable dust | 0.078 | 0.0970954 | above | above |

### Review equipment alarms with different cutoffs

Use `--row-cutoffs` with `--batch-review` or `--review` when each test has its own saved cutoff. Fill every `scan_cutoff` cell or use `P-value Cutoff` as the fallback header. Both calls use that row's cutoff, shown in the handoff. Supply the per-test cutoffs as the only threshold source when using this flag.

```sh
cat > hydro-alarms.csv <<'CSV'
Test ID,Test Statistic,Eigenvalues,df,Station ID,Reported p-value,P-value Cutoff
HT-03,8,1,2,TURBINE-03,0.008,0.01
HT-01,10,1,2,TURBINE-01,0.014,0.01
HT-07,6,1,2,TURBINE-07,0.06,0.1
CSV
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --batch-review --row-cutoffs --markdown --focus hydro-alarms.csv hydro-handoff.md
```

| Test ID | Station ID | Old p | Upper p bound | Cutoff | Old call | New call |
| --- | --- | --- | --- | --- | --- | --- |
| HT-01 | TURBINE-01 | 0.014 | 0.00673795 | 0.01 | above | at or below |
| HT-03 | TURBINE-03 | 0.008 | 0.0183156 | 0.01 | at or below | above |
| HT-07 | TURBINE-07 | 0.06 | 0.0497871 | 0.1 | at or below | at or below |

## See what happens at the numerical limit

For a result outside the numerical range, try this input.

```sh
printf '%s\n' 'test_id,statistic,weights' 'no_resolution,15,1e-10;1e-9;1e-8;1;2;3' > no-resolution.csv
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' no-resolution.csv
```

```csv
"test_id","p_upper","log_lower","log_upper","status","tolerance_met","precision_limited","log10_p_upper"
"no_resolution",NA,-Inf,0,numeric_limit,FALSE,TRUE,NA
```

In R, `quad_pvalue(15, c(1e-10, 1e-9, 1e-8, 1, 2, 3))` prints `[1] NA` and warns that the numerical limit was reached.

The script writes the full CSV and summarizes rows with `tolerance_met = FALSE` on standard error. It exits with code 2 if any row has status `numeric_limit`. Usage and input errors exit with code 1. Other results exit with code 0. Check the log bounds before using `p_upper` for rows that missed the target.

## See the batch options

Pass `--help` in place of the input path. Use `--details` to include the `terms` column. Prefix an input path that starts with `-` with `./`.

```sh
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --help
```

## Raise the term budget

For the CSV row `wide_spectrum,10000,1;10;100,1`, the default budget gives `term_limit` with probability endpoints about 425-fold apart. Add `--max-terms 10000` to reach convergence in 7846 terms.

```sh
printf '%s\n' 'test_id,statistic,weights,df' 'wide_spectrum,10000,1;10;100,1' > wide-spectrum.csv
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' wide-spectrum.csv
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --max-terms 10000 --details wide-spectrum.csv
```

For a SKAT-style export, `--drop-small-weights REL` removes nonnegative eigenvalues at or below `REL` times the row maximum and removes their corresponding degrees of freedom when supplied per weight. Use `--drop-small-weights 0` to remove zeros only, and read the resulting bounds for the retained spectrum. With `--retry-split N`, the script reruns each `split` row that missed tolerance once at `N`, which must exceed the initial term budget (5,000 by default).

```sh
cat > skat-style.csv <<'CSV'
Gene,Q,Eigenvalues,Variants
wide,23,"2,0.001,0.0,1e-14",4
tiny,4000,"2,2,0.0",3
CSV
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --drop-small-weights 1e-10 --retry-split 50000 --details skat-style.csv
```

```csv
"test_id","p_upper","log_lower","log_upper","status","tolerance_met","precision_limited","log10_p_upper","terms"
"wide",0.000696149189428167,-7.26994657455342,-7.26994656797342,converged,TRUE,FALSE,-3.15729767820234,47847
"tiny",0,-1000,-1000,exact,TRUE,FALSE,-434.294481903252,1
```

Use `--batch-review --max-terms N` to increase the budget and review the new bounds from the same input in one command. The detector example's first row reaches the default limit and falls below its saved cutoff at the higher budget.

```sh
cat > detector-windows.csv <<'CSV'
test_id,statistic,weights,df,station_id,old_p_value,scan_cutoff
OBS-1804,6800,1;10;100,2,IR-CAMERA,2.4e-15,2e-15
OBS-1917,4500,1;10;100,2,IR-CAMERA,2.1e-10,2e-15
CSV
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --batch-review --max-terms 10000 --markdown --focus detector-windows.csv detector-handoff.md
```

```text
Review: 1 at or below cutoff, 1 above cutoff, 0 need review (cutoff 2e-15).
Wrote detector-handoff.md
```

## Get p-values from genotypes

To fit a continuous SKAT model from CSV files, use the [SKAT export and review](#export-and-review-continuous-skat-tests) below.

Run from the root of a local clone. The synthetic data use a Gaussian null model with an intercept, age and known residual variance 1. The example subtracts the minimum age to remove any large offset. It uses the same covariates to adjust the trait and genotypes. The statistic uses both sets of residuals. The weights use the genotype residuals. Two variants have identical dosages, which leaves a zero weight that `quad_weights()` drops. Each remaining weight has one degree of freedom.

```sh
Rscript --vanilla -e '
d <- read.csv("examples/genotype-score.csv")
x <- model.matrix(~ I(age - min(age)), d)
g <- as.matrix(d[c("snp1", "snp2", "snp3")])
fit <- qr(x)
r <- qr.resid(fit, d$trait)
g <- qr.resid(fit, g)
q <- sum(crossprod(g, r)^2) / 1
w <- quadTail::quad_weights(design = g)
out <- data.frame(test_id = "EUR:region_1", log_p = NA_real_, statistic = q,
                  weights = paste(w, collapse = ";"), df = 1, skip_reason = "")
if (length(w)) {
    out$log_p <- quadTail::quad_pvalue(q, w, log.p = TRUE)
} else {
    out$skip_reason <- "no_positive_weights"
}
write.csv(out, row.names = FALSE, na = "")'
```

```csv
"test_id","log_p","statistic","weights","df","skip_reason"
"EUR:region_1",-1.92035063105068,8.98652759925984,"3.53143823323306;1.1284641556701",1,""
```

When no positive weights remain, keep the row in the results with its ID, a blank p-value and `no_positive_weights` as the reason. Exclude skipped rows from CSV input to the batch script, which requires positive weights.

## Export and review continuous SKAT tests

Run from the root of a local clone with quadTail installed. Install SKAT for the export. The batch and review commands use base R. The three files in [examples/skat](../examples/skat) contain synthetic LDL-C data in mg/dL, age in years, and dosages in minor allele copies.

```sh
Rscript --vanilla -e 'install.packages("SKAT", repos = "https://cloud.r-project.org")'
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --skat-export examples/skat/phenotypes.csv examples/skat/dosages.csv examples/skat/variants.csv skat-input.csv --trait LDL_C_mg_dL --unit mg/dL --covariates age_years,sex --factors sex
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' skat-input.csv > skat-tail.csv
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --review skat-input.csv skat-tail.csv skat-review.csv
```

```text
Exported 2 test(s) from 12 samples. Q check passed. Max absolute difference: 1.36e-19.
Wrote skat-input.csv
Review: 1 at or below cutoff, 1 above cutoff, 0 need review (cutoff 0.025).
Wrote skat-review.csv
```

The first review row has ID `SYN01:LDL_C_mg_dL:GENE001:pLoF_missense`, old p-value `0.00360934693594538`, upper endpoint `0.00360934693594546` and status `exact`. The last digits can vary by platform. This 12-sample example illustrates agreement between numerical evaluations of the mixture tail. Here `exact` describes the single-weight chi-square tail calculation.

Each export input can be a UTF-8 CSV or a tab-separated file with a `.tsv` suffix. This example rechecks two candidate genes for milk yield in a synthetic cohort of 12 animals.

```sh
printf '%b\n' 'sample_id\tmilk_kg_day\tparity\therd' \
  '0001\t32.0\t1\tHill' '0002\t35.0\t1\tHill' '0003\t33.0\t1\tHill' '0004\t35.5\t1\tHill' \
  '0005\t37.4\t2\tHill' '0006\t41.0\t2\tHill' '0007\t28.7\t1\tValley' '0008\t31.5\t1\tValley' \
  '0009\t33.2\t2\tValley' '0010\t36.1\t2\tValley' '0011\t34.0\t2\tValley' '0012\t35.8\t2\tValley' > milk-yield.tsv
printf '%b\n' 'sample_id\tSNP-A\tSNP-B' \
  '0012\t1\t0' '0011\t0\t1' '0010\t1\t1' '0009\t0\t0' '0008\t1\t0' '0007\t0\t1' \
  '0006\t1\t1' '0005\t0\t0' '0004\t1\t0' '0003\t0\t1' '0002\t1\t1' '0001\t0\t0' > milk-dosages.tsv
printf '%b\n' 'variant_id\tgene\tmask\tbuild\tcohort' \
  'SNP-A\tBTG001\tcandidate\tARS-UCD1.2\tMilkPilot' \
  'SNP-B\tBTG002\tcandidate\tARS-UCD1.2\tMilkPilot' > milk-variants.tsv
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --skat-export milk-yield.tsv milk-dosages.tsv milk-variants.tsv milk-scores.csv --trait milk_kg_day --unit kg/day --covariates parity,herd --factors herd
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --batch-review milk-scores.csv milk-review.csv
```

```text
Exported 2 test(s) from 12 samples. Q check passed. Max absolute difference: 1.08e-19.
Wrote milk-scores.csv
Review: 1 at or below cutoff, 1 above cutoff, 0 need review (cutoff 0.025).
Wrote milk-review.csv
```

- The phenotype file has `sample_id`, the trait and any covariates. The wide dosage file has `sample_id` and one column per variant. Rows are matched by exact sample ID. Use the same samples in both files and fill all modeled values and used dosages. Dosages can be fractional, from 0 to 2, with per-variant mean at most 1. List categorical covariates with `--factors`. The model includes an intercept.
- The variant file has `variant_id`, `gene`, `mask`, `build` and `cohort`. Use one build and cohort per export. A variant can belong to more than one mask. The export reports both input and tested variant counts. A mask needs at least one varying variant with a positive null weight.
- Header case and surrounding spaces are ignored. Blank lines are allowed. Use a decimal point and quote thousands groups such as `"1,250"` in CSV. An optional phenotype column `collection_date` accepts `YYYY-MM-DD`, `YYYY/MM/DD` and `M/D/YYYY` (month first). The export records the date range in ISO format.

The export uses SKAT's weighted linear model for a continuous trait, with `rho = 0` and the default Beta(1, 25) variant weights. Before writing the CSV, it checks the test statistic Q against SKAT. It saves both Q values, SKAT's p-value and the method SKAT used.

The tail bounds apply to the supplied weighted chi-square mixture in exact arithmetic. The export estimates residual variance from the same residuals used in Q, so Q is a ratio of quadratic forms. Treating that variance estimate as fixed gives a plug-in approximation to the finite-sample null distribution. The resulting p-values can be conservative in the extreme upper tail, especially with few residual degrees of freedom. A tight numerical interval can still leave substantial error from the null approximation. For association inference, use a p-value calibrated for the fitted test's null. [Finite-sample calibration for continuous traits](https://pubmed.ncbi.nlm.nih.gov/29025915/)

The review joins exact IDs and ranks smaller upper bounds first using `minus_log10_p_upper`. It accepts the same ID headers as the batch command for the original input and uses `test_id` from the tail CSV. The review CSV keeps the nonempty batch metadata and log bounds. Both export and review CSVs omit empty columns. In Excel, import any all-digit ID column as text to keep leading zeros.

The review uses the saved scan cutoff when the batch carries one. A batch without saved cutoff metadata defaults to 0.05 divided by the number of tests in the input CSV. Use `--cutoff` to set a cutoff explicitly. Rows with unresolved or limited precision, missed tolerance, or an interval that crosses the review cutoff are marked `review needed`. Markdown adds the reason to that call, such as `term_limit` when the series reached its term limit or `split` when split bounds missed the stopping target.

When the largest retained SKAT weight is much larger than the smallest, many rows in a scan can reach `term_limit` at the default 5,000-term budget. To retry those rows, rerun the batch calculation on the exported CSV with a larger `--max-terms`, then review the new tail file. For a saved scan, use the separate export, batch and review steps to set this option. Raising the budget can improve numerical precision for the mixture tail.

### Read the handoff table

Use the `skat-input.csv` and `skat-tail.csv` files from the commands above. Add `--markdown` to the same review command for a short handoff table.

```sh
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --review --markdown skat-input.csv skat-tail.csv skat-review.md
```

Review: 1 at or below cutoff, 1 above cutoff, 0 need review (cutoff 0.025). Review alpha 0.05. 0 of 2 comparable calls changed.

**Model** ldl_c_mg_dl ~ age_years + sex

**Trait unit** mg/dL

| test_id | gene | mask | Old p | Upper p | Old call | New call |
| --- | --- | --- | --- | --- | --- | --- |
| SYN01:LDL_C_mg_dL:GENE001:pLoF_missense | GENE001 | pLoF_missense | 0.00360935 | 0.00360935 | at or below | at or below |
| SYN01:LDL_C_mg_dL:GENE002:pLoF_missense | GENE002 | pLoF_missense | 0.627626 | 0.627626 | above | above |

Upper p is the upper bound of the p-value interval. Calls use unrounded values.

The old call uses the reported old p-value. The new call uses the interval and its status. The change count covers rows with a valid old p-value and a definite new call. Markdown shows very small upper bounds in scientific notation. In the CSV, read `log_upper` when `p_upper` is too small to be stored as a nonzero number.

### Review at the original scan cutoff

From the root of a local clone, run these commands with quadTail installed. The [example batch](../examples/skat-review-batch.csv) contains three synthetic LDL-C test summaries with illustrative old p-values.

A scan with 20,000 planned tests at a Bonferroni alpha of 0.05 uses a p-value cutoff of `2.5e-6`. Pass that cutoff directly when reviewing a subset whose batch CSV lacks saved cutoff metadata. The value must be greater than zero and at most one. Both calls use the same cutoff. The CSV records it in `review_cutoff`. The `review_alpha` column appears when the review calculates the cutoff from alpha and a test count.

For a matching archived scan, [export the saved scan](#export-a-saved-skat-scan) or put its IDs and p-values in `test_id` and `old_p_value`. The export carries the saved threshold in `scan_cutoff` or in both `scan_alpha` and `scan_planned_tests`. Any such column must have the same value on each row. `--cutoff` takes priority and records the override in `review_cutoff_source` when saved metadata is present.

```sh
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' examples/skat-review-batch.csv > review-tail.csv
Rscript --vanilla -e 'source(system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE))' --review --markdown examples/skat-review-batch.csv review-tail.csv review-handoff.md --cutoff 2.5e-6
```

```text
Review: 1 at or below cutoff, 2 above cutoff, 0 need review (cutoff 2.5e-6).
Wrote review-handoff.md
```

Review: 1 at or below cutoff, 2 above cutoff, 0 need review (cutoff 2.5e-6). 1 of 3 comparable calls changed.

**Model** ldl_c_mg_dl ~ age_years + sex

**Trait unit** mg/dL

| test_id | gene | mask | Old p | Upper p | Old call | New call |
| --- | --- | --- | --- | --- | --- | --- |
| SYN02:LDL_C_mg_dL:GENE101:pLoF | GENE101 | pLoF | 4e-07 | 3.05902e-07 | at or below | at or below |
| SYN02:LDL_C_mg_dL:GENE102:pLoF | GENE102 | pLoF | 2e-06 | 6.14421e-06 | at or below | above |
| SYN02:LDL_C_mg_dL:GENE103:pLoF | GENE103 | pLoF | 0.007 | 0.00673795 | above | above |

Upper p is the upper bound of the p-value interval. Calls use unrounded values.

The change for `GENE102` is a numerical cutoff comparison using synthetic inputs. The illustrative old p-value falls below the cutoff, and the recomputed mixture interval falls above it.

## Export a saved SKAT scan

Use this if you already ran weighted linear SKAT in R on a continuous trait with `rho = 0`. Save the fitted null model, original dosage matrix, variant sets, archived results and scan metadata in one local RDS file. The export keeps your test IDs and p-values. It recomputes Q and the retained mixture weights from the saved model and dosages. The review uses the same [plug-in mixture for the SKAT null](#export-and-review-continuous-skat-tests). The export uses base R and reads no remote files.

```r
saveRDS(list(null = null, dosage = dosage, sets = sets, archive = archive,
             metadata = metadata), "scan.rds")
```

- `null` is the fitted `SKAT_Null_Model(..., out_type = "C")` object. `dosage` is a numeric matrix in the original sample order with named variant columns and prepared dosages from 0 to 2 minor allele copies. Keep sample IDs as matrix row names when available.
- `sets` has one row per test and variant, with `variant_id` and either `test_id` or the `gene` and `mask` pair. Use the variants retained in the original analysis. The default Beta(1, 25) weights use minor allele frequencies from all dosage rows. For other weighting or frequency settings, add `dosage_weight` with each original dosage multiplier from SKAT's `weights` argument, or its equivalent. [SKAT weight settings](https://search.r-project.org/CRAN/refmans/SKAT/html/SKAT.html)
- `archive` has one row per test with text `test_id` and numeric `old_p_value`. `analysis_test_id` and `P_SKAT` also work. Keep ID columns as text when you import an archive into R. Optional `Q` or `statistic` is checked against the recomputed statistic. Supply Q at full precision. Optional `gene` or `gene_id`, `mask` or `annotation_mask`, and `old_p_method` are carried through. Joins use exact keys. When joining by gene and mask, each pair must identify one archived test in the scan.
- `metadata` is a named list with `scan_id`, `phenotype`, `phenotype_unit` and `model`. You can also give `cohort`, `build`, `skat_version`, `old_p_method` and `collection_date`. Use an R `Date` or enter `YYYY-MM-DD`, `YYYY/MM/DD` or `M/D/YYYY`. Column names ignore case and surrounding spaces. Text numbers in the tables use a decimal point and can use standard grouping, such as `"1,250.5"`.
- To carry the original threshold, save `cutoff` or save both `alpha` and `planned_tests`. The second form divides alpha by the original number of planned tests for a Bonferroni cutoff. Save the actual `cutoff` for other threshold rules. If you save both forms, `cutoff` takes priority.

Run from a clone with quadTail installed. The [example script](../examples/skat-scan.R) creates synthetic LDL-C data in mg/dL and a saved scan with 60 samples and three tests.

```sh
Rscript --vanilla examples/skat-scan.R scan.rds
Rscript --vanilla inst/scripts/quad-tail-batch.R --skat-scan-export scan.rds scan-input.csv
Rscript --vanilla inst/scripts/quad-tail-batch.R scan-input.csv > scan-tail.csv
Rscript --vanilla inst/scripts/quad-tail-batch.R --review --markdown --focus scan-input.csv scan-tail.csv scan-handoff.md --cutoff 2.5e-6
```

```text
Exported 3 test(s) from 60 samples. Archived Q check passed.
Wrote scan-input.csv
Review: 1 at or below cutoff, 2 above cutoff, 0 need review (cutoff 2.5e-6).
Wrote scan-handoff.md
```

The handoff starts with the totals and scan details. It shows one row in this example.

| Test ID | Gene | Mask | Old p | Upper p bound | Old call | New call |
| --- | --- | --- | --- | --- | --- | --- |
| 00004001 | SYNGENE001 | pLoF | 1.86946e-11 | 1.86946e-11 | at or below | at or below |

`--focus` includes every test at or below the cutoff, every changed call and every test that needs review. For the full CSV, use `--review` with a CSV output path. Its `old_call` and `call_changed` columns let you filter by the archived decision. A blank `call_changed` means the calls could not be compared. In Excel, import `test_id` as text to preserve leading zeros.

### Review a saved SKAT scan in one command

Use `--skat-scan-review` to read one local scan archive and write one handoff file. The archive must contain the original threshold. Both calls use that threshold, even when the archive holds only a shortlist. Use `--markdown --focus` for the handoff or omit both flags and give a `.csv` output path for the full results. The CSV includes the cutoff, its source and the p-value bounds on the log scale.

The [SSD example](../examples/skat-ssd-scan.R) uses synthetic data. It fits a continuous LDL-C model for 640 samples and scans 120 masks over 300 variants with `SKAT.SSD.All()`. Each synthetic gene has a three-variant mask and a five-variant mask. LDL-C is in mg/dL, age is in years and dosages count minor allele copies. The archive records an original plan of 20,000 tests and alpha 0.05.

Run from the root of a local clone with quadTail and SKAT installed.

```sh
Rscript --vanilla examples/skat-ssd-scan.R weekly-scan.rds
Rscript --vanilla inst/scripts/quad-tail-batch.R --skat-scan-review --markdown --focus weekly-scan.rds weekly-handoff.md
```

```text
Saved 120 SKAT tests from 640 synthetic samples.
Wrote weekly-scan.rds
Review: 2 at or below cutoff, 118 above cutoff, 0 need review (cutoff 2.5e-06).
Wrote weekly-handoff.md
```

The handoff starts with the counts, cutoff source, model and units. Here are the threshold and result rows from the example.

**Cutoff source** Saved scan alpha 0.05 / 20,000 planned tests.

| Test ID | Gene | Mask | Old p | Upper p bound | Old call | New call |
| --- | --- | --- | --- | --- | --- | --- |
| 00004104 | SYNGENE002 | pLoF+missense | 3.16109e-07 | 2.15219e-07 | at or below | at or below |
| 00004101 | SYNGENE001 | pLoF | 9.36752e-07 | 9.21448e-07 | at or below | at or below |

### Save an earlier SKAT scan

Use the installed R functions to save one local RDS file from an earlier continuous weighted linear SKAT scan with rho equal to zero. Set `metadata` as [described above](#export-a-saved-skat-scan), including the trait unit, original model and cutoff or test plan. `selected` has one row per chosen test with text `SetID`, `gene` and `mask`. Use the original results table with `SetID` and `P.value`. Add the original `Q` at full precision when available.

For an SSD scan, keep the original SSD and info files, `SKAT.SSD.All()$results`, and sample IDs in SSD/FAM order. Use the complete results in SSD order if SKAT stripped leading zeros. If IDs collided, restore the original text IDs in the complete table before saving. [SKAT scan results](https://search.r-project.org/CRAN/refmans/SKAT/html/SKAT.SSD.All.html)

```r
ssd <- quadTail::open_ssd_with_ids("original.ssd", "original.info")
quadTail::save_ssd_scan(scan_results, selected, null_model, ssd, sample_id, metadata, "weekly-scan.rds")
SKAT::Close_SSD()
```

The SSD path uses complete minor allele calls, default Beta(1, 25) weights and all variants in each chosen set. For imputed doses, variant filtering or custom weights, use the exact matrix and retained variants from the original scan. Give the matrix its original sample and variant names. In the `sets` table, use `test_id` (or `SetID`) and `variant_id`. Include `dosage_weight` with the original per-variant dosage multipliers when they differ from the default.

`save_dosage_scan()` follows the standard SKAT dosage check with default frequency estimation. It drops and reports rows for variants with constant dosage across all supplied samples or zero dosage in every sample included by the null model. Each selected test needs at least one remaining variant. If you supply `N.Marker.Test`, the remaining count must match it. Supply full-precision `Q` to check the reconstructed statistic before writing, or omit the column to skip that comparison. Agreement checks the aggregate score, so keep the original per-variant weights for the null distribution used during review.

```r
quadTail::save_dosage_scan(scan_results, selected, null_model, dosage, sets, metadata, "weekly-scan.rds")
```

The [synthetic ApoB example](../examples/skat-apob-scan.R) uses 1,024 samples, 480 variants and 160 masks. ApoB is in mg/dL, age is in years and dosage is in minor allele copies. It fills 1.8% of the dosage cells with their variant means. The original plan uses alpha 0.05 over 24,000 tests. Run from a local clone with quadTail and SKAT installed.

```sh
Rscript --vanilla examples/skat-apob-scan.R apob-weekly.rds
Rscript --vanilla inst/scripts/quad-tail-batch.R --skat-scan-review --markdown --focus apob-weekly.rds apob-handoff.md
```

```text
Saved 160 SKAT tests from 1024 synthetic samples (1.8% of dosage cells imputed).
Wrote apob-weekly.rds
Review: 6 at or below cutoff, 154 above cutoff, 0 need review (cutoff 2.0833333333333334e-06).
Wrote apob-handoff.md
```

The first handoff row is shown below. The report records the original cutoff, trait unit, model, dosage scale and weights above the table.

| Test ID | Gene | Mask | Old p | Upper p bound | Old call | New call |
| --- | --- | --- | --- | --- | --- | --- |
| 00007101 | SYNLIP001 | pLoF | 4.50716e-33 | 4.50716e-33 | at or below | at or below |

For a full review CSV, omit `--markdown --focus` and give a CSV output path. The file carries `N.Marker.All` and `N.Marker.Test` when saved in the old results. These are the original number of variants in the set and the number used in the test. For example, `00007102` has six in the set and five in the test. In Excel, import `test_id` as text to keep its leading zeros.

## See the tail plot

The plot shows the upper tail for Q = 2.9χ²₂ + 3χ²₂. quadTail follows the exact curve. At a threshold of 600, the exact tail probability is about 1.08e-42. [README plot](../README.md)

Explore the example in your browser. [Demo page](https://byronli0207.github.io/quadTail/)

## Run the tests

Clone the source repository to run its tests.

```sh
git clone https://github.com/ByronLi0207/quadTail.git
cd quadTail
make check
```

This builds the source package and runs `R CMD check`, which includes the R test scripts.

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

See [bounds and status](#read-the-bounds-and-status) for how to interpret the return values.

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

The exact-arithmetic interval is $[L_n,\min(1,L_n+B_n)]$. The series
stops when $B_n/L_n$ meets the requested relative tolerance at that
threshold. Other ways to bound the omitted terms use their total mixture
weight or compare consecutive contributions to the tail. The derivations
give the conditions for each bound. [Technical note](../paper/truncation.md)

The technical note explains which statistics are outside the numerical
range, how the calculation keeps precision near a probability of one,
and when it handles a small weight separately.
[Numerical range](../paper/truncation.md#interpretation-and-scope),
[tails near one and spread weights](../paper/truncation.md#tails-near-one-and-spread-weights)

The export calculation uses the fitted SKAT model to get Q and its null
weights. [SKAT export calculation](../paper/truncation.md#skat-export-calculation)

## Validation

The grid goes below 10<sup>−650</sup> and includes widely separated weights
that exhaust the term budget. R and the reference calculations use the same
double-precision inputs. The [high-precision endpoint audit](../validation/endpoint_precision.csv)
compares the computed endpoints to 35-digit log references. The
[decision precision audit](../validation/precision_audit.csv) independently
checks a near-limit weighted tail, two near-cutoff exponential cases and a
cutoff below the ordinary probability range.

At the plotted threshold of 600, the four bounds meet the relative truncation
target using 18 to 34 terms. The default uses 22. For weights 1, 2 and 4
with two degrees of freedom each, at a threshold of 6000 and a cap of 2,550
terms, the default bound misses the target. The bound that checks
consecutive omitted terms meets it. [Term counts by method](../validation/paired_work.csv),
[exact comparisons](../validation/range_proof.csv)

Read the [pointwise estimates, faults and measurements](../validation/accuracy.csv)
and the [validation protocol](../validation/README.md). The comparisons include
higher-precision independent references, CompQuadForm Farebrother and Davies,
mgcv Davies, gx2 Ruben and log-Ray, and BACH. The benchmark records each
implementation's settings and errors so the truncation target can be read
alongside the absolute tolerances and ray budgets of the comparison routines.
The [matched-accuracy timing table](../validation/matched_accuracy_timing.csv)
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

The installed R decision helper makes a call when the entire proven
p-value interval is at or below the cutoff, or entirely above it. It
allows for rounding when converting a probability cutoff to a natural
logarithm. To give the natural log directly, use `log_alpha`.

```r
library(quadTail)
source(system.file("examples", "decision-rule.R", package = "quadTail", mustWork = TRUE))
interval_decision(quad_tail(6000, 3, df = 2), log_alpha = -400 * log(10))
#> [1] "reject"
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

The Longley example centers the public predictors and uses the
eigenweights of a ridge smoother under independent Gaussian errors with
known variance. The R decision helper returns `undecided` for this
mixture. At the illustrative cutoff of 10<sup>−36</sup>, the
high-precision check is inconclusive with four terms. With 256 terms,
it confirms rejection. [Longley example](../inst/examples/longley-ridge.R),
[certified checks](../validation/tail_certificates.csv)

The two calibration simulations use [independent reference critical
values](../validation/ridge_critical_references.csv). One draws weighted
chi-square variables, and the other generates full Gaussian responses,
centers and projects them and checks decisions against the reference
brackets. At 5%, the simulations rejected in 10,062 of 200,000 and 580 of
12,000 replicates, respectively. [Spectrum simulation](../validation/ridge_calibration.csv),
[Response simulation](../validation/ridge_response_calibration.csv)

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
methods and timing policies. `make check` runs the package check without
downloading the validation tools. With pdfLaTeX on the path, run
`make CHECK_FLAGS= check` to include manual
generation. Run `make test-browser` for the offline interface checks with
local Chrome. After `make install`, compare the existing demonstration data
with fresh R results using
`R_LIBS_USER="$PWD/.work/library" Rscript --vanilla validation/build_presentation.R --verify`.
The [R check workflow](../.github/workflows/r-check.yml) covers R 4.1.3
and the current release. On release it also runs the CSV example with the installed package.

A rebuild rewrites the timing columns (every `*_ms` and `*_sec`
column, timed call counts, and the ratios and figures derived from
them) with values from the current machine. The pinned toolchain keeps
the versions and settings fixed. Wall-clock limits can change which
external comparisons finish and which accuracy values are available.

## Scope and prior work

The model requires independent central chi-square variables and strictly
positive weights. Widely separated weights can cause the series to reach
the term limit. For the general series, the work of computing its
coefficients grows with the square of the number of terms. [Bounds and rounding](#read-the-bounds-and-status)

- Ruben supplies the gamma mixture. The Farebrother wrapper in CompQuadForm
  takes the complement of a lower-tail series, and Davies uses
  characteristic-function inversion with a numerical accuracy setting.
  [Ruben](https://doi.org/10.1214/aoms/1177704580), [Farebrother](https://search.r-project.org/CRAN/refmans/CompQuadForm/html/farebrother.html), [Davies](https://search.r-project.org/CRAN/refmans/CompQuadForm/html/davies.html)
- gx2 provides direct survival summation and log-precision ray integration.
  BACH exposes a relative error goal for weighted sums of one-degree
  chi-square variables. [gx2 methods](https://arxiv.org/abs/2404.05062), [BACH](https://github.com/haplotype/BACH)
- Related gamma-mixture work bounds the probability left out of the
  series using the same absolute error limit at every threshold. quadTail
  stops when the bound on the omitted terms is small enough relative to
  the tail probability at the threshold being tested.
  [Gamma-mixture truncation analysis](https://arxiv.org/html/2611.08689v1#S3.SS3)
