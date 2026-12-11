\name{save_skat_scan}
\alias{open_ssd_with_ids}
\alias{save_ssd_scan}
\alias{save_dosage_scan}
\title{Save an Earlier Continuous SKAT Scan}
\description{
Write a local scan archive for \code{quad-tail-batch.R --skat-scan-review}.
The archive keeps the original set IDs, p-values, and threshold.
}
\usage{
open_ssd_with_ids(ssd_file, info_file)
save_ssd_scan(results, selected, null, ssd, sample_id, metadata, output)
save_dosage_scan(results, selected, null, dosage, sets, metadata, output)
}
\arguments{
  \item{ssd_file, info_file}{Paths to the original SSD and SSD info files.}
  \item{results}{The original results table with \code{SetID} and
  \code{P.value}. Include \code{Q} at full precision when available, or omit the
  column to skip the statistic comparison.
  \code{N.Marker.All} and \code{N.Marker.Test} are kept when supplied.
  \code{save_ssd_scan()} requires the tested count for each selected set.}
  \item{selected}{A data frame with one row per selected test and text columns
  \code{SetID}, \code{gene}, and \code{mask}. The selection order is kept.}
  \item{null}{The original continuous SKAT null model.}
  \item{ssd}{The open SSD object from \code{open_ssd_with_ids()}.}
  \item{sample_id}{Original sample IDs as text in SSD/FAM row order.}
  \item{dosage}{The original prepared numeric dosage matrix with sample IDs
  as row names and variant IDs as column names. Dosage counts minor allele copies.}
  \item{sets}{A data frame with \code{test_id} (or \code{SetID}) and \code{variant_id} for each
  variant retained in each test. Include \code{dosage_weight} for each row
  if the original dosage multipliers differed from the default Beta(1, 25)
  weights calculated from all dosage rows.}
  \item{metadata}{A named list with \code{scan_id}, \code{phenotype},
  \code{phenotype_unit}, and \code{model}. Include the original \code{cutoff}
  or both \code{alpha} and the original \code{planned_tests}.
  Optional fields include \code{cohort}, \code{build}, \code{skat_version},
  \code{old_p_method}, and \code{collection_date}.}
  \item{output}{Path to the new RDS file.}
}
\details{
These functions support continuous weighted linear SKAT with rho equal to
zero. The SSD path uses complete minor allele calls, all variants in each
selected set, and default Beta(1, 25) weights. Use the prepared dosage path
for imputed data, variants retained after filtering, or saved custom weights.
\code{save_dosage_scan()} removes and reports membership rows for variants
with constant dosage across all supplied samples or zero dosage in every
sample included by the null model. This follows the standard SKAT dosage check
with default frequency estimation. Each selected test needs at least one
remaining variant, and the remaining count must match
\code{N.Marker.Test} when supplied. The function checks the reconstructed
statistic against \code{Q} before writing when full-precision \code{Q} is supplied.
This checks the aggregate score. Keep the original weights for the null distribution.
Join by the original text IDs, including leading zeros. If SKAT stripped
zeros, use its complete results in SSD order. If IDs collided, restore the
original text IDs in the complete results table before saving. The SSD path
uses the optional SKAT package. Saving reopens the SSD from its original paths
because SKAT keeps one SSD open at a time. Call \code{SKAT::Close_SSD()} when finished.
}
\value{
\code{open_ssd_with_ids()} returns an open SKAT SSD object with the SetIDs from
the original info file. The save functions write one RDS file and return its
path invisibly.
}
