#!/bin/sh
# Reproduce the numerical evidence from a previously installed QuadTail build.
set -eu
repo=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
cd "$repo"
work=${QUADTAIL_WORK:-"$repo/.work"}
export QUADTAIL_WORK="$work"
scratch=${QUADTAIL_VALIDATION_TMP:-"$work/tmp"}
mkdir -p "$scratch"
export TMPDIR
TMPDIR=$(CDPATH= cd -- "$scratch" && pwd)
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export R_LIBS_USER="${R_LIBS_USER:-$work/library}"
python=${QUADTAIL_PYTHON:-"$work/venv/bin/python"}
if [ -z "${QUADTAIL_BACH:-}" ] && [ -x "$work/bach/bach" ]; then
    export QUADTAIL_BACH="$work/bach/bach"
fi

Rscript --vanilla validation/get_data.R
Rscript --vanilla validation/check_binary64.R
Rscript --vanilla validation/check_ridge_calibration.R
Rscript --vanilla validation/check_decisions.R
Rscript --vanilla validation/precision_audit.R
"$python" validation/precision_audit.py
"$python" validation/make_extreme_references.py
Rscript --vanilla validation/check_extremes.R
"$python" validation/check_references.py
"$python" validation/make_references.py
"$python" validation/check_certificates.py
"$python" validation/ridge_reference.py
"$python" validation/check_bach_precision.py
Rscript --vanilla validation/benchmark.R
"$python" validation/compare_external.py
"$python" validation/check_endpoints.py
Rscript --vanilla validation/assemble.R
Rscript --vanilla validation/match_accuracy.R
Rscript --vanilla validation/ridge_analysis.R
Rscript --vanilla validation/sweep_r.R
"$python" validation/sweep_external.py
Rscript --vanilla validation/sweep_report.R
"$python" validation/workload_latency.py
"$python" validation/test_workload_latency.py
Rscript --vanilla validation/plot_performance.R
