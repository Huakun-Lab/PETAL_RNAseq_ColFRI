#!/usr/bin/env bash
# Render the Figure 5 panels from the tables in data/. Output: figures_out/
#
#   bash figures/run_all.sh
#
# Requires R with cairo support and the Arial font available to cairo.
# No R packages beyond base/grDevices/stats are used.
set -euo pipefail
cd "$(dirname "$0")"
RSCRIPT=${RSCRIPT:-Rscript}
run () { echo "== $1"; "$RSCRIPT" --encoding=UTF-8 "$1"; }

run Fig5a_VIN3_coverage.R
run Fig5b_PP2A_coverage.R
run Fig5c_nuc_cyt_distribution.R
run Fig5e_nuc_cyt_NV_vs_6WV.R
