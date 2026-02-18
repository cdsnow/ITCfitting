#!/usr/bin/env bash
#
# phase1_inspect_source_data.sh — Generate QC plots of the real ITC data.
#
# The data CSVs (itx_*.csv) were provided directly by collaborators
#
# After this script finishes, inspect the plots in fit_output_analysis/ to
# verify the data look reasonable before proceeding to phase2_fit_data.sh.
#
set -euo pipefail

echo "=========================================="
echo "Step A: Generate QC plots of real ITC data"
echo "=========================================="

python A_plot_source_data.py

echo ""
echo "=========================================="
echo "Phase 1 complete."
echo ""
echo "  QC plots:  fit_output_analysis/combined_itc_plots.{png,svg}"
echo ""
echo "When satisfied, run:  ./phase2_fit_data.sh"
echo "=========================================="
