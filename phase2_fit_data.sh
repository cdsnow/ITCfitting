#!/usr/bin/env bash
#
# phase2_fit_data.sh — Fit Wiseman isotherms to real ITC data and
# generate summary tables.  Run this after verifying the output of
# phase1_inspect_source_data.sh.
#
set -euo pipefail

echo "=========================================="
echo "Step B: Fit Wiseman isotherm to each dataset"
echo "=========================================="

python B_fit_itc.py \
    source_data/itx_ubx_r1.csv \
    --concentration 20e-6 \
    --output-prefix fit_output_analysis/itc_ubx_r1 \
    --bootstrap 1000 \
    --seed 42

python B_fit_itc.py \
    source_data/itx_ubx_r2.csv \
    --concentration 20e-6 \
    --output-prefix fit_output_analysis/itc_ubx_r2 \
    --bootstrap 1000 \
    --seed 42

python B_fit_itc.py \
    source_data/itx_eve_r1.csv \
    --concentration 20e-6 \
    --output-prefix fit_output_analysis/itc_eve_r1 \
    --bootstrap 1000 \
    --seed 42

python B_fit_itc.py \
    source_data/itx_eve_r2.csv \
    --concentration 20e-6 \
    --output-prefix fit_output_analysis/itc_eve_r2 \
    --bootstrap 1000 \
    --seed 42

echo ""
echo "=========================================="
echo "Step C: Summary parameter table"
echo "=========================================="

python C_create_table_svg.py

echo ""
echo "=========================================="
echo "Step D: Detailed uncertainty comparison table"
echo "=========================================="

python D_create_detailed_table.py

echo ""
echo "=========================================="
echo "Phase 2 complete.  All outputs in fit_output_analysis/"
echo "=========================================="
