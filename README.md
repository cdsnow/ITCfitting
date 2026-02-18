# ITC Fitting (Fig S17)

Fitting of ITC (Isothermal Titration Calorimetry) integrated-heat data for UBX
and EVE experiments to a Wiseman isotherm (1:1 binding model) to recover
thermodynamic parameters.

## Quick Start

```bash
./phase1_inspect_source_data.sh   # QC plots of source data
# ... inspect fit_output_analysis/combined_itc_plots.{png,svg} ...
./phase2_fit_data.sh              # Fit isotherms, generate tables
```

## Workflow

Scripts are lettered A-D to indicate execution order, split across two phases:

```
Phase 1 — Inspection & QC (phase1_inspect_source_data.sh)

  source_data/itx_*.csv
          |
          |  A_plot_source_data.py   (2x2 panel QC plot with quick fits)
          v
  fit_output_analysis/combined_itc_plots.{png,svg}


Phase 2 — Fitting & Analysis (phase2_fit_data.sh)

  source_data/itx_*.csv
          |
          |  B_fit_itc.py            (Wiseman isotherm curve_fit, optional bootstrap)
          v
  fit_output_analysis/*_results.{json,txt}  +  *_fit_result.png  +  *_comparison.svg
          |
          |  C_create_table_svg.py    (summary thermodynamic table)
          |  D_create_detailed_table.py (uncertainty comparison table)
          v
  fit_output_analysis/itc_summary_table.svg
  fit_output_analysis/itc_detailed_uncertainty.svg
```

## Directory Layout

```
.
├── source_data/                  # ITC integrated-heat data (molar_ratio, kJ/mol)
│   ├── itx_ubx_r1.csv
│   ├── itx_ubx_r2.csv
│   ├── itx_eve_r1.csv
│   └── itx_eve_r2.csv
│
├── fit_output_analysis/          # Fit results, plots, and summary tables
│   ├── combined_itc_plots.{png,svg}
│   ├── itc_*_results.{json,txt}
│   ├── itc_*_fit_result.png
│   ├── itc_*_comparison.svg
│   ├── itc_summary_table.svg
│   └── itc_detailed_uncertainty.svg
│
├── A_plot_source_data.py         # Step A: QC plot of source data
├── B_fit_itc.py                  # Step B: CSV -> fit results
├── C_create_table_svg.py         # Step C: summary parameter table
├── D_create_detailed_table.py    # Step D: uncertainty comparison table
├── phase1_inspect_source_data.sh # Runs step A
├── phase2_fit_data.sh            # Runs steps B-D
└── README.md
```

## Scripts

### A_plot_source_data.py

Reads the four source data CSVs, performs a quick Wiseman isotherm fit to each,
and produces a 2x2 panel figure for visual QC inspection.

```bash
python A_plot_source_data.py
```

### B_fit_itc.py

Fits the Wiseman isotherm to ITC data using `scipy.optimize.curve_fit`.
Reports N, c-value, Kd, Delta H, Delta G, -T Delta S with covariance-based
uncertainties.  Optional bootstrap error estimation via `--bootstrap N`.
Use `--seed` for reproducible bootstrap results.

See the module docstring for detailed documentation of the model, limitations,
and JSON output schema.

```bash
python B_fit_itc.py source_data/itx_eve_r1.csv \
    --concentration 20e-6 \
    --output-prefix fit_output_analysis/itc_eve_r1 \
    --bootstrap 1000 \
    --seed 42
```

### C_create_table_svg.py

Generates an SVG summary table of thermodynamic parameters across experiments.
Reads the JSON output from B_fit_itc.py (no re-fitting), so values are exactly
consistent with the authoritative results.  Uses bootstrap SE when available,
falls back to covariance error otherwise.

```bash
python C_create_table_svg.py
```

### D_create_detailed_table.py

Generates a detailed uncertainty comparison table (covariance vs. bootstrap).

```bash
python D_create_detailed_table.py
```

## Experiments

| Label  | Source CSV        |
|--------|-------------------|
| UBX-R1 | itx_ubx_r1.csv   |
| UBX-R2 | itx_ubx_r2.csv   |
| EVE-R1 | itx_eve_r1.csv   |
| EVE-R2 | itx_eve_r2.csv   |

## Dependencies

- Python 3.x
- numpy, pandas, scipy, matplotlib

## Notes & Caveats

- **Concentration**: Assumed macromolecule concentration: 20 uM (default in `B_fit_itc.py`).
  Uncertainty in [M] is NOT propagated into Kd/DeltaG errors.
- **Temperature**: Assumed 298.15 K — confirm against experimental conditions.
- **Fitting**: Uses unweighted least squares (all data points weighted equally).
  The bootstrap provides a more robust uncertainty estimate than the covariance.
- **Model**: Single-set-of-identical-sites (1:1 binding). Not appropriate for
  cooperative binding or multiple distinct binding sites.
- All scripts should be run from the project root directory.
