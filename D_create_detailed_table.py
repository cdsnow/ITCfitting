"""
D_create_detailed_table.py — Detailed uncertainty comparison table.

Reads the JSON output from B_fit_itc.py (which contains both covariance-based
and bootstrap uncertainty estimates) and renders a side-by-side comparison
table.  This allows reviewers to assess whether the analytic covariance
errors are consistent with the empirical bootstrap errors.

Large disagreements may indicate:
  - Non-Gaussian residuals (covariance assumes Gaussian)
  - Strong parameter correlations poorly captured by the linear approximation
  - Sensitivity to outliers in the data

Output: fit_output_analysis/itc_detailed_uncertainty.svg
"""

import numpy as np
import matplotlib.pyplot as plt
import json
import math


def format_val_err(val, err):
    """
    Format a value +/- error string with the error rounded to 2 significant
    figures and the value rounded to the same decimal place.

    Examples:
        format_val_err(3.456, 0.12)  -> "3.46 +/- 0.12"
        format_val_err(123.4, 5.67)  -> "123.4 +/- 5.7"  (2 sig figs on error)
    """
    if np.isnan(err) or err == 0:
        return f"{val:.2f} \u00b1 {err:.2f}"

    try:
        # Number of decimal places to keep: 2 sig figs on the error
        n = 2 - int(math.floor(math.log10(abs(err)))) - 1
        err_rnd = round(err, n)
        val_rnd = round(val, n)

        fmt = "{:." + str(max(0, n)) + "f}"
        return f"{fmt.format(val_rnd)} \u00b1 {fmt.format(err_rnd)}"
    except Exception:
        return f"{val:.2f} \u00b1 {err:.2f}"


def round_sig(e, n_sig=2):
    """Round a number to n_sig significant figures."""
    if e == 0:
        return 0
    return round(e, n_sig - int(math.floor(math.log10(abs(e)))) - 1)


def format_recommendation(val, boot_err):
    """
    Format a "recommended reporting" string using the bootstrap error
    to set the precision (2 sig figs on the error).
    """
    if boot_err == 0:
        return f"{val:.2f}"
    try:
        n = 2 - int(math.floor(math.log10(abs(boot_err)))) - 1
        err_rnd = round(boot_err, n)
        val_rnd = round(val, n)
        if n <= 0:
            return f"{int(val_rnd)} \u00b1 {int(err_rnd)}"
        else:
            fmt = "{:." + str(n) + "f}"
            return f"{fmt.format(val_rnd)} \u00b1 {fmt.format(err_rnd)}"
    except Exception:
        return f"{val:.2f} \u00b1 {boot_err:.2f}"


def create_detailed_svg_table():
    datasets = [
        ('UBX-R1', 'fit_output_analysis/itc_ubx_r1_results.json'),
        ('UBX-R2', 'fit_output_analysis/itc_ubx_r2_results.json'),
        ('EVE-R1', 'fit_output_analysis/itc_eve_r1_results.json'),
        ('EVE-R2', 'fit_output_analysis/itc_eve_r2_results.json'),
    ]

    # Parameters to display, with JSON key, display label, and unit scaling.
    # JSON stores Kd in M; multiply by 1e6 to display in uM.
    # JSON stores dS in kJ/(mol*K); mTs (-T*dS) is displayed in kJ/mol.
    params_to_show = [
        ('Kd',  'Kd (uM)',          1e6),
        ('dH',  '\u0394H (kJ/mol)', 1.0),
        ('mTs', '-T\u0394S (kJ/mol)', 1.0),
        ('N',   'Stoichiometry',     1.0),
        ('dG',  '\u0394G (kJ/mol)', 1.0),
    ]

    rows = []

    for name, json_path in datasets:
        try:
            with open(json_path) as f:
                res = json.load(f)
        except FileNotFoundError:
            print(f"WARNING: {json_path} not found — skipping {name}")
            rows.append([name, "", "", "", "", "", ""])
            continue

        # Experiment header row (empty value columns)
        rows.append([name, "", "", "", "", "", ""])

        has_bootstrap = 'bootstrap' in res and res['bootstrap'] is not None

        for param_key, param_label, scale in params_to_show:
            p_data = res['params'][param_key]

            val      = p_data['value'] * scale
            cov_err  = p_data['error_cov'] * scale

            cov_err_rnd  = round_sig(cov_err)

            if has_bootstrap and param_key in res['bootstrap']:
                b_data = res['bootstrap'][param_key]
                boot_err = b_data['std'] * scale
                boot_err_rnd = round_sig(boot_err)
                rec_str      = format_recommendation(val, boot_err)
            else:
                boot_err = float('nan')
                boot_err_rnd = float('nan')
                # Fall back to covariance error for recommendation
                rec_str = format_recommendation(val, cov_err)

            rows.append([
                f"  {param_label}",
                f"{val:.4g}",
                f"{cov_err:.4g}",
                f"{cov_err_rnd:.4g}",
                f"{boot_err:.4g}" if not np.isnan(boot_err) else "N/A",
                f"{boot_err_rnd:.4g}" if not np.isnan(boot_err_rnd) else "N/A",
                rec_str,
            ])

    # --- Render table ---
    plt.rcParams['svg.fonttype'] = 'none'
    fig_height = len(rows) * 0.4 + 1
    fig, ax = plt.subplots(figsize=(10, fig_height))
    ax.axis('off')

    columns = ['Parameter', 'Value',
               'Cov. Err (Raw)', 'Cov. Err (SigFig)',
               'Boot. Err (Raw)', 'Boot. Err (SigFig)',
               'Rec. Reporting']

    table = ax.table(cellText=rows, colLabels=columns, loc='center', cellLoc='left')
    table.auto_set_font_size(False)
    table.set_fontsize(10)
    table.scale(1.5, 1.5)

    for (row, col), cell in table.get_celld().items():
        if row == 0:
            cell.set_text_props(weight='bold')
            cell.set_facecolor('#dddddd')
        else:
            data_row = rows[row - 1]
            if data_row[1] == "":  # experiment header row
                cell.set_facecolor('#f0f0f0')
                cell.set_text_props(weight='bold')
            else:
                if col == 6:       # recommendation column
                    cell.set_text_props(weight='bold', color='blue')
                cell.set_facecolor('white')

    plt.title("Detailed Uncertainty Critique (Covariance vs Bootstrap)",
              weight='bold', y=0.98)
    plt.tight_layout()
    plt.savefig('fit_output_analysis/itc_detailed_uncertainty.svg')
    print("Saved fit_output_analysis/itc_detailed_uncertainty.svg")


if __name__ == "__main__":
    create_detailed_svg_table()
