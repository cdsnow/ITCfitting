"""
C_create_table_svg.py — Summary table of ITC thermodynamic parameters.

Reads the JSON output files produced by B_fit_itc.py (from real ITC data)
and renders an SVG summary table of key thermodynamic quantities.

When bootstrap results are available in the JSON, the bootstrap standard
error is used for the +/- column (more robust).  Otherwise, the analytic
covariance error is used.

Output: fit_output_analysis/itc_summary_table.svg
"""

import matplotlib.pyplot as plt
import json
import math


def format_val_err(val, err):
    """Format value ± error, rounding the error to 2 significant figures
    and matching the value's decimal places to the error's."""
    if err == 0:
        return f"{val:.2f} \u00b1 0"
    n = 2 - int(math.floor(math.log10(abs(err)))) - 1
    n = max(n, 0)
    fmt = f"{{:.{n}f}}"
    return f"{fmt.format(round(val, n))} \u00b1 {fmt.format(round(err, n))}"


def create_svg_table():
    datasets = [
        ('UBX-R1', 'fit_output_analysis/itc_ubx_r1_results.json'),
        ('UBX-R2', 'fit_output_analysis/itc_ubx_r2_results.json'),
        ('EVE-R1', 'fit_output_analysis/itc_eve_r1_results.json'),
        ('EVE-R2', 'fit_output_analysis/itc_eve_r2_results.json'),
    ]

    # Parameters to display: (JSON key, display label, unit scale factor)
    # JSON stores Kd in M; multiply by 1e6 to display in uM.
    # All energy quantities are already in kJ/mol.
    params_to_show = [
        ('N',   'N',                1.0),
        ('Kd',  'Kd',              1e6),    # M -> uM
        ('dH',  '\u0394H',         1.0),
        ('mTs', '-T\u0394S',       1.0),
        ('dG',  '\u0394G',         1.0),
    ]

    rows = []
    for name, json_path in datasets:
        try:
            with open(json_path) as f:
                res = json.load(f)
        except FileNotFoundError:
            rows.append([name, "JSON not found", "-", "-", "-", "-"])
            continue

        has_bootstrap = 'bootstrap' in res and res['bootstrap'] is not None

        row = [name]
        for param_key, _, scale in params_to_show:
            p = res['params'][param_key]
            val = p['value'] * scale
            # Prefer bootstrap SE when available; fall back to covariance
            if has_bootstrap and param_key in res['bootstrap']:
                err = res['bootstrap'][param_key]['std'] * scale
            else:
                err = p['error_cov'] * scale

            row.append(format_val_err(val, err))

        rows.append(row)

    # Render as matplotlib table
    plt.rcParams['svg.fonttype'] = 'none'  # Render text as text, not paths
    fig, ax = plt.subplots(figsize=(10, 3))
    ax.axis('off')
    ax.axis('tight')

    cols = ['Experiment', 'Stoichiometry (N)', 'Kd (\u00b5M)',
            '\u0394H (kJ/mol)', '-T\u0394S (kJ/mol)', '\u0394G (kJ/mol)']

    table = ax.table(cellText=rows, colLabels=cols, loc='center', cellLoc='center')
    table.auto_set_font_size(False)
    table.set_fontsize(11)
    table.scale(1.2, 1.8)

    for (row, col), cell in table.get_celld().items():
        if row == 0:
            cell.set_text_props(weight='bold')
            cell.set_facecolor('#e0e0e0')
        else:
            cell.set_facecolor('white')

    plt.title("ITC Thermodynamic Parameters (T = 298.15 K)", weight='bold', y=0.95)
    plt.tight_layout()
    plt.savefig('fit_output_analysis/itc_summary_table.svg')
    print("Saved fit_output_analysis/itc_summary_table.svg")


if __name__ == "__main__":
    create_svg_table()
