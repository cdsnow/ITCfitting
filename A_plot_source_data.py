"""
A_plot_source_data.py — QC visualisation of ITC data.

Reads the four data CSVs (headerless, two columns: molar_ratio, energy),
performs a quick Wiseman isotherm fit to each, and produces a 2x2 panel figure
for visual inspection.

This is a PHASE 1 quality-control step.  The fits here use relaxed initial
guesses and are intended only to verify shape and scale.  Formal fitting with
bootstrap uncertainties is done in B_fit_itc.py (phase 2).

Output: fit_output_analysis/combined_itc_plots.{png,svg}
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from B_fit_itc import wiseman_isotherm
from scipy.optimize import curve_fit
import os


def fit_and_plot(ax, csv_path, label, title):
    """Fit a single dataset and plot data + fit on the given axes."""
    print(f"Processing {label}...")
    df = pd.read_csv(csv_path, header=None, names=['molar_ratio', 'energy'])
    x = df['molar_ratio'].values
    y = df['energy'].values

    # Quick fit with relaxed initial guesses (not the same p0 as B_fit_itc.py,
    # which is fine — this is just for QC visualisation).
    p0 = [1.0, 10.0, -30.0, 0.0]
    bounds = ([0.1, 0.1, -1000, -50], [5.0, 1e7, 1000, 50])
    try:
        popt, pcov = curve_fit(wiseman_isotherm, x, y, p0=p0, bounds=bounds)

        ax.scatter(x, y, s=30, facecolors='none', edgecolors='black',
                   marker='s', label='Data')

        x_smooth = np.linspace(min(x) * 0.9, max(x) * 1.05, 200)
        ax.plot(x_smooth, wiseman_isotherm(x_smooth, *popt), 'r-',
                linewidth=1.5, label='Fit')

        # Annotate with approximate Kd (assumes [M] = 20 uM)
        # NOTE: this hardcoded concentration matches the default in B_fit_itc.py.
        # For a different [M], update here too.
        M_conc = 20e-6  # mol/L
        c = popt[1]     # Ka * [M]
        Kd = M_conc / c
        ax.text(0.95, 0.05,
                f"$K_d$ = {Kd*1e6:.1f} $\\mu$M\n$N$ = {popt[0]:.2f}",
                transform=ax.transAxes, ha='right', va='bottom',
                bbox=dict(facecolor='white', alpha=0.8, edgecolor='none'))

    except Exception as e:
        print(f"Fit failed for {label}: {e}")
        ax.scatter(x, y, label='Data (Fit Failed)')

    ax.set_title(title)
    ax.set_xlabel('Molar Ratio')
    ax.set_ylabel('kJ/mol')
    ax.grid(True, linestyle=':', alpha=0.6)


def main():
    plt.rcParams['svg.fonttype'] = 'none'
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    axes = axes.flatten()

    datasets = [
        ('source_data/itx_ubx_r1.csv', 'UBX-R1', 'UBX-R1'),
        ('source_data/itx_ubx_r2.csv', 'UBX-R2', 'UBX-R2'),
        ('source_data/itx_eve_r1.csv', 'EVE-R1', 'EVE-R1'),
        ('source_data/itx_eve_r2.csv', 'EVE-R2', 'EVE-R2'),
    ]

    for i, (csv, label, title) in enumerate(datasets):
        fit_and_plot(axes[i], csv, label, title)

    if not os.path.isdir('fit_output_analysis'): os.mkdir('fit_output_analysis')
    plt.tight_layout()
    plt.savefig('fit_output_analysis/combined_itc_plots.png', dpi=300)
    plt.savefig('fit_output_analysis/combined_itc_plots.svg')
    print("Saved fit_output_analysis/combined_itc_plots.png and .svg")


if __name__ == "__main__":
    main()
