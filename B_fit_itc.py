"""
B_fit_itc.py — Fit ITC integrated heat data to a Wiseman isotherm model.

MODEL
-----
Uses the single-set-of-identical-sites (1:1 binding) Wiseman isotherm to fit
the differential heat per injection (kJ/mol of injectant) as a function of
molar ratio r = [Ligand]_total / [Macromolecule]_total.

The four fitted parameters are:
  n       — apparent stoichiometry (sites per macromolecule)
  c       — dimensionless product Ka * [M]_total  (see NOTE below)
  delta_h — molar enthalpy of binding  (kJ/mol)
  offset  — heat of dilution / baseline  (kJ/mol)

NOTE ON THE c PARAMETER
  In this code, c = Ka * [M].  This differs from the traditional Wiseman
  c-value (c_W = n * Ka * [M]) by a factor of n.  The formulas below are
  algebraically equivalent to the standard textbook form — the factor of n
  cancels between numerator and denominator of the isotherm — so the fit is
  correct, but the reported "c-value" here is c_W/n.  Keep this in mind when
  comparing to literature c-values (which include n).

THERMODYNAMIC OUTPUTS
  Ka  = c / [M]               (association constant, M^-1)
  Kd  = [M] / c               (dissociation constant, M)
  ΔG  = RT ln(Kd)             (standard Gibbs free energy, kJ/mol)
  −TΔS = ΔG − ΔH             (entropic contribution, kJ/mol)

UNCERTAINTY
  Two methods are provided:
  1. Analytic propagation from the scipy curve_fit covariance matrix.
  2. Optional residual-resampling bootstrap (--bootstrap N).
  The analytic method uses the FULL covariance matrix (including off-diagonal
  terms) for derived quantities that depend on multiple fitted parameters.

LIMITATIONS / CAVEATS
  1. UNWEIGHTED LEAST SQUARES.  All data points are weighted equally.  The
     covariance errors assume i.i.d. Gaussian residuals.  If injection volumes
     vary (common: first injection is often a half-volume) or if certain points
     are inherently noisier, a weighted fit would be more appropriate.  In
     practice, the bootstrap provides a more robust uncertainty estimate.

  2. FIXED TEMPERATURE.  T = 298.15 K is hardcoded.  If the experiment was
     performed at a different temperature, DeltaG and -T*DeltaS will be wrong.
     (DeltaH is unaffected since it is a direct fit parameter.)

  3. CONCENTRATION UNCERTAINTY.  The macromolecule concentration [M] is treated
     as an exact known quantity.  Any experimental uncertainty in [M] propagates
     into Ka/Kd and DeltaG but is NOT captured by the covariance or bootstrap
     analysis here.  For a full error budget, propagate [M] uncertainty externally.

  4. MODEL APPLICABILITY.  The single-set-of-identical-sites model assumes 1:1
     binding with equivalent, independent sites.  It is NOT appropriate for:
     - Cooperative binding (Hill coefficient != 1)
     - Multiple binding sites with different affinities (sequential model)
     - Ligand-induced conformational changes that alter binding site availability

JSON OUTPUT SCHEMA
  The JSON file contains these top-level keys:
    input_file        : str   — path to input CSV
    concentration_M   : float — [M] in mol/L
    temperature_K     : float — T in Kelvin
    bootstrap_trials  : int   — number of requested bootstrap trials
    params            : dict  — fitted and derived parameters (see 'units' for scaling)
    units             : dict  — unit for each parameter key
    bootstrap         : dict  — (only if bootstrap was run AND succeeded)
                                bootstrap std dev for each parameter

  Each entry in 'params' has:  { "value": float, "error_cov": float }
  Each entry in 'bootstrap' has:  { "std": float }

  Unit conventions:
    Kd     : M       (multiply by 1e6 for uM)
    dH     : kJ/mol  (sign: negative = exothermic)
    dG     : kJ/mol  (sign: negative = favourable)
    mTs    : kJ/mol  (-T*DeltaS; positive = entropy penalty)
    dS     : kJ/(mol*K)
    offset : kJ/mol

USAGE
  python B_fit_itc.py source_data/itx_ubx_r1.csv \\
      --concentration 20e-6 \\
      --output-prefix fit_output_analysis/itc_ubx_r1 \\
      --bootstrap 1000 \\
      --seed 42
"""

import sys
import pandas as pd
import numpy as np
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt
import argparse
import json


# ---------------------------------------------------------------------------
# Wiseman isotherm model
# ---------------------------------------------------------------------------

def wiseman_isotherm(x, n, c, delta_h, offset):
    """
    Wiseman isotherm for single-set-of-identical-sites (1:1) binding.

    Parameters
    ----------
    x       : array-like  — molar ratio  r = [L]_total / [M]_total
    n       : float       — stoichiometry  (binding sites per macromolecule)
    c       : float       — Ka * [M]_total  (dimensionless; see module note)
    delta_h : float       — enthalpy of binding  (kJ/mol)
    offset  : float       — baseline heat of dilution  (kJ/mol)

    Returns
    -------
    y : array — differential heat per injection  (kJ/mol of injectant)

    Derivation
    ----------
    Starting from the single-site equilibrium:

        Ka = Theta / ((1 - Theta) * ([L]_free))

    where Theta is the fraction of binding sites occupied, one obtains the
    total heat Q = n * [M] * V0 * DeltaH * Theta.  The quantity plotted in
    ITC is dQ/d(ligand added), normalised per mole of injectant.  Taking the
    derivative of Theta with respect to r = [L]_total / [M]_total gives the
    closed-form Wiseman equation.

    In the standard Wiseman parameterisation (c_W = n * Ka * [M]):

        y(r) = DeltaH/2 * [1 + (1 - r/n - 1/c_W)
                               / sqrt((1 + r/n + 1/c_W)^2 - 4*r/n)]
               + offset

    Multiplying numerator and denominator inside the brackets by n, and
    substituting c_code = c_W / n = Ka * [M], yields the equivalent form
    used here:

        B = n + r + 1/c_code
        y(r) = offset + DeltaH/2 * [1 + (n - r - 1/c_code) / sqrt(B^2 - 4*n*r)]

    Limiting behaviour (useful for sanity-checking):
      - r -> 0  (all ligand binds):   y -> offset + DeltaH
      - r >> n  (sites saturated):     y -> offset
      - r = n   (stoichiometric pt):   y ~ offset + DeltaH/2  (for large c)
    """
    # B^2 - 4*n*r is the discriminant of the quadratic in Theta
    term_b = n + x + (1.0 / c)
    discriminant = term_b**2 - 4.0 * n * x

    # Clamp to zero: floating-point issues can make this slightly negative
    # when the optimizer explores extreme parameter space during fitting.
    discriminant = np.maximum(discriminant, 0.0)

    root = np.sqrt(discriminant)

    y = offset + (delta_h / 2.0) * (1.0 + (n - x - (1.0 / c)) / root)
    return y


# ---------------------------------------------------------------------------
# Main fitting pipeline
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description="Fit ITC data to Wiseman isotherm")
    parser.add_argument("input_csv", help="Path to data CSV (two columns: molar_ratio, energy; header optional)")
    parser.add_argument("--concentration", type=float, default=20e-6,
                        help="Total macromolecule concentration [M] in mol/L (default 20e-6 = 20 uM)")
    parser.add_argument("--output-prefix", default="itc",
                        help="Path/prefix for output files (_results.txt, _results.json, _fit_result.png, _comparison.svg)")
    parser.add_argument("--bootstrap", type=int, default=0,
                        help="Number of residual-resampling bootstrap trials (default 0 = skip)")
    parser.add_argument("--seed", type=int, default=None,
                        help="Random seed for bootstrap reproducibility (default: None = non-reproducible)")

    args = parser.parse_args()

    # ------------------------------------------------------------------
    # Load data (supports both headerless and header CSVs)
    # ------------------------------------------------------------------
    df = pd.read_csv(args.input_csv, header=None, names=['molar_ratio', 'energy'])
    # If the file had a header row, the first row will contain non-numeric strings;
    # re-read with header in that case.
    if df['molar_ratio'].dtype == object:
        df = pd.read_csv(args.input_csv)
    x_data = df['molar_ratio'].values    # r = [L]/[M], dimensionless
    y_data = df['energy'].values          # kJ/mol of injectant

    # ------------------------------------------------------------------
    # Nonlinear least-squares fit
    # ------------------------------------------------------------------
    # Initial guesses — chosen to be broadly reasonable for typical ITC data.
    # The optimizer is fairly robust to these as long as bounds are sensible.
    p0 = [0.6, 100.0, -30.0, 3.5]       # [n, c, delta_h, offset]
    bounds = (
        [0.1,  0.1,   -1000.0, -20.0],  # lower bounds
        [5.0,  1e7,    1000.0,  20.0]    # upper bounds
    )

    try:
        # popt: [n, c, delta_h, offset]
        # pcov: 4x4 covariance matrix of the fitted parameters
        #   pcov[i,j] = Cov(param_i, param_j)
        #   Diagonal elements are variances: Var(param_i) = pcov[i,i]
        popt, pcov = curve_fit(wiseman_isotherm, x_data, y_data, p0=p0, bounds=bounds)
    except Exception as e:
        print(f"Fit failed: {e}")
        sys.exit(1)

    n, c, delta_h, offset = popt

    # Standard errors from the diagonal of the covariance matrix.
    # These are valid IF the model is correct and residuals are i.i.d. normal.
    perr = np.sqrt(np.diag(pcov))
    # perr = [sigma_n, sigma_c, sigma_delta_h, sigma_offset]

    # ------------------------------------------------------------------
    # Derived thermodynamic parameters
    # ------------------------------------------------------------------
    # Physical constants and conditions
    T = 298.15                   # Temperature in Kelvin (25 C — standard ITC assumption)
    R = 8.314e-3                 # Gas constant in kJ/(mol*K)
    M_conc = args.concentration  # [M]_total in mol/L

    # --- Association / dissociation constants ---
    #   c = Ka * [M]   =>   Ka = c / [M]   and   Kd = 1/Ka = [M] / c
    Ka = c / M_conc              # association constant  (M^-1)
    Kd = M_conc / c              # dissociation constant (M)

    # --- Gibbs free energy ---
    #   DeltaG = -RT ln(Ka)  =  RT ln(Kd)
    #   Units: kJ/mol  (because R is in kJ/(mol*K))
    delta_g = R * T * np.log(Kd)

    # --- Entropic contribution ---
    #   From the Gibbs equation:  DeltaG = DeltaH - T*DeltaS
    #   Rearranging:  -T*DeltaS = DeltaG - DeltaH
    #   Units: kJ/mol
    minus_T_delta_s = delta_g - delta_h

    # ------------------------------------------------------------------
    # Analytic uncertainty propagation (from covariance matrix)
    # ------------------------------------------------------------------
    # Parameter indices in popt / pcov:
    #   0 = n,  1 = c,  2 = delta_h,  3 = offset

    sigma_c  = perr[1]       # standard error of c
    sigma_dh = perr[2]       # standard error of delta_h

    # --- Uncertainty in Kd ---
    #   Kd = [M] / c
    #   dKd/dc = -[M] / c^2 = -Kd / c
    #   Var(Kd) = (dKd/dc)^2 * Var(c)
    #   sigma_Kd = (Kd / c) * sigma_c
    #   (Only c contributes; [M] is a known constant, not a fitted param.)
    d_Kd = Kd * (sigma_c / c)

    # --- Uncertainty in DeltaG ---
    #   DeltaG = RT * ln([M]/c) = RT * (ln[M] - ln(c))
    #   dG/dc  = RT * (-1/c)
    #   Var(DeltaG) = (RT/c)^2 * Var(c)
    #   sigma_DeltaG = (RT/c) * sigma_c
    d_delta_g = R * T * (sigma_c / c)

    # --- Uncertainty in -T*DeltaS ---
    #   Let Y = -T*DeltaS = DeltaG - DeltaH
    #   Y depends on two fitted parameters: c (through DeltaG) and delta_h.
    #   Partial derivatives:
    #     dY/dc      = dG/dc = -RT/c
    #     dY/d(dH)   = -1
    #
    #   Full covariance-based error propagation (NOT assuming independence):
    #     Var(Y) = (dY/dc)^2 * Var(c)
    #            + (dY/ddH)^2 * Var(dH)
    #            + 2 * (dY/dc) * (dY/ddH) * Cov(c, dH)
    #
    #   This correctly accounts for any correlation between c and delta_h
    #   in the fit, which can be significant for ITC data.
    deriv_Y_c  = -R * T / c   # dY/dc
    deriv_Y_dh = -1.0          # dY/d(delta_h)

    var_c       = pcov[1, 1]   # Var(c)
    var_dh      = pcov[2, 2]   # Var(delta_h)
    cov_c_dh    = pcov[1, 2]   # Cov(c, delta_h)

    var_minus_T_delta_s = (
        deriv_Y_c**2  * var_c
        + deriv_Y_dh**2 * var_dh
        + 2.0 * deriv_Y_c * deriv_Y_dh * cov_c_dh
    )
    # Guard against numerical issues: a valid covariance matrix guarantees
    # non-negative variance, but near-singular fits can violate this.
    if var_minus_T_delta_s < 0:
        print(f"WARNING: Var(-T*DeltaS) = {var_minus_T_delta_s:.4e} < 0; "
              "covariance matrix may be unreliable.  Clamping to 0.")
        var_minus_T_delta_s = 0.0

    d_minus_T_delta_s = np.sqrt(var_minus_T_delta_s)

    # --- Uncertainty in DeltaS ---
    #   DeltaS = -(-T*DeltaS) / T = -(DeltaG - DeltaH) / T
    #   sigma_DeltaS = sigma_(-T*DeltaS) / T
    #   Units: kJ/(mol*K)  (multiply by 1000 for J/(mol*K) in output)
    d_delta_s = d_minus_T_delta_s / T

    # ------------------------------------------------------------------
    # Bootstrap uncertainty estimation (optional)
    # ------------------------------------------------------------------
    # Method: residual resampling (Efron, 1979).
    #   1. Compute residuals from the best fit.
    #   2. For each trial, resample residuals with replacement and add to the
    #      model prediction to create synthetic data.
    #   3. Re-fit each synthetic dataset and compute derived parameters.
    #   4. Report the standard deviation across trials as the bootstrap SE.
    #
    # This captures model mis-specification and non-Gaussian errors better
    # than the analytic covariance, but is stochastic.
    #
    bootstrap_results = None
    if args.bootstrap > 0:
        if args.seed is not None:
            np.random.seed(args.seed)
            print(f"\nRunning {args.bootstrap} bootstrap trials (seed={args.seed})...")
        else:
            print(f"\nRunning {args.bootstrap} bootstrap trials (no seed — not reproducible)...")
        residuals = y_data - wiseman_isotherm(x_data, *popt)
        y_model_best = wiseman_isotherm(x_data, *popt)

        boot_params = []

        for i in range(args.bootstrap):
            # Resample residuals with replacement
            res_resampled = np.random.choice(residuals, size=len(residuals), replace=True)
            y_synthetic = y_model_best + res_resampled

            try:
                p_boot, _ = curve_fit(wiseman_isotherm, x_data, y_synthetic,
                                      p0=popt, bounds=bounds)

                # Derived parameters for this bootstrap trial
                n_b, c_b, h_b, off_b = p_boot
                Kd_b  = M_conc / c_b
                dG_b  = R * T * np.log(Kd_b)
                mTs_b = dG_b - h_b
                dS_b  = -mTs_b / T

                boot_params.append([n_b, c_b, h_b, off_b, Kd_b, dG_b, mTs_b, dS_b])

            except Exception:
                continue  # skip failed fits (rare but possible for wild resamples)

        n_successful = len(boot_params)
        print(f"  {n_successful}/{args.bootstrap} bootstrap fits succeeded.")

        if n_successful == 0:
            print("WARNING: All bootstrap fits failed. Bootstrap results will be omitted.")
        elif n_successful == 1:
            print("WARNING: Only 1 bootstrap fit succeeded — cannot compute SE. "
                  "Bootstrap results will be omitted.")
        else:
            boot_params = np.array(boot_params)
            boot_mean = np.mean(boot_params, axis=0)
            # ddof=1: sample standard deviation (Bessel's correction).
            # Requires n >= 2; the n_successful == 1 case is handled above.
            boot_std  = np.std(boot_params, axis=0, ddof=1)

            # Column indices: 0:n, 1:c, 2:dH, 3:offset, 4:Kd, 5:dG, 6:-TdS, 7:dS
            bootstrap_results = {
                'n':   (boot_mean[0], boot_std[0]),
                'c':   (boot_mean[1], boot_std[1]),
                'h':   (boot_mean[2], boot_std[2]),
                'off': (boot_mean[3], boot_std[3]),
                'Kd':  (boot_mean[4], boot_std[4]),
                'dG':  (boot_mean[5], boot_std[5]),
                'mTs': (boot_mean[6], boot_std[6]),
                'dS':  (boot_mean[7], boot_std[7]),
            }

    # ------------------------------------------------------------------
    # Text results
    # ------------------------------------------------------------------
    results = [
        f"ITC Fitting Results for {args.input_csv}",
        "================================================",
        "",
        "Input Parameters:",
        f"  [Macromolecule]: {M_conc*1e6:.1f} uM",
        f"  Assumed Temperature: {T} K (WARNING: confirm experimental T)",
        "",
        "Fitted Parameters (error = sqrt of covariance diagonal):",
        f"  Stoichiometry (N):  {n:.3f} +/- {perr[0]:.3f}",
        f"  c-value (Ka*[M]):   {c:.1f} +/- {perr[1]:.1f}"
            f"   (NOTE: traditional Wiseman c = n*Ka*[M] = {n*c:.1f})",
        f"  Enthalpy (DeltaH):  {delta_h:.2f} +/- {sigma_dh:.2f} kJ/mol",
        f"  Offset:             {offset:.2f} +/- {perr[3]:.2f} kJ/mol",
        "",
        "Derived Thermodynamics (error = full covariance propagation):",
        f"  Ka:       {Ka:.3e} M^-1",
        f"  Kd:       {Kd*1e6:.2f} +/- {d_Kd*1e6:.2f} uM  ({(d_Kd/Kd)*100:.1f}% relative)",
        f"  DeltaG:   {delta_g:.2f} +/- {d_delta_g:.2f} kJ/mol",
        f"  DeltaH:   {delta_h:.2f} +/- {sigma_dh:.2f} kJ/mol",
        f"  -T*DeltaS: {minus_T_delta_s:.2f} +/- {d_minus_T_delta_s:.2f} kJ/mol",
        f"  DeltaS:   {1000*(-minus_T_delta_s)/T:.1f} +/- {1000*d_delta_s:.1f} J/(mol*K)",
    ]

    if bootstrap_results:
        results.extend([
            "",
            f"Bootstrap Analysis ({args.bootstrap} trials, {n_successful} succeeded):",
            "------------------------------------------------",
            "Parameter          | Covariance Error | Bootstrap StdDev",
            "-------------------|------------------|-----------------",
            f"N                  | {perr[0]:.4f}           | {bootstrap_results['n'][1]:.4f}",
            f"c-value            | {perr[1]:.1f}             | {bootstrap_results['c'][1]:.1f}",
            f"Delta H (kJ/mol)   | {sigma_dh:.2f}             | {bootstrap_results['h'][1]:.2f}",
            f"Kd (uM)            | {d_Kd*1e6:.2f}             | {bootstrap_results['Kd'][1]*1e6:.2f}",
            f"Delta G (kJ/mol)   | {d_delta_g:.2f}             | {bootstrap_results['dG'][1]:.2f}",
            f"-T Delta S (kJ/mol)| {d_minus_T_delta_s:.2f}             | {bootstrap_results['mTs'][1]:.2f}",
        ])

    out_txt = f"{args.output_prefix}_results.txt"
    print("\n".join(results))
    with open(out_txt, 'w') as f:
        f.write("\n".join(results))

    # ------------------------------------------------------------------
    # JSON export
    # ------------------------------------------------------------------
    # All values in SI-adjacent units:
    #   Kd in M (not uM), energies in kJ/mol, DeltaS in kJ/(mol*K).
    # Consumers that want uM or J/(mol*K) should scale accordingly.
    json_results = {
        'input_file': args.input_csv,
        'concentration_M': M_conc,
        'temperature_K': T,
        'bootstrap_trials': args.bootstrap,
        'params': {
            'N':      {'value': float(n),              'error_cov': float(perr[0])},
            'c':      {'value': float(c),              'error_cov': float(perr[1])},
            'dH':     {'value': float(delta_h),        'error_cov': float(sigma_dh)},
            'offset': {'value': float(offset),         'error_cov': float(perr[3])},
            'Kd':     {'value': float(Kd),             'error_cov': float(d_Kd)},
            'dG':     {'value': float(delta_g),        'error_cov': float(d_delta_g)},
            'mTs':    {'value': float(minus_T_delta_s),'error_cov': float(d_minus_T_delta_s)},
            'dS':     {'value': float(-minus_T_delta_s / T), 'error_cov': float(d_delta_s)},
        },
        'units': {
            'Kd': 'M', 'dH': 'kJ/mol', 'dG': 'kJ/mol',
            'mTs': 'kJ/mol', 'dS': 'kJ/(mol*K)', 'offset': 'kJ/mol',
        },
    }

    if bootstrap_results:
        json_results['bootstrap'] = {
            'N':      {'std': float(bootstrap_results['n'][1])},
            'c':      {'std': float(bootstrap_results['c'][1])},
            'dH':     {'std': float(bootstrap_results['h'][1])},
            'offset': {'std': float(bootstrap_results['off'][1])},
            'Kd':     {'std': float(bootstrap_results['Kd'][1])},
            'dG':     {'std': float(bootstrap_results['dG'][1])},
            'mTs':    {'std': float(bootstrap_results['mTs'][1])},
            'dS':     {'std': float(bootstrap_results['dS'][1])},
        }

    with open(f"{args.output_prefix}_results.json", 'w') as f:
        json.dump(json_results, f, indent=2)
    print(f"Saved results to {args.output_prefix}_results.json")

    # ------------------------------------------------------------------
    # Plot: fit result
    # ------------------------------------------------------------------
    plt.rcParams['svg.fonttype'] = 'none'  # Render text as text, not paths
    fig, ax = plt.subplots(figsize=(8, 5))

    # Data points (open squares, matching typical ITC style)
    ax.scatter(x_data, y_data, s=40, facecolors='none', edgecolors='black',
               label='Data', marker='s')

    # Fitted curve (smooth)
    x_smooth = np.linspace(min(x_data) * 0.9, max(x_data) * 1.05, 200)
    ax.plot(x_smooth, wiseman_isotherm(x_smooth, *popt), 'r-', linewidth=1.5,
            label='Wiseman Fit')

    ax.set_xlabel('Molar Ratio')
    ax.set_ylabel('kJ/mol of Injectant')
    ax.set_title(f"ITC Fit: {args.output_prefix}")
    ax.set_ylim(min(y_data) - 5, max(y_data) + 5)
    ax.legend()
    ax.grid(True, linestyle=':', alpha=0.6)
    fig.tight_layout()

    # Save both PNG and SVG from the same figure
    fig.savefig(f"{args.output_prefix}_fit_result.png", dpi=300)
    fig.savefig(f"{args.output_prefix}_comparison.svg")
    plt.close(fig)
    print(f"Plots saved to {args.output_prefix}_fit_result.png and _comparison.svg")


if __name__ == "__main__":
    main()
