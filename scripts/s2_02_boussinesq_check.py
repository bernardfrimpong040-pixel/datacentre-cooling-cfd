"""
s2_02_boussinesq_check.py  --  Stage 2, step 2: how good is the Boussinesq
approximation for the air temperatures in our room?

The exact density of air (ideal gas) is      rho(T) = p / (R T).
The Boussinesq approximation replaces it by  rho_B(T) = rho0 [1 - beta (T - T0)],
with beta = 1/T0 (T in kelvin) and rho0 = rho(T0).

Writing x = (T - T0)/T0, the paper derives two exact error formulas:
   density error         rho_B/rho - 1 = -x^2
   buoyancy-force error  (rho_B - rho0)/(rho - rho0) - 1 = x
This script checks both formulas numerically over the room's temperature
range (15-35 C), draws them, and writes a small LaTeX table.

Run time: about 2 seconds.
Run from the project folder:   python scripts/s2_02_boussinesq_check.py
"""

import json
import shutil
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT_DIR = Path(__file__).resolve().parent.parent
ASSUMPTIONS_FILE = PROJECT_DIR / "config" / "bc_assumptions.json"
OUT_DIR = PROJECT_DIR / "results" / "stage2"
PAPER_FIG_DIR = PROJECT_DIR / "paper" / "figures"
PAPER_TAB_DIR = PROJECT_DIR / "paper" / "tables"
R_UNIVERSAL = 8314.462
KELVIN = 273.15


def boussinesq_errors(t_c, t0_c, p0, molar_mass):
    """Return (density error, buoyancy error) arrays for temperatures t_c (deg C)."""
    r = R_UNIVERSAL / molar_mass
    T, T0 = np.asarray(t_c) + KELVIN, t0_c + KELVIN
    rho = p0 / (r * T)                      # exact ideal-gas density
    rho0 = p0 / (r * T0)                    # reference density
    beta = 1.0 / T0                         # thermal expansion coefficient of an ideal gas
    rho_b = rho0 * (1.0 - beta * (T - T0))  # Boussinesq density
    density_error = rho_b / rho - 1.0
    # Buoyancy depends on the density DIFFERENCE from rho0; avoid dividing by 0 at T = T0
    with np.errstate(invalid="ignore", divide="ignore"):
        buoyancy_error = (rho_b - rho0) / (rho - rho0) - 1.0
    return density_error, buoyancy_error, beta


def main():
    for folder in (OUT_DIR, PAPER_FIG_DIR, PAPER_TAB_DIR):
        folder.mkdir(parents=True, exist_ok=True)
    th = json.loads(ASSUMPTIONS_FILE.read_text(encoding="utf-8"))["thermo"]
    t0 = th["boussinesq_reference_temperature_C"]
    t_lo, t_hi = th["operating_range_C"]

    # Temperatures to test; skip T = T0 exactly (the buoyancy error is 0/0 there)
    t = np.linspace(t_lo, t_hi, 401)
    t = t[np.abs(t - t0) > 1e-9]
    dens_err, buoy_err, beta = boussinesq_errors(t, t0, th["operating_pressure_Pa"],
                                                 th["molar_mass_kg_per_kmol"])
    # The paper's formulas, with x = (T - T0)/T0
    x = (t - t0) / (t0 + KELVIN)
    formula_ok = bool(np.allclose(dens_err, -x ** 2, atol=1e-12) and
                      np.allclose(buoy_err, x, atol=1e-9))

    result = {
        "T0_C": t0, "beta_per_K": beta, "range_C": [t_lo, t_hi],
        "max_abs_density_error": float(np.max(np.abs(dens_err))),
        "max_abs_buoyancy_error": float(np.max(np.abs(buoy_err))),
        "beta_times_max_dT": float(beta * max(t_hi - t0, t0 - t_lo)),
        "formulas_match_numerics": formula_ok,
    }
    (OUT_DIR / "boussinesq_check.json").write_text(json.dumps(result, indent=2))

    # ---- Figure ----------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    ax.plot(t, 100 * dens_err, color="#1f77b4", lw=2, label="density error  $-x^2$")
    ax.plot(t, 100 * buoy_err, color="#d62728", lw=2, label="buoyancy-force error  $x$")
    ax.axhline(0, color="k", lw=0.6)
    ax.axvline(t0, color="gray", ls="--", lw=0.8)
    ax.text(t0 + 0.3, -3.4, f"$T_0$ = {t0:.0f} °C", fontsize=8, color="gray")
    ax.axvspan(18, 30, color="#2ca02c", alpha=0.08, label="supply to exhaust (18–30 °C)")
    ax.set_xlabel("Air temperature (°C)")
    ax.set_ylabel("Error of Boussinesq (%)")
    ax.legend(fontsize=8, loc="upper left")
    ax.set_title("Boussinesq approximation against the ideal-gas law", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig_s2_boussinesq_error.png", dpi=200)
    plt.close(fig)
    shutil.copy(OUT_DIR / "fig_s2_boussinesq_error.png", PAPER_FIG_DIR / "fig_s2_boussinesq_error.png")

    # ---- Table at a few temperatures --------------------------------------------
    rows = ["\\begin{tabular}{rrrr}", "\\toprule",
            "$T$ ($^\\circ$C) & $x=(T-T_0)/T_0$ & density error (\\%) & buoyancy error (\\%) \\\\",
            "\\midrule"]
    for tc in [15.0, 18.0, 30.0, 35.0]:
        d_e, b_e, _ = boussinesq_errors(np.array([tc]), t0, th["operating_pressure_Pa"],
                                        th["molar_mass_kg_per_kmol"])
        xx = (tc - t0) / (t0 + KELVIN)
        rows.append(f"{tc:.0f} & {xx:+.4f} & {100*d_e[0]:+.3f} & {100*b_e[0]:+.2f} \\\\")
    rows += ["\\bottomrule", "\\end{tabular}"]
    (PAPER_TAB_DIR / "tab_s2_boussinesq.tex").write_text("\n".join(rows) + "\n", encoding="utf-8")

    print(f"T0 = {t0} C, beta = {beta:.6f} 1/K")
    print(f"Max |density error|  over {t_lo}-{t_hi} C: {100*result['max_abs_density_error']:.3f} %")
    print(f"Max |buoyancy error| over {t_lo}-{t_hi} C: {100*result['max_abs_buoyancy_error']:.2f} %")
    print(f"Formulas -x^2 and x match the numbers: {formula_ok}")


if __name__ == "__main__":
    main()
