"""
s2_03_yplus_estimate.py  --  Stage 2, step 3: rough estimate of y+ (the
dimensionless distance of the first cell centre from a wall) for each mesh.

Why: wall functions are formulas that replace the very thin layer of slow air
next to a wall. They assume the first cell centre lies in a particular range
of y+. If it does not, the wall shear and heat transfer can be wrong.

Method (a ROUGH estimate, to choose the wall treatment; Stages 3-4 measure the
real y+ from the CFD with OpenFOAM's yPlus function object). Only the real WALL
patches count: tiles, rack faces and vents are inlets/outlets, not walls.
  1. Skin-friction coefficient of a turbulent flat plate of length L:
         Cf = 0.0592 Re_L^(-1/5),   Re_L = U L / nu
  2. Wall shear stress tau_w = 0.5 rho U^2 Cf, so the friction velocity is
         u_tau = sqrt(tau_w / rho) = U sqrt(Cf / 2)
  3. First cell centre is at y = h/2 (h = cell size), so
         y+ = y u_tau / nu

Run time: about 2 seconds.
Run from the project folder:   python scripts/s2_03_yplus_estimate.py
"""

import json
import shutil
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT_DIR = Path(__file__).resolve().parent.parent
ROOM_FILE = PROJECT_DIR / "config" / "room_baseline.json"
BC_FILE = PROJECT_DIR / "results" / "stage2" / "bc_2d_baseline.json"
OUT_DIR = PROJECT_DIR / "results" / "stage2"
PAPER_FIG_DIR = PROJECT_DIR / "paper" / "figures"
PAPER_TAB_DIR = PROJECT_DIR / "paper" / "tables"


def yplus(u, length, cell_size, nu):
    """First-cell y+ from the flat-plate estimate described above."""
    re_l = u * length / nu
    cf = 0.0592 * re_l ** (-0.2)
    u_tau = u * np.sqrt(cf / 2.0)
    return (cell_size / 2.0) * u_tau / nu


def main():
    for folder in (OUT_DIR, PAPER_FIG_DIR, PAPER_TAB_DIR):
        folder.mkdir(parents=True, exist_ok=True)
    room = json.loads(ROOM_FILE.read_text(encoding="utf-8"))
    if not BC_FILE.exists():
        raise SystemExit("Run python scripts/s2_01_boundary_conditions.py first.")
    v = json.loads(BC_FILE.read_text())["values"]
    th = json.loads((PROJECT_DIR / "config" / "bc_assumptions.json").read_text())["thermo"]
    # Kinematic viscosity at the supply temperature, nu = mu / rho (same as the BCs)
    nu = th["dynamic_viscosity_Pa_s"] / v["rho_supply"]

    # The WALL patches of the 2D model and a speed and length for each.
    # (Tiles, rack fronts/backs and vents are inlets/outlets, not walls.)
    walls = {
        "rack tops (cold-aisle jets, $L$ = rack depth)": (v["tile_velocity_m_s"], room["racks"]["depth"]),
        "ceiling, side walls, hot-aisle floor (exhaust-driven, $L$ = 2 m)":
            (v["rack_exhaust_velocity_m_s"], room["racks"]["height"]),
    }
    sizes = room["mesh_candidates"]["cell_sizes_2d_m"]
    results = {name: {str(h): float(yplus(u, L, h, nu)) for h in sizes}
               for name, (u, L) in walls.items()}
    (OUT_DIR / "yplus_estimate.json").write_text(json.dumps(results, indent=2))

    # ---- Figure ------------------------------------------------------------------
    hh = np.linspace(0.005, 0.05, 100)
    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    ax.axhspan(0, 5, color="#1f77b4", alpha=0.08)
    ax.axhspan(5, 30, color="#ff7f0e", alpha=0.10)
    ax.axhspan(30, 300, color="#2ca02c", alpha=0.08)
    ax.text(0.0505, 1.4, "viscous sublayer", fontsize=7, ha="right")
    ax.text(0.0505, 12, "buffer layer", fontsize=7, ha="right")
    ax.text(0.0505, 200, "log layer (classic wall functions)", fontsize=7, ha="right")
    for (name, (u, L)), color in zip(walls.items(), ["#1f77b4", "#d62728"]):
        ax.plot(hh, yplus(u, L, hh, nu), color=color, lw=2, label=name.replace("$L$", "L"))
        ax.plot(sizes, [yplus(u, L, h, nu) for h in sizes], "o", color=color)
    ax.set_yscale("log")
    ax.set_ylim(1, 300)
    ax.set_xlabel("Cell size $h$ (m); first cell centre at $h/2$")
    ax.set_ylabel("Estimated $y^+$")
    ax.legend(fontsize=8, loc="upper left")
    ax.set_title("Rough first-cell $y^+$ for the candidate 2D meshes", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig_s2_yplus.png", dpi=200)
    plt.close(fig)
    shutil.copy(OUT_DIR / "fig_s2_yplus.png", PAPER_FIG_DIR / "fig_s2_yplus.png")

    # ---- Table -------------------------------------------------------------------------
    # First column wraps (p{...}) because the surface names are long
    lines = ["\\begin{tabular}{p{0.5\\linewidth}" + "r" * len(sizes) + "}", "\\toprule",
             "Surface & " + " & ".join(f"$h={h*100:.0f}$ cm" for h in sizes) + " \\\\", "\\midrule"]
    for name, vals in results.items():
        lines.append(name + " & " + " & ".join(f"{vals[str(h)]:.1f}" for h in sizes) + " \\\\")
    lines += ["\\bottomrule", "\\end{tabular}"]
    (PAPER_TAB_DIR / "tab_s2_yplus.tex").write_text("\n".join(lines) + "\n", encoding="utf-8")

    for name, vals in results.items():
        print(name.replace("$L$", "L") + ": " + ", ".join(f"h={h} m -> y+ = {vals[str(h)]:.1f}" for h in sizes))


if __name__ == "__main__":
    main()
