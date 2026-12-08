"""
s8_03_grid_3d_analyse.py  --  3D grid-independence study, step 3: compare the 3D
baseline room on 10 cm and 5 cm cells.

What it does:
  1. analyses the 5 cm run (results/stage8/runs/s8_3d_h5cm_realizableKE) with the SAME
     function as the 10 cm baseline (analyse_run in scripts/s4_02_analyse_room.py):
     inlet bands, metrics, conservation checks, batch-means uncertainty;
  2. compares it with the 10 cm baseline (results/stage4/room_summary.json):
       - every quantity the paper uses: hottest band, mean inlet, RTI, RCI_HI,
         return temperature, bypass, recirculation;
       - all 100 inlet bands: RMS and largest difference;
       - a two-mesh discretization error estimate (Roache): with refinement ratio
         r = 2 and an assumed order p,
             error estimate of the fine value  e = |f_fine - f_coarse| / (r^p - 1)
             GCI_fine = Fs * e  with safety factor Fs = 3 (two meshes only),
         for p = 2 (the schemes' formal order) and p = 1 (conservative);
       - whether each difference is larger than the sampling uncertainty of the
         time averages (twice the batch-means standard errors, combined);
  3. adds the time-step test (2D, Courant limit 2 against 1, results/stage4);
  4. writes results/stage8/grid3d.json, the figure paper/figures/fig_s8_grid.png and
     the manuscript table paper/journal/tab_j_grid.tex.

How to run (from the project folder), after the 5 cm run has finished:
    python scripts/s8_03_grid_3d_analyse.py
Run time: about 1-2 minutes (reading 126 frames of 921,600 cells).
"""

import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT_DIR = Path(__file__).resolve().parent.parent
NAME_FINE = "s8_3d_h5cm_realizableKE"
NAME_COARSE = "s4_3d_h10cm_realizableKE"
R = 2.0                     # refinement ratio 10 cm / 5 cm
FS = 3.0                    # Roache's safety factor for a two-mesh study
OUT = PROJECT_DIR / "results" / "stage8"
FIG = PROJECT_DIR / "paper" / "figures"
JOURNAL = PROJECT_DIR / "paper" / "journal"

# What the paper reports, with a readable name and unit
QUANTITIES = [
    ("inlet_max_C", "Hottest inlet band", "$^\\circ$C"),
    ("inlet_mean_C", "Mean inlet temperature", "$^\\circ$C"),
    ("T_return_C", "Return temperature", "$^\\circ$C"),
    ("RTI", "RTI", "\\%"),
    ("RCI_HI", "RCI$_{\\text{HI}}$", "\\%"),
    ("bypass", "Bypass (two-stream)", "--"),
    ("recirc_mean", "Recirculation (mean)", "--"),
]
# Batch-means standard errors exist for these (key in time_stats)
SE_KEY = {"inlet_max_C": "inlet_max", "inlet_mean_C": "inlet_mean", "T_return_C": "T_return"}


def load_s4_02():
    """The Stage 4 analysis module, pointed at results/stage8 instead of results/stage4."""
    spec = importlib.util.spec_from_file_location("s4_02", PROJECT_DIR / "scripts" / "s4_02_analyse_room.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.RUNS = OUT / "runs"
    mod.OUT = OUT
    return mod


def two_mesh(f_fine, f_coarse, p):
    """Two-mesh error estimate of the fine value and GCI (absolute, same unit as f)."""
    e = abs(f_fine - f_coarse) / (R ** p - 1)
    return {"p": p, "error_estimate": e, "gci_fine": FS * e,
            "f_extrapolated": f_fine + (f_fine - f_coarse) / (R ** p - 1)}


def compare(fine, coarse):
    """Compare two analysed runs (dicts as written by analyse_run)."""
    rows = {}
    for key, _, _ in QUANTITIES:
        a, b = fine["metrics"][key], coarse["metrics"][key]
        row = {"h10cm": b, "h5cm": a, "difference": a - b,
               "p2": two_mesh(a, b, 2.0), "p1": two_mesh(a, b, 1.0)}
        if key in SE_KEY:
            se_f = fine["time_stats"][SE_KEY[key]]["se"]
            se_c = coarse["time_stats"][SE_KEY[key]]["se"]
            row["sampling_2se"] = 2 * math.hypot(se_f, se_c)
            row["exceeds_sampling"] = abs(a - b) > row["sampling_2se"]
        rows[key] = row
    racks = sorted(coarse["inlet_bands"])
    bf = np.concatenate([fine["inlet_bands"][r] for r in racks])
    bc = np.concatenate([coarse["inlet_bands"][r] for r in racks])
    d = bf - bc
    hot_c = racks[int(np.argmax([max(coarse["inlet_bands"][r]) for r in racks]))]
    hot_f = racks[int(np.argmax([max(fine["inlet_bands"][r]) for r in racks]))]
    bands = {"rms_K": float(np.sqrt(np.mean(d ** 2))), "max_abs_K": float(np.max(np.abs(d))),
             "mean_K": float(np.mean(d)), "n": int(d.size),
             "hottest_rack_10cm": hot_c, "hottest_rack_5cm": hot_f}
    return rows, bands


def timestep_test(summary):
    """2D, 5 cm cells, 600 s from rest: Courant limit 2 (as used everywhere) against 1."""
    r2 = summary["runs"].get("s4_2d_h5cm_window_co2")
    r1 = summary["runs"].get("s4_2d_h5cm_window_co1")
    if not (r1 and r2):
        return None
    out = {}
    for key in ("inlet_max_C", "inlet_mean_C", "T_return_C", "RTI"):
        out[key] = {"co2": r2["metrics"][key], "co1": r1["metrics"][key],
                    "difference": r2["metrics"][key] - r1["metrics"][key]}
    out["max_abs_inlet_K"] = max(abs(out[k]["difference"]) for k in ("inlet_max_C", "inlet_mean_C"))
    return out


def figure(fine, coarse, bands, path):
    racks = sorted(coarse["inlet_bands"])
    bf = np.concatenate([fine["inlet_bands"][r] for r in racks])
    bc = np.concatenate([coarse["inlet_bands"][r] for r in racks])
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3))
    ax = axes[0]
    lo, hi = math.floor(min(bf.min(), bc.min())) - 0.5, math.ceil(max(bf.max(), bc.max())) + 0.5
    ax.plot([lo, hi], [lo, hi], color="0.5", lw=1, ls="--", label="equal")
    ax.scatter(bc, bf, s=14, color="tab:blue", alpha=0.8, label="100 inlet bands (10 racks x 10 heights)")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ax.set_xlabel("10 cm mesh, inlet band ($^\\circ$C)")
    ax.set_ylabel("5 cm mesh, inlet band ($^\\circ$C)")
    ax.set_title(f"(a) All bands: {bands['rms_K']:.2f} K RMS, {bands['max_abs_K']:.2f} K at most",
                 fontsize=10, loc="left")
    ax.legend(fontsize=8, loc="upper left")
    ax = axes[1]
    z = (np.arange(10) + 0.5) * 0.2
    show = sorted({bands["hottest_rack_10cm"], bands["hottest_rack_5cm"], "A3", "B3"})
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    for k, r in enumerate(show):
        ax.plot(coarse["inlet_bands"][r], z, "o-", color=colors[k % 10], ms=3, lw=1.2, label=f"{r}, 10 cm")
        ax.plot(fine["inlet_bands"][r], z, "s--", color=colors[k % 10], ms=3, lw=1.2, label=f"{r}, 5 cm")
    ax.set_xlabel("Time-averaged inlet temperature ($^\\circ$C)")
    ax.set_ylabel("Height of band centre (m)")
    ax.set_title("(b) Inlet profiles of the hottest and middle racks", fontsize=10, loc="left")
    ax.legend(fontsize=7, ncol=2, loc="upper left")
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)


def fmt(v, key):
    return f"{v:.3f}" if key in ("bypass", "recirc_mean") else (f"{v:.1f}" if key in ("RTI", "RCI_HI") else f"{v:.2f}")


def write_table(rows, bands, path):
    lines = [
        "% Written by scripts/s8_03_grid_3d_analyse.py -- do not edit by hand",
        "\\begin{tabular}{lrrrr}",
        "\\toprule",
        "Quantity & 10~cm & 5~cm & Difference & GCI$_{\\text{fine}}$ ($p=2$) \\\\",
        "\\midrule",
    ]
    for key, label, unit in QUANTITIES:
        r = rows[key]
        u = "" if unit == "--" else f" ({unit})"
        lines.append(f"{label}{u} & {fmt(r['h10cm'], key)} & {fmt(r['h5cm'], key)} & "
                     f"{r['difference']:+.{3 if key in ('bypass', 'recirc_mean') else 2}f} & "
                     f"{r['p2']['gci_fine']:.{3 if key in ('bypass', 'recirc_mean') else 2}f} \\\\")
    lines += ["\\midrule",
              f"All 100 inlet bands (K) & \\multicolumn{{4}}{{l}}{{RMS difference {bands['rms_K']:.2f}, "
              f"largest {bands['max_abs_K']:.2f}}} \\\\",
              "\\bottomrule", "\\end{tabular}", ""]
    path.write_text("\n".join(lines), encoding="utf-8")


def main():
    summary10 = json.loads((PROJECT_DIR / "results" / "stage4" / "room_summary.json").read_text(encoding="utf-8"))
    coarse = summary10["runs"][NAME_COARSE]
    run_dir = OUT / "runs" / NAME_FINE
    if not (run_dir / "frames").exists():
        sys.exit(f"no frames in {run_dir} -- run the 5 cm case first (see scripts/s8_01_grid_3d_case.py)")
    s4 = load_s4_02()
    _, _, _, fine = s4.analyse_run(NAME_FINE)
    rows, bands = compare(fine, coarse)
    ts = timestep_test(summary10)
    out = {"fine": {k: v for k, v in fine.items() if k != "series"}, "coarse_name": NAME_COARSE,
           "refinement_ratio": R, "safety_factor": FS, "quantities": rows, "bands": bands,
           "timestep_test_2d": ts, "series_fine": fine["series"]}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "grid3d.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    figure(fine, coarse, bands, FIG / "fig_s8_grid.png")
    write_table(rows, bands, JOURNAL / "tab_j_grid.tex")

    print(f"5 cm run: {fine['cost']['cells']:,} cells, {fine['cost']['steps']:,} steps, "
          f"{fine['cost']['wall_s'] / 3600:.1f} h on {fine['cost']['cores']} cores, peak {fine['cost']['peak_MB'] / 1024:.1f} GB")
    print(f"conservation (5 cm): mass {fine['checks']['mass_tiles_vs_vents_pct']:+.3f} %, "
          f"energy {fine['checks']['energy_balance_pct']:+.2f} %")
    print(f"{'quantity':28s} {'10 cm':>9s} {'5 cm':>9s} {'diff':>8s} {'GCI p=2':>8s} {'GCI p=1':>8s} {'2 SE':>7s}")
    for key, label, _ in QUANTITIES:
        r = rows[key]
        se = f"{r['sampling_2se']:7.3f}" if "sampling_2se" in r else "      -"
        print(f"{label[:28]:28s} {r['h10cm']:9.3f} {r['h5cm']:9.3f} {r['difference']:+8.3f} "
              f"{r['p2']['gci_fine']:8.3f} {r['p1']['gci_fine']:8.3f} {se}")
    print(f"100 inlet bands: {bands['rms_K']:.2f} K RMS, {bands['max_abs_K']:.2f} K at most, mean {bands['mean_K']:+.2f} K; "
          f"hottest rack {bands['hottest_rack_10cm']} (10 cm), {bands['hottest_rack_5cm']} (5 cm)")
    if ts:
        print(f"time step (2D, Courant 2 vs 1): inlets differ by at most {ts['max_abs_inlet_K']:.3f} K")
    print(f"Saved {OUT / 'grid3d.json'}, {FIG / 'fig_s8_grid.png'}, {JOURNAL / 'tab_j_grid.tex'}")


if __name__ == "__main__":
    main()
