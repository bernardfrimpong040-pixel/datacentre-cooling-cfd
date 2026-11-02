"""
s5a_03_analyse_design.py  --  Stage 5a, step 3: turn the design-study runs into
numbers, figures and tables.

Run it AFTER the Stage 5a runs and AFTER s5a_02_tracer.py:
    python scripts/s5a_02_tracer.py
    python scripts/s5a_03_analyse_design.py

For every finished run in results/stage5a/runs/ it
  1. averages the saved frames over the window (250-500 s, or 750-1000 s for the long runs): rack inlet
     temperatures in ten 0.2 m bands per rack, rack exhaust, return
     temperature, mass flows; batch-means standard errors; first-half /
     second-half check that the run had settled;
  2. checks conservation (tiles = grilles, rack front = back, 12 K rise,
     heat out = rack heat - lifting work);
  3. computes the industry metrics (dc_metrics.py: RCI_HI, RCI_LO, RTI, SHI,
     RHI, the two-stream recirculation and bypass estimates) and adds the
     tracer measurements of s5a_02;
  4. compares the repeated baseline with the Stage 4 3D room (same model,
     different block layout of the mesh) as a repeatability check;
then writes figures paper/figures/fig_s5a_*.png, tables
paper/tables/tab_s5a_*.tex and results/stage5a/design_summary.json.

Run time: about 1-2 minutes.
"""

import importlib.util
import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_DIR / "src"))
import dc_metrics as dm                    # noqa: E402
from room_frames import Run                # noqa: E402

RUNS = PROJECT_DIR / "results" / "stage5a" / "runs"
OUT = PROJECT_DIR / "results" / "stage5a"
TRACER = OUT / "tracer"
FIG = PROJECT_DIR / "paper" / "figures"
TAB = PROJECT_DIR / "paper" / "tables"
ROOM = json.loads((PROJECT_DIR / "config" / "room_baseline.json").read_text())
CP, G = ROOM["air"]["cp"], 9.81
H_ROOM = ROOM["room"]["height_above_floor_z"]
RISE = ROOM["racks"]["server_temperature_rise_K"]

_spec = importlib.util.spec_from_file_location("s4_02", PROJECT_DIR / "scripts" / "s4_02_analyse_room.py")
s4 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s4)
batch_stats, pad_grid = s4.batch_stats, s4.pad_grid

ORDER = ["s5a_phi0.8", "s5a_phi0.9", "s5a_phi1.0", "s5a_base", "s5a_phi1.3", "s5a_cac", "s5a_hac",
         "s5a_cac_phi0.9", "s5a_hac_phi0.9", "s5a_blank", "s5a_hotrack"]
LABEL = {"s5a_phi0.8": "$\\phi=0.8$", "s5a_phi0.9": "$\\phi=0.9$", "s5a_phi1.0": "$\\phi=1.0$",
         "s5a_base": "baseline ($\\phi=1.1$)", "s5a_phi1.3": "$\\phi=1.3$", "s5a_cac": "cold-aisle containment",
         "s5a_hac": "hot-aisle containment", "s5a_cac_phi0.9": "CAC, $\\phi=0.9$",
         "s5a_hac_phi0.9": "HAC, $\\phi=0.9$", "s5a_blank": "missing blanking panels",
         "s5a_hotrack": "one 15 kW rack (A3)"}


def plain(name):
    """The case label without LaTeX, for figure titles."""
    return LABEL[name].replace("$\\phi", "phi").replace("$", "").replace("=", " = ")


# ---------------------------------------------------------------------------
def analyse_run(name):
    run = Run(RUNS / name)
    info = run.info
    idx = run.window()
    if len(idx) < 10:
        raise ValueError(f"{name}: only {len(idx)} frames in the window")
    racks = list(info["racks"])
    t_sup = info["supply_C"]
    T_sum = np.zeros(run.n)
    U_sum = np.zeros((run.n, 3))
    ser = {k: [] for k in ("T_return", "m_tiles", "m_vents", "T_room", "inlet_max", "inlet_mean")}
    rs = {r: {"m": [], "m_front": [], "T_out": [], "T_in": []} for r in racks}
    for i in idx:
        T, U = run.cells(i)
        T_sum += T
        U_sum += U
        f = run.flows(i)
        b = np.concatenate(list(run.inlet_bands(T).values()))
        ser["T_return"].append(f["T_return"])
        ser["m_tiles"].append(f["m_tiles"])
        ser["m_vents"].append(f["m_vents"])
        ser["T_room"].append(T.mean())
        ser["inlet_max"].append(b.max())
        ser["inlet_mean"].append(b.mean())
        for r in racks:
            for k, kk in (("m", "m"), ("m_front", "m_front"), ("T_out", "T_out"), ("T_in", "T_in_flux")):
                rs[r][k].append(f["racks"][r][kk])
    Tm, Um = T_sum / len(idx), U_sum / len(idx)
    np.savez_compressed(OUT / f"{name}_mean.npz", T=Tm.astype(np.float32), U=Um.astype(np.float32))
    stats = {k: batch_stats(v) for k, v in ser.items()}
    m_t, m_v = np.mean(ser["m_tiles"]), np.mean(ser["m_vents"])
    T_ret = float(np.sum(np.array(ser["T_return"]) * np.array(ser["m_vents"])) / np.sum(ser["m_vents"]))
    bands = run.inlet_bands(Tm)
    t_in_all = np.concatenate([bands[r] for r in racks])
    m_r = np.array([np.mean(rs[r]["m"]) for r in racks])
    T_out = np.array([np.mean(rs[r]["T_out"]) for r in racks])
    T_in = np.array([np.mean(rs[r]["T_in"]) for r in racks])
    shi, rhi = dm.shi_rhi(T_in, T_out, m_r, t_sup)
    q_total = info["q_total_W"]
    heat_out = m_v * CP * (T_ret - t_sup)
    checks = {
        "mass_tiles_vs_vents_pct": float(100 * (m_v / m_t - 1)),
        "rack_front_vs_back_pct": float(100 * max(abs(np.mean(rs[r]["m_front"]) / np.mean(rs[r]["m"]) - 1)
                                                  for r in racks)),
        "rack_rise_error_K": float(np.max(np.abs(T_out - T_in - RISE))),
        "energy_balance_pct": float(100 * (heat_out / (q_total - m_t * G * H_ROOM) - 1)),
    }
    metrics = {
        "RCI_HI": float(dm.rci_hi(t_in_all)), "RCI_LO": float(dm.rci_lo(t_in_all)),
        "RTI": float(dm.rti(T_ret, t_sup, RISE)), "SHI": shi, "RHI": rhi,
        "bypass_2stream": float(dm.bypass_fraction(T_ret, float(np.sum(m_r * T_out) / np.sum(m_r)), t_sup)),
        "inlet_max_C": float(t_in_all.max()), "inlet_mean_C": float(t_in_all.mean()), "inlet_min_C": float(t_in_all.min()),
        "inlet_max_rack": racks[int(np.argmax([bands[r].max() for r in racks]))],
        "share_over_27C": float(np.mean(t_in_all > dm.T_MAX_REC)),
        "T_return_C": T_ret,
    }
    # Blanking gaps: which way, and how much, air flows through them (mass flux through the
    # mid-depth plane of the gaps of each row; positive = from the cold aisle to the hot aisle)
    gap_flow = None
    if info["variant"].get("blank"):
        gap_flow = {}
        x, y, z = run.xyz.T
        rho = 101325.0 / (287.0 * (Tm + 273.15))
        for row, (x0, x1, to_hot) in {"A": (1.2, 2.4, -1), "B": (3.6, 4.8, 1)}.items():
            sel = (x > x0) & (x < x1) & (z > 1.3) & (z < 1.5) & (y > 2.1) & (y < 5.1)
            xm = np.unique(np.round(x[sel], 6))
            mid = sel & np.isclose(x, xm[len(xm) // 2])
            h = info["h"]
            gap_flow[row] = {"kg_s": float(to_hot * np.sum(rho[mid] * Um[mid, 0]) * h * h),
                             "T_C": float(Tm[sel].mean())}
    tr_file = TRACER / f"{name}.json"
    tracer = json.loads(tr_file.read_text()) if tr_file.exists() else None
    cost = {"cells": run.n, "cores": int(run.stats.get("cores", 1)),
            "wall_s": float(run.stats.get("wall_time_s", "nan")),
            "steps": int(run.stats.get("time_steps", 0) or 0),
            "peak_MB": float(run.stats.get("peak_memory_MB", "nan")),
            "version": run.stats.get("openfoam_version", "?"), "status": run.stats.get("status", "?"),
            "cells_blockMesh": run.stats.get("cells_blockMesh", "?")}
    if cost["steps"]:
        cost["us_per_cell_step"] = cost["wall_s"] * cost["cores"] * 1e6 / (cost["cells"] * cost["steps"])
    res = {"name": name, "phi": info["phi"], "variant": info["variant"], "q_total_W": q_total,
           "frames_in_window": int(len(idx)),
           "time_stats": {k: {"mean": v[0], "se": v[1], "half_diff": v[2]} for k, v in stats.items()},
           "metrics": metrics, "checks": checks, "cost": cost, "tracer": tracer, "gap_flow": gap_flow,
           "inlet_bands": {r: bands[r].tolist() for r in racks},
           "rack_T_out": dict(zip(racks, T_out.tolist())), "rack_T_in": dict(zip(racks, T_in.tolist())),
           "series": {"t": run.times[idx].tolist(), **{k: list(map(float, v)) for k, v in ser.items()}}}
    return run, Tm, Um, res


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def field_slice(run, field, axis, value, h=0.1):
    """A plane of cells of the uniform 10 cm 3D mesh as a padded grid for plotting.
    axis 'z': plan (x, y) at height value; axis 'y': section (x, z) at y = value."""
    x, y, z = run.xyz.T
    coord = {"z": z, "y": y}[axis]
    cs = np.unique(np.round(coord, 9))
    c0 = cs[np.argmin(np.abs(cs - value))]
    sel = np.isclose(coord, c0)
    a, b = (x, y) if axis == "z" else (x, z)
    size_a, size_b = 6.0, (7.2 if axis == "z" else 3.0)
    na, nb = int(round(size_a / h)), int(round(size_b / h))
    g = np.full((nb, na), np.nan)
    g[np.floor(b[sel] / h).astype(int), np.floor(a[sel] / h).astype(int)] = field[sel]
    return pad_grid(g, h, size_a, size_b), c0


def fig_phi(results, path):
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.8))
    sweep = [n for n in ("s5a_phi0.8", "s5a_phi0.9", "s5a_phi1.0", "s5a_base", "s5a_phi1.3") if n in results]
    phis = [results[n]["phi"] for n in sweep]
    pp = np.linspace(0.75, 1.35, 50)
    axes[0].plot(phis, [results[n]["metrics"]["RTI"] for n in sweep], "o-", label="RTI (CFD)")
    axes[0].plot(pp, 100 / pp, "k:", lw=1, label="RTI = 100/$\\phi$ (energy balance)")
    axes[0].plot(phis, [results[n]["metrics"]["RCI_HI"] for n in sweep], "s-", label="RCI$_{HI}$")
    axes[0].set_ylabel("%")
    axes[0].legend(fontsize=7)
    axes[1].plot(phis, [results[n]["metrics"]["inlet_max_C"] for n in sweep], "o-", color="#d62728", label="hottest inlet band")
    axes[1].plot(phis, [results[n]["metrics"]["inlet_mean_C"] for n in sweep], "s-", color="#ff7f0e", label="mean inlet")
    axes[1].axhline(27, color="k", ls="--", lw=1)
    axes[1].text(1.0, 27.2, "ASHRAE recommended max 27 $^\\circ$C", fontsize=7)
    axes[1].set_ylabel("inlet temperature ($^\\circ$C)")
    axes[1].legend(fontsize=7)
    tr = [n for n in sweep if results[n]["tracer"]]
    axes[2].plot([results[n]["phi"] for n in tr], [results[n]["tracer"]["recirc_tracer_mean"] for n in tr], "o-",
                 label="recirculation $r$ (tracer, mean of inlets)")
    axes[2].plot([results[n]["phi"] for n in tr], [results[n]["tracer"]["bypass_tracer"] for n in tr], "s-",
                 label="bypass $b$ (tracer)")
    axes[2].plot(pp, np.maximum(0, 1 - pp), "k:", lw=1, label="$1-\\phi$ (least $r$ if $\\phi<1$)")
    axes[2].plot(pp, np.maximum(0, 1 - 1 / pp), "k--", lw=1, label="$1-1/\\phi$ (least $b$ if $\\phi>1$)")
    axes[2].set_ylabel("fraction")
    axes[2].legend(fontsize=6.5)
    for name, mk, col in (("s5a_cac", "^", "#2ca02c"), ("s5a_hac", "v", "#9467bd"),
                          ("s5a_cac_phi0.9", "^", "#2ca02c"), ("s5a_hac_phi0.9", "v", "#9467bd")):
        if name in results:
            r = results[name]
            axes[1].plot(r["phi"], r["metrics"]["inlet_max_C"], mk, color=col, ms=8, mfc="none")
            if r["tracer"]:
                axes[2].plot(r["phi"], r["tracer"]["recirc_tracer_mean"], mk, color=col, ms=8, mfc="none")
    axes[1].plot([], [], "^", color="#2ca02c", mfc="none", label="cold-aisle containment")
    axes[1].plot([], [], "v", color="#9467bd", mfc="none", label="hot-aisle containment")
    axes[1].legend(fontsize=7)
    for ax in axes:
        ax.set_xlabel("airflow ratio $\\phi$ (cooling air / rack air)")
    fig.suptitle("Airflow ratio and containment (3D room, 10 cm; open symbols: containment)", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def fig_inlets(results, path):
    show = [n for n in ("s5a_base", "s5a_phi0.8", "s5a_cac_phi0.9", "s5a_hac_phi0.9", "s5a_blank", "s5a_hotrack")
            if n in results]
    fig, axes = plt.subplots(2, 3, figsize=(12, 6.4))
    for ax, n in zip(axes.flat, show):
        racks = list(results[n]["inlet_bands"])
        M = np.array([results[n]["inlet_bands"][r] for r in racks]).T
        im = ax.imshow(M, origin="lower", aspect="auto", cmap="coolwarm", vmin=18, vmax=30,
                       extent=[-0.5, len(racks) - 0.5, 0, 2.0])
        for k in range(len(racks)):
            for b in range(M.shape[0]):
                ax.text(k, (b + 0.5) * 0.2, f"{M[b, k]:.1f}", ha="center", va="center", fontsize=5)
        ax.set_xticks(range(len(racks)))
        ax.set_xticklabels(racks, fontsize=7)
        ax.set_ylabel("height (m)")
        ax.set_title(plain(n), fontsize=9)
    for ax in axes.flat[len(show):]:
        ax.axis("off")
    fig.colorbar(im, ax=axes, shrink=0.7, label="rack inlet temperature ($^\\circ$C)")
    fig.savefig(path, dpi=200)
    plt.close(fig)


def fig_tracer(results, path):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    ax = axes[0]
    for n in results:
        t = results[n]["tracer"]
        if not t:
            continue
        rs = np.concatenate([np.array(v) for v in t["recirc_tracer_bands"].values()])
        rt = np.concatenate([np.array(v) for v in t["recirc_T_bands"].values()])
        ax.plot(rt, rs, ".", ms=3, label=plain(n))
    ax.plot([0, 1], [0, 1], "k:", lw=1)
    ax.set_xlim(-0.02, 0.8)
    ax.set_ylim(-0.02, 0.8)
    ax.set_xlabel("$r_T=(T_{in}-T_{sup})/(T_{out}-T_{sup})$ (temperature estimate)")
    ax.set_ylabel("$r$ from the tracer")
    ax.set_title("(a) recirculation in every inlet band of every rack", fontsize=9)
    ax.legend(fontsize=5.5, ncol=2)
    ax = axes[1]
    names = [n for n in ORDER if n in results and results[n]["tracer"]]
    x = np.arange(len(names))
    ax.bar(x - 0.2, [results[n]["tracer"]["bypass_tracer"] for n in names], 0.4, label="bypass, tracer")
    ax.bar(x + 0.2, [results[n]["metrics"]["bypass_2stream"] for n in names], 0.4, label="bypass, two-stream estimate")
    ax.set_xticks(x)
    ax.set_xticklabels([n.replace("s5a_", "") for n in names], rotation=60, fontsize=7)
    ax.set_ylabel("bypass fraction $b$")
    ax.set_title("(b) bypass: tracer against the temperature estimate", fontsize=9)
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def fig_planviews(runs, names, path, z=1.85):
    names = [n for n in names if n in runs]
    fig, axes = plt.subplots(1, len(names), figsize=(4.0 * len(names), 4.6))
    axes = np.atleast_1d(axes)
    for ax, n in zip(axes, names):
        run, Tm, Um = runs[n]
        (Tg, xc, yc), zc = field_slice(run, Tm, "z", z)
        (Ug, _, _), _ = field_slice(run, Um[:, 0], "z", z)
        (Vg, _, _), _ = field_slice(run, Um[:, 1], "z", z)
        cs = ax.contourf(xc, yc, np.ma.masked_invalid(Tg), levels=np.linspace(18, 31, 27), cmap="coolwarm", extend="both")
        ax.streamplot(xc[1:-1], yc[1:-1], np.nan_to_num(Ug[1:-1, 1:-1]), np.nan_to_num(Vg[1:-1, 1:-1]),
                      color="k", density=0.9, linewidth=0.5, arrowsize=0.6)
        ax.set_aspect("equal")
        ax.set_xlabel("$x$ (m)")
        ax.set_title(f"{plain(n)}\nplan at {zc:.2f} m", fontsize=8)
    axes[0].set_ylabel("$y$ (m), along the rows")
    fig.colorbar(cs, ax=list(axes), shrink=0.8, label="temperature ($^\\circ$C)")
    fig.savefig(path, dpi=200)
    plt.close(fig)


def fig_sections(runs, names, path, y=3.6):
    names = [n for n in names if n in runs]
    fig, axes = plt.subplots(1, len(names), figsize=(5.5 * len(names), 3.6))
    axes = np.atleast_1d(axes)
    for ax, n in zip(axes, names):
        run, Tm, Um = runs[n]
        (Tg, xc, zc), yc0 = field_slice(run, Tm, "y", y)
        (Ug, _, _), _ = field_slice(run, Um[:, 0], "y", y)
        (Wg, _, _), _ = field_slice(run, Um[:, 2], "y", y)
        cs = ax.contourf(xc, zc, np.ma.masked_invalid(Tg), levels=np.linspace(18, 31, 27), cmap="coolwarm", extend="both")
        ax.streamplot(xc[1:-1], zc[1:-1], np.nan_to_num(Ug[1:-1, 1:-1]), np.nan_to_num(Wg[1:-1, 1:-1]),
                      color="k", density=1.0, linewidth=0.5, arrowsize=0.6)
        ax.set_aspect("equal")
        ax.set_xlabel("$x$ (m)")
        ax.set_ylabel("height (m)")
        ax.set_title(f"{plain(n)}: section through rack 3 ($y$ = {yc0:.2f} m)", fontsize=8)
    fig.colorbar(cs, ax=list(axes), shrink=0.8, label="temperature ($^\\circ$C)")
    fig.savefig(path, dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------
def write_tables(results):
    TAB.mkdir(parents=True, exist_ok=True)
    names = [n for n in ORDER if n in results]
    L = ["\\begin{tabular}{lrrrrrrrr}", "\\toprule",
         "Case & $\\phi$ & RCI$_{HI}$ & RTI & SHI & max $T_{in}$ & mean $T_{in}$ & $>27^\\circ$C & $T_{ret}$ \\\\",
         " & & (\\%) & (\\%) & & ($^\\circ$C) & ($^\\circ$C) & (\\%) & ($^\\circ$C) \\\\", "\\midrule"]
    for n in names:
        m = results[n]["metrics"]
        L.append(f"{LABEL[n]} & {results[n]['phi']:.2f} & {m['RCI_HI']:.1f} & {m['RTI']:.1f} & {m['SHI']:.3f} & "
                 f"{m['inlet_max_C']:.2f} ({m['inlet_max_rack']}) & {m['inlet_mean_C']:.2f} & "
                 f"{100 * m['share_over_27C']:.0f} & {m['T_return_C']:.2f} \\\\")
    L += ["\\bottomrule", "\\end{tabular}"]
    (TAB / "tab_s5a_metrics.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    L = ["\\begin{tabular}{lrrrrrr}", "\\toprule",
         "Case & $\\bar r$ tracer & $\\bar r_T$ & max $r$ tracer & $b$ tracer & $b$ two-stream & closure RMS (K) \\\\",
         "\\midrule"]
    for n in names:
        t, m = results[n]["tracer"], results[n]["metrics"]
        if not t:
            continue
        L.append(f"{LABEL[n]} & {t['recirc_tracer_mean']:.3f} & {t['recirc_T_mean']:.3f} & {t['recirc_tracer_max']:.2f} & "
                 f"{t['bypass_tracer']:.3f} & {m['bypass_2stream']:.3f} & {t['closure_rms_K']:.2f} \\\\")
    L += ["\\bottomrule", "\\end{tabular}"]
    (TAB / "tab_s5a_tracer.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    L = ["\\begin{tabular}{lrrrrr}", "\\toprule",
         "Case & Cells & Time steps & Wall time (min) & $\\mu$s/cell/step & Peak MB \\\\", "\\midrule"]
    for n in names:
        c = results[n]["cost"]
        L.append(f"{n.replace('s5a_', '').replace('_', ' ')} & {c['cells']:,} & {c['steps']:,} & {c['wall_s'] / 60:.1f} & "
                 f"{c.get('us_per_cell_step', float('nan')):.2f} & {c['peak_MB']:.0f} \\\\".replace(",", "{,}"))
    versions = ", ".join(sorted({results[n]["cost"]["version"] for n in names}))
    cores = sorted({results[n]["cost"]["cores"] for n in names})
    cores_txt = f"{cores[0]} core(s) per run" if len(cores) == 1 else f"{cores[0]}-{cores[-1]} cores per run"
    L += ["\\midrule", f"\\multicolumn{{6}}{{l}}{{OpenFOAM {versions}; {cores_txt}; $\\mu$s/cell/step counts every core used}} \\\\",
          "\\bottomrule", "\\end{tabular}"]
    (TAB / "tab_s5a_cost.tex").write_text("\n".join(L) + "\n", encoding="utf-8")


# ---------------------------------------------------------------------------
def main():
    names = [n for n in ORDER if (RUNS / n).exists() and finished(RUNS / n)]
    if not names:
        sys.exit("No Stage 5a results. Run the WSL script first (see the README).")
    results, runs = {}, {}
    for n in names:
        run, Tm, Um, res = analyse_run(n)
        results[n], runs[n] = res, (run, Tm, Um)
        m, c, t = res["metrics"], res["checks"], res["tracer"]
        print(f"{n:16s} RTI {m['RTI']:6.1f} %  RCI_HI {m['RCI_HI']:5.1f} %  max inlet {m['inlet_max_C']:5.2f} C "
              f"({m['inlet_max_rack']})  r_tracer {t['recirc_tracer_mean'] if t else float('nan'):.3f}  "
              f"b_tracer {t['bypass_tracer'] if t else float('nan'):.3f}  energy {c['energy_balance_pct']:+.2f} %")
    # Repeatability: the baseline again against the Stage 4 3D room
    rep = None
    s4sum = PROJECT_DIR / "results" / "stage4" / "room_summary.json"
    if "s5a_base" in results and s4sum.exists():
        s4r = json.loads(s4sum.read_text())["runs"].get("s4_3d_h10cm_realizableKE")
        if s4r:
            a = np.concatenate([np.array(v) for v in results["s5a_base"]["inlet_bands"].values()])
            b = np.concatenate([np.array(s4r["inlet_bands"][r]) for r in results["s5a_base"]["inlet_bands"]])
            rep = {"rms_K": float(np.sqrt(np.mean((a - b) ** 2))), "max_K": float(np.abs(a - b).max()),
                   "inlet_max_s5a": float(a.max()), "inlet_max_s4": float(b.max())}
            print(f"Repeatability (s5a_base vs Stage 4 3D room): inlet bands differ by {rep['rms_K']:.2f} K RMS, "
                  f"{rep['max_K']:.2f} K at most")
    FIG.mkdir(parents=True, exist_ok=True)
    fig_phi(results, OUT / "fig_s5a_phi.png")
    fig_inlets(results, OUT / "fig_s5a_inlets.png")
    if any(r["tracer"] for r in results.values()):
        fig_tracer(results, OUT / "fig_s5a_tracer.png")
    fig_planviews(runs, ["s5a_phi0.9", "s5a_cac_phi0.9", "s5a_hac_phi0.9"], OUT / "fig_s5a_containment.png")
    fig_sections(runs, ["s5a_base", "s5a_blank"], OUT / "fig_s5a_blank.png")
    fig_planviews(runs, ["s5a_base", "s5a_hotrack"], OUT / "fig_s5a_hotrack.png")
    for f in OUT.glob("fig_s5a_*.png"):
        shutil.copy(f, FIG / f.name)
    write_tables(results)
    summary = {"runs": {k: {kk: vv for kk, vv in v.items() if kk != "series"} for k, v in results.items()},
               "series": {k: v["series"] for k, v in results.items()}, "repeatability_vs_stage4": rep}
    (OUT / "design_summary.json").write_text(json.dumps(summary, indent=1, default=float))
    print(f"Saved {OUT / 'design_summary.json'}")


def finished(p):
    """Only complete runs: status ok and every frame of the window saved."""
    st_file = p / "run_stats.txt"
    if not (p / "frames").exists() or not st_file.exists():
        return False
    st = {a.strip(): b.strip() for a, b in (l.split(":", 1) for l in st_file.read_text().splitlines() if ":" in l)}
    if st.get("status") != "ok" or int(st.get("frames_saved", 0)) < int(st.get("expected_frames", 1)):
        print(f"  skipped {p.name}: status {st.get('status')}")
        return False
    return True


if __name__ == "__main__":
    main()
