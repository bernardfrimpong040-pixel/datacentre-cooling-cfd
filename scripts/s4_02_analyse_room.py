"""
s4_02_analyse_room.py  --  Stage 4, step 2: turn the room runs into numbers,
figures and tables.

Run it AFTER the room runs (Windows, in the project folder):
    wsl -d Ubuntu-24.04 bash wsl/s4_run_room_cases.sh
    wsl -d Ubuntu-24.04 bash wsl/s4_speedup.sh
    wsl -d Ubuntu-24.04 bash wsl/s4_run_room.sh cases/s4_3d_h10cm_realizableKE 6

For every run in results/stage4/runs/ it
  1. averages the saved frames over the averaging window (temperature,
     velocity, return temperature, rack inlet and exhaust temperatures);
  2. estimates the sampling uncertainty of each time average by "batch
     means" (split the window into 5 equal parts; the standard error is the
     spread of the 5 part-averages divided by sqrt(5)), and checks that the
     run had settled (first and second half of the window agree);
  3. checks conservation: tile flow = vent flow, rack front = rack back, and
     heat carried away = rack heat - work of lifting the air (Stage 2);
  4. computes the industry metrics (dc_metrics.py): RCI_HI, RCI_LO, RTI,
     SHI, RHI, recirculation and bypass, and the share of rack inlets above
     the ASHRAE recommended 27 C;
then compares meshes (grid convergence index, Stage 3 formulas) and
turbulence models, measures cost and parallel speed-up, and writes
figures paper/figures/fig_s4_*.png, tables paper/tables/tab_s4_*.tex and
results/stage4/room_summary.json.

Run time: about 1-2 minutes (it reads every saved frame).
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

RUNS = PROJECT_DIR / "results" / "stage4" / "runs"
OUT = PROJECT_DIR / "results" / "stage4"
FIG = PROJECT_DIR / "paper" / "figures"
TAB = PROJECT_DIR / "paper" / "tables"
ROOM = json.loads((PROJECT_DIR / "config" / "room_baseline.json").read_text())
CP = ROOM["air"]["cp"]
G = 9.81
N_BATCH = 5

# The grid convergence index from Stage 3 (same code, not a copy)
_spec = importlib.util.spec_from_file_location("s3_02", PROJECT_DIR / "scripts" / "s3_02_analyse_benchmarks.py")
s3 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s3)


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------
def batch_stats(series):
    """Mean, standard error by batch means, and first-half minus second-half difference."""
    s = np.asarray(series, float)
    batches = np.array_split(s, N_BATCH)
    means = np.array([b.mean() for b in batches])
    se = means.std(ddof=1) / math.sqrt(N_BATCH)
    half = len(s) // 2
    return float(s.mean()), float(se), float(s[half:].mean() - s[:half].mean())


def pad_grid(g, h, size_a, size_b):
    """Repeat the outermost cells onto the walls so a contour plot reaches the
    walls instead of stopping half a cell short. Returns (grid, a, b)."""
    na, nb = g.shape[1], g.shape[0]
    return (np.pad(g, 1, mode="edge"),
            np.concatenate([[0.0], (np.arange(na) + 0.5) * h, [size_a]]),
            np.concatenate([[0.0], (np.arange(nb) + 0.5) * h, [size_b]]))


def column_profile(run, field, x0, y_max=None):
    """Values of a cell field on the vertical line x = x0 (2D runs): the
    average of the two nearest columns of cell centres, as in Stage 3."""
    x, y = run.xyz[:, 0], run.xyz[:, 1]
    xs = np.unique(np.round(x, 9))
    near = xs[np.argsort(np.abs(xs - x0))[:2]]
    prof = []
    for xc in near:
        sel = np.isclose(x, xc)
        o = np.argsort(y[sel])
        prof.append((y[sel][o], field[sel][o]))
    yy = prof[0][0]
    vals = 0.5 * (prof[0][1] + np.interp(yy, prof[1][0], prof[1][1]))
    if y_max is not None:
        keep = yy <= y_max
        yy, vals = yy[keep], vals[keep]
    return yy, vals


def spalding_yplus(u_p, y_p, nu, kappa=0.41, E=9.8):
    """First-cell y+ from the speed u_p at distance y_p from a wall, by solving
    Spalding's law (Section 5.8) for the friction velocity u_tau (bisection):
        y+ = u+ + (1/E) [exp(kappa u+) - 1 - kappa u+ - (kappa u+)^2/2 - (kappa u+)^3/6],
    with u+ = u_p / u_tau and y+ = y_p u_tau / nu. OpenFOAM's E = 9.8."""
    def residual(ut):
        up, yp = u_p / ut, y_p * ut / nu
        ku = kappa * up
        return up + (np.exp(ku) - 1 - ku - ku ** 2 / 2 - ku ** 3 / 6) / E - yp
    lo, hi = 1e-7, 10.0                      # residual > 0 at lo, < 0 at hi
    for _ in range(100):
        mid = math.sqrt(lo * hi)
        if residual(mid) > 0:
            lo = mid
        else:
            hi = mid
    return y_p * math.sqrt(lo * hi) / nu


def wall_yplus(run, Um):
    """y+ of the wall-adjacent cells of a 2D run, from the time-averaged speed
    parallel to each wall (Stage 2 estimated these; here they are measured)."""
    h = run.info["h"]
    x, y = run.xyz[:, 0], run.xyz[:, 1]
    nu = 1.83e-5 / 1.19
    groups = {
        "floor (hot aisles)": (np.isclose(y, h / 2) & ((x < 1.2) | (x > 4.8)), 0),
        "rack tops": (np.isclose(y, 2.0 + h / 2) & (((x > 1.2) & (x < 2.4)) | ((x > 3.6) & (x < 4.8))), 0),
        "ceiling": (np.isclose(y, 3.0 - h / 2) & ~(((x > 0.3) & (x < 0.9)) | ((x > 5.1) & (x < 5.7))), 0),
        "side walls": ((np.isclose(x, h / 2) | np.isclose(x, 6.0 - h / 2)), 1),
    }
    out = {}
    for name, (sel, comp) in groups.items():
        speeds = np.abs(Um[sel, comp])                 # the velocity component along the wall
        yp = np.array([spalding_yplus(u, h / 2, nu) for u in speeds if u > 1e-6])
        out[name] = {"min": float(yp.min()), "median": float(np.median(yp)), "max": float(yp.max())}
    return out


# ---------------------------------------------------------------------------
# One run
# ---------------------------------------------------------------------------
def analyse_run(name):
    run = Run(RUNS / name)
    info = run.info
    idx = run.window()
    if len(idx) < 2 * N_BATCH:
        raise ValueError(f"{name}: only {len(idx)} frames in the averaging window")
    t_sup = info["supply_C"]
    racks = list(info["racks"])
    q_total = (ROOM["racks"]["power_per_rack_W"] * len(racks) if run.dim == 3
               else json.loads((PROJECT_DIR / "results" / "stage2" / "bc_2d_baseline.json").read_text())
               ["values"]["rack_heat_per_row_W"] * len(racks))
    H = ROOM["room"]["height_above_floor_z"]

    # ---- Walk through the frames ------------------------------------------------
    T_sum = np.zeros(run.n)
    U_sum = np.zeros((run.n, run.dim))
    ser = {k: [] for k in ("T_return", "m_tiles", "m_vents", "T_room", "inlet_mean", "inlet_max")}
    rack_ser = {r: {"m": [], "m_front": [], "T_out": [], "T_in": []} for r in racks}
    for i in idx:
        T, U = run.cells(i)
        T_sum += T
        U_sum += U
        f = run.flows(i)
        bands = run.inlet_bands(T)
        allb = np.concatenate(list(bands.values()))
        ser["T_return"].append(f["T_return"])
        ser["m_tiles"].append(f["m_tiles"])
        ser["m_vents"].append(f["m_vents"])
        ser["T_room"].append(T.mean())
        ser["inlet_mean"].append(allb.mean())
        ser["inlet_max"].append(allb.max())
        if run.dim == 2:
            yy, tt = column_profile(run, T, 3.0)
            ser.setdefault("T_cold_top", []).append(float(np.interp(info["rack_height"], yy, tt)))
        for r in racks:
            rack_ser[r]["m"].append(f["racks"][r]["m"])
            rack_ser[r]["m_front"].append(f["racks"][r]["m_front"])
            rack_ser[r]["T_out"].append(f["racks"][r]["T_out"])
            rack_ser[r]["T_in"].append(f["racks"][r]["T_in_flux"])
    Tm, Um = T_sum / len(idx), U_sum / len(idx)
    np.savez_compressed(OUT / f"{name}_mean.npz", T=Tm.astype(np.float32), U=Um.astype(np.float32))

    # ---- Time averages and their sampling uncertainty ---------------------------
    stats = {k: batch_stats(v) for k, v in ser.items()}
    m_t, m_v = np.mean(ser["m_tiles"]), np.mean(ser["m_vents"])
    # Return temperature weighted by mass flow (what a cooling unit actually receives)
    T_ret = float(np.sum(np.array(ser["T_return"]) * np.array(ser["m_vents"])) / np.sum(ser["m_vents"]))
    bands = run.inlet_bands(Tm)
    t_in_all = np.concatenate([bands[r] for r in racks])
    m_r = np.array([np.mean(rack_ser[r]["m"]) for r in racks])
    T_out = np.array([np.mean(rack_ser[r]["T_out"]) for r in racks])
    T_in = np.array([np.mean(rack_ser[r]["T_in"]) for r in racks])
    dT_eq = dm.mean_equipment_dt(T_in, T_out, m_r)
    shi, rhi = dm.shi_rhi(T_in, T_out, m_r, t_sup)
    recirc = {r: (bands[r] - t_sup) / (T_out[k] - t_sup) for k, r in enumerate(racks)}

    # ---- Conservation checks -------------------------------------------------------
    heat_out = m_v * CP * (T_ret - t_sup)
    lift = m_t * G * H
    checks = {
        "mass_tiles_vs_vents_pct": float(100 * (m_v / m_t - 1)),
        "rack_front_vs_back_pct": float(100 * max(abs(np.mean(rack_ser[r]["m_front"]) / np.mean(rack_ser[r]["m"]) - 1)
                                                  for r in racks)),
        "rack_rise_K": float(np.mean(T_out - T_in)),
        "energy_balance_pct": float(100 * (heat_out / (q_total - lift) - 1)),
    }
    metrics = {
        "RCI_HI": float(dm.rci_hi(t_in_all)), "RCI_LO": float(dm.rci_lo(t_in_all)),
        "RTI": float(dm.rti(T_ret, t_sup, ROOM["racks"]["server_temperature_rise_K"])),
        "SHI": shi, "RHI": rhi,
        "bypass": float(dm.bypass_fraction(T_ret, float(np.sum(m_r * T_out) / np.sum(m_r)), t_sup)),
        "recirc_max": float(max(v.max() for v in recirc.values())),
        "recirc_mean": float(np.mean(np.concatenate(list(recirc.values())))),
        "inlet_max_C": float(t_in_all.max()), "inlet_mean_C": float(t_in_all.mean()),
        "share_over_27C": float(np.mean(t_in_all > dm.T_MAX_REC)),
        "T_return_C": T_ret, "dT_equipment_K": float(dT_eq),
    }
    yplus = wall_yplus(run, Um) if run.dim == 2 else None
    if run.dim == 2:
        # Temperature in the middle of the cold aisle at the height of the rack tops:
        # where cold supply air and warm room air meet, so it is sensitive to the mesh
        # and the turbulence model (unlike the return temperature, see the paper)
        yy, tt = column_profile(run, Tm, 3.0)
        metrics["T_cold_aisle_top_C"] = float(np.interp(info["rack_height"], yy, tt))
    cost = {"cells": run.n, "cores": int(run.stats.get("cores", 1)),
            "wall_s": float(run.stats.get("wall_time_s", "nan")),
            "steps": int(run.stats.get("time_steps", 0) or 0),
            "peak_MB": float(run.stats.get("peak_memory_MB", "nan")),
            "version": run.stats.get("openfoam_version", "?"),
            "status": run.stats.get("status", "?"),
            "cells_blockMesh": run.stats.get("cells_blockMesh", "?")}
    if cost["steps"]:
        cost["us_per_cell_step"] = cost["wall_s"] * cost["cores"] * 1e6 / (cost["cells"] * cost["steps"])
    return run, Tm, Um, {
        "name": name, "dim": run.dim, "model": info["model"], "h": info["h"],
        "frames_in_window": int(len(idx)), "window": [info["average_from"], info["end_time"]],
        "time_stats": {k: {"mean": v[0], "se": v[1], "half_diff": v[2]} for k, v in stats.items()},
        "metrics": metrics, "checks": checks, "cost": cost,
        "inlet_bands": {r: bands[r].tolist() for r in racks}, "yplus": yplus,
        "rack_T_out": dict(zip(racks, T_out.tolist())), "rack_T_in": dict(zip(racks, T_in.tolist())),
        "recirculation": {r: recirc[r].tolist() for r in racks},
        "series": {"t": run.times[idx].tolist(), **{k: list(map(float, v)) for k, v in ser.items()}},
    }


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def fig_2d_field(run, Tm, Um, path, title):
    x, y = run.xyz[:, 0], run.xyz[:, 1]
    h = run.info["h"]
    nx, ny = int(round(6.0 / h)), int(round(3.0 / h))
    # Put the cell values on a regular grid (rack cells left empty = NaN)
    ix = np.floor(x / h).astype(int)
    iy = np.floor(y / h).astype(int)
    Tg = np.full((ny, nx), np.nan)
    Ug = np.zeros((ny, nx))
    Vg = np.zeros((ny, nx))
    Tg[iy, ix], Ug[iy, ix], Vg[iy, ix] = Tm, Um[:, 0], Um[:, 1]
    Tg, xc, yc = pad_grid(Tg, h, 6.0, 3.0)
    Ug, Vg = pad_grid(Ug, h, 6.0, 3.0)[0], pad_grid(Vg, h, 6.0, 3.0)[0]
    fig, ax = plt.subplots(figsize=(9.0, 4.6))
    cs = ax.contourf(xc, yc, np.ma.masked_invalid(Tg), levels=np.linspace(18, 31, 27), cmap="coolwarm", extend="both")
    # streamplot needs equally spaced points: use the cell centres (no wall padding)
    ax.streamplot(xc[1:-1], yc[1:-1], np.nan_to_num(Ug[1:-1, 1:-1]), np.nan_to_num(Vg[1:-1, 1:-1]),
                  color="k", density=1.4, linewidth=0.5, arrowsize=0.6)
    for x0 in (1.2, 3.6):
        ax.add_patch(plt.Rectangle((x0, 0), 1.2, 2.0, facecolor="0.55", edgecolor="k", zorder=3))
        ax.text(x0 + 0.6, 1.0, "rack " + ("A" if x0 < 2 else "B"), ha="center", va="center", color="w", zorder=4)
    ax.plot([2.4, 3.6], [0, 0], color="#1f77b4", lw=5, solid_capstyle="butt", zorder=4)
    for x0 in (0.3, 5.1):
        ax.plot([x0, x0 + 0.6], [3, 3], color="#d62728", lw=5, solid_capstyle="butt", zorder=4)
    ax.set_xlim(0, 6)
    ax.set_ylim(0, 3)
    ax.set_aspect("equal")
    ax.set_xlabel("$x$ (m)")
    ax.set_ylabel("height (m)")
    fig.colorbar(cs, ax=ax, label="time-averaged $T$ ($^\\circ$C)", shrink=0.85)
    ax.set_title(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def fig_profiles(results, runs, path):
    """Vertical profiles in the hot and cold aisles: mesh study and models."""
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 4.0))
    styles = {}
    sets = [("realizableKE", 0.05, "--", "#d62728", "5 cm"), ("realizableKE", 0.025, "-", "#d62728", "2.5 cm"),
            ("realizableKE", 0.0125, ":", "k", "1.25 cm"), ("kOmegaSST", 0.025, "-", "#2ca02c", "SST"),
            ("kEpsilon", 0.025, "-", "#1f77b4", "k-$\\varepsilon$"),
            ("buoyantKEpsilon", 0.025, "-.", "#9467bd", "buoyant k-$\\varepsilon$")]
    for model, h, ls, col, lab in sets:
        name = f"s4_2d_h{h * 100:g}cm_{model}"
        if name not in runs:
            continue
        run, Tm, Um = runs[name]
        lab = lab if model == "realizableKE" else lab + " (2.5 cm)"
        if model == "realizableKE" and h != 0.025:
            lab = f"realizable k-$\\varepsilon$, {lab}"
        elif model == "realizableKE":
            lab = "realizable k-$\\varepsilon$, 2.5 cm"
        speed = np.linalg.norm(Um, axis=1)
        # (a) across the room at 2.5 m, above the racks: swap x and y and reuse column_profile
        swapped = type("S", (), {"xyz": run.xyz[:, ::-1]})()
        xx, v = column_profile(swapped, Tm, 2.5)
        axes[0].plot(xx, v, ls=ls, color=col, lw=1.3, label=lab)
        for ax, x0, fld in ((axes[1], 3.0, Tm), (axes[2], 3.0, speed)):
            yy, v = column_profile(run, fld, x0)
            ax.plot(v, yy, ls=ls, color=col, lw=1.3, label=lab)
    axes[0].set_xlabel("$x$ (m)")
    axes[0].set_ylabel("$T$ at height 2.5 m, above the racks ($^\\circ$C)")
    axes[1].set_xlabel("$T$ in the cold aisle, $x=3.0$ m ($^\\circ$C)")
    axes[2].set_xlabel("speed in the cold aisle, $x=3.0$ m (m/s)")
    axes[1].set_ylabel("height (m)")
    axes[2].set_ylabel("height (m)")
    for ax in axes[1:]:
        ax.axhline(2.0, color="0.6", lw=0.6)
    axes[1].text(axes[1].get_xlim()[0], 2.02, " rack top", fontsize=7, color="0.4")
    for x0 in (1.2, 2.4, 3.6, 4.8):
        axes[0].axvline(x0, color="0.85", lw=0.6)
    axes[2].legend(fontsize=7, loc="upper right")
    fig.suptitle("2D room: time-averaged profiles above the racks and in the cold aisle (mesh study and turbulence models)", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def fig_window(results, path):
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.6))
    for name, col, lab in (("s4_2d_h5cm_window_co2", "#d62728", "Courant 2"),
                           ("s4_2d_h5cm_window_co1", "#1f77b4", "Courant 1")):
        if name not in results:
            continue
        s = results[name]["series"]
        t = np.array(s["t"])
        for ax, key in ((axes[0], "T_room"), (axes[1], "T_return")):
            v = np.array(s[key])
            ax.plot(t, v, color=col, lw=0.6, alpha=0.5)
            # running average from 250 s on (the averaging window of the room cases)
            k = t >= 250
            ax.plot(t[k], np.cumsum(v[k]) / np.arange(1, k.sum() + 1), color=col, lw=1.8,
                    label=f"{lab}: running mean from 250 s")
    for ax, lab in ((axes[0], "room-mean temperature ($^\\circ$C)"), (axes[1], "return temperature ($^\\circ$C)")):
        ax.axvspan(250, 500, color="k", alpha=0.06)
        ax.set_xlabel("simulated time (s)")
        ax.set_ylabel(lab)
    axes[1].legend(fontsize=7)
    fig.suptitle("Averaging-window test (2D, 5 cm): the room settles after about 250 s; grey = window used", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def fig_3d(run, Tm, Um, res, path):
    fig = plt.figure(figsize=(11, 7.4))
    # (a) rack inlet temperatures: 10 racks x 10 height bands
    ax = fig.add_subplot(2, 2, 1)
    racks = list(res["inlet_bands"])
    M = np.array([res["inlet_bands"][r] for r in racks]).T
    im = ax.imshow(M, origin="lower", aspect="auto", cmap="coolwarm", vmin=18, vmax=27,
                   extent=[-0.5, len(racks) - 0.5, 0, 2.0])
    for k in range(len(racks)):
        for b in range(M.shape[0]):
            ax.text(k, (b + 0.5) * 0.2, f"{M[b, k]:.1f}", ha="center", va="center", fontsize=5.5)
    ax.set_xticks(range(len(racks)))
    ax.set_xticklabels(racks, fontsize=7)
    ax.set_ylabel("height (m)")
    ax.set_title("(a) rack inlet temperature ($^\\circ$C); 1 and 5 are the row ends", fontsize=9)
    fig.colorbar(im, ax=ax)
    # (b) horizontal slice at z = 1.85 m
    h = run.info["h"]
    x, y, z = run.xyz.T
    ax = fig.add_subplot(2, 2, 2)
    zs = np.unique(np.round(z, 9))
    zc = zs[np.argmin(np.abs(zs - 1.85))]
    sel = np.isclose(z, zc)
    nx, ny = int(round(6.0 / h)), int(round(7.2 / h))
    Tg = np.full((ny, nx), np.nan)
    Ug, Vg = np.zeros((ny, nx)), np.zeros((ny, nx))
    ix, iy = np.floor(x[sel] / h).astype(int), np.floor(y[sel] / h).astype(int)
    Tg[iy, ix], Ug[iy, ix], Vg[iy, ix] = Tm[sel], Um[sel, 0], Um[sel, 1]
    Tg, xc, yc = pad_grid(Tg, h, 6.0, 7.2)
    Ug, Vg = pad_grid(Ug, h, 6.0, 7.2)[0], pad_grid(Vg, h, 6.0, 7.2)[0]
    cs = ax.contourf(xc, yc, np.ma.masked_invalid(Tg), levels=np.linspace(18, 31, 27), cmap="coolwarm", extend="both")
    ax.streamplot(xc[1:-1], yc[1:-1], Ug[1:-1, 1:-1], Vg[1:-1, 1:-1], color="k", density=1.0,
                  linewidth=0.5, arrowsize=0.6)
    ax.set_aspect("equal")
    ax.set_xlabel("$x$ (m)")
    ax.set_ylabel("$y$ (m), along the rows")
    ax.set_title(f"(b) plan view at height {zc:.2f} m", fontsize=9)
    fig.colorbar(cs, ax=ax)
    # (c) and (d): vertical x-z slices at the middle of the row and at a row end
    ys = run.info["mesh"]["ys"]
    for k, (yy, lab) in enumerate(((0.5 * (ys[3] + ys[4]), "row middle (rack 3)"),
                                   (0.5 * (ys[1] + ys[2]), "row end (rack 1)"))):
        ax = fig.add_subplot(2, 2, 3 + k)
        yv = np.unique(np.round(y, 9))
        yc0 = yv[np.argmin(np.abs(yv - yy))]
        sel = np.isclose(y, yc0)
        nz = int(round(3.0 / h))
        Tg = np.full((nz, nx), np.nan)
        Ug, Wg = np.zeros((nz, nx)), np.zeros((nz, nx))
        ix, iz = np.floor(x[sel] / h).astype(int), np.floor(z[sel] / h).astype(int)
        Tg[iz, ix], Ug[iz, ix], Wg[iz, ix] = Tm[sel], Um[sel, 0], Um[sel, 2]
        Tg, xc, zc_ = pad_grid(Tg, h, 6.0, 3.0)
        Ug, Wg = pad_grid(Ug, h, 6.0, 3.0)[0], pad_grid(Wg, h, 6.0, 3.0)[0]
        cs = ax.contourf(xc, zc_, np.ma.masked_invalid(Tg), levels=np.linspace(18, 31, 27), cmap="coolwarm", extend="both")
        ax.streamplot(xc[1:-1], zc_[1:-1], Ug[1:-1, 1:-1], Wg[1:-1, 1:-1], color="k", density=1.0,
                      linewidth=0.5, arrowsize=0.6)
        for x0 in (1.2, 3.6):
            ax.add_patch(plt.Rectangle((x0, 0), 1.2, 2.0, facecolor="0.55", edgecolor="k", zorder=3))
        ax.set_aspect("equal")
        ax.set_xlabel("$x$ (m)")
        ax.set_ylabel("height (m)")
        ax.set_title(f"({'c' if k == 0 else 'd'}) cross-section at the {lab}", fontsize=9)
    fig.suptitle("3D room (10 cm cells, realizable k-$\\varepsilon$): time-averaged temperature and flow", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def fig_speedup(speed, path):
    fig, ax = plt.subplots(figsize=(4.6, 3.4))
    n = np.array(sorted(speed))
    s = np.array([speed[1] / speed[k] for k in n])
    ax.plot(n, s, "o-", color="#d62728", label="measured")
    ax.plot(n, n, "--", color="0.5", label="ideal")
    ax.set_xlabel("cores")
    ax.set_ylabel("speed-up (time on 1 core / time)")
    ax.set_title("3D room, 115,200 cells: parallel speed-up", fontsize=9)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------
def tex_name(name):
    return (name.replace("s4_", "").replace("_", " ").replace("realizableKE", "realizable $k$--$\\varepsilon$")
            .replace("buoyantKEpsilon", "buoyant $k$--$\\varepsilon$").replace("kEpsilon", "$k$--$\\varepsilon$")
            .replace("kOmegaSST", "SST"))


def write_tables(results, gci, speed):
    TAB.mkdir(parents=True, exist_ok=True)
    pref = ["s4_2d_h5cm_realizableKE", "s4_2d_h2.5cm_realizableKE", "s4_2d_h1.25cm_realizableKE",
            "s4_2d_h2.5cm_kOmegaSST", "s4_2d_h2.5cm_kEpsilon", "s4_2d_h2.5cm_buoyantKEpsilon",
            "s4_3d_h10cm_realizableKE"]
    order = [n for n in pref if n in results] + [n for n in results if n not in pref and "window" not in n]
    L = ["\\begin{tabular}{lrrrrrrrr}", "\\toprule",
         "Case & RCI$_{HI}$ & RCI$_{LO}$ & RTI & SHI & bypass & max $T_{in}$ & $>27^\\circ$C & $T_{ret}$ \\\\",
         " & (\\%) & (\\%) & (\\%) & & & ($^\\circ$C) & (\\%) & ($^\\circ$C) \\\\", "\\midrule"]
    for n in order:
        m = results[n]["metrics"]
        shi = m["SHI"] + 0.0 if abs(m["SHI"]) >= 5e-4 else 0.0        # no "-0.000"
        L.append(f"{tex_name(n)} & {m['RCI_HI']:.1f} & {m['RCI_LO']:.1f} & {m['RTI']:.1f} & {shi:.3f} & "
                 f"{m['bypass']:.3f} & {m['inlet_max_C']:.2f} & {100 * m['share_over_27C']:.0f} & {m['T_return_C']:.2f} \\\\")
    L += ["\\bottomrule", "\\end{tabular}"]
    (TAB / "tab_s4_metrics.tex").write_text("\n".join(L) + "\n", encoding="utf-8")

    L = ["\\begin{tabular}{lrrrrrrl}", "\\toprule",
         "Quantity & 5 cm & 2.5 cm & 1.25 cm & $p$ & $\\phi_{ext}$ & GCI$_{fine}$ & note \\\\", "\\midrule"]
    for k, g in gci.items():
        p = f"{g['p']:.2f}" if g.get("p") is not None else "--"
        ext = f"{g['phi_ext']:.3f}" if g.get("phi_ext") is not None else "--"
        gc = f"{100 * g['gci_fine']:.2f}\\,\\%" if g.get("gci_fine") is not None else "--"
        L.append(f"{k} & {g['phi3']:.3f} & {g['phi2']:.3f} & {g['phi1']:.3f} & {p} & {ext} & {gc} & {g['note']} \\\\")
    L += ["\\bottomrule", "\\end{tabular}"]
    (TAB / "tab_s4_gci.tex").write_text("\n".join(L) + "\n", encoding="utf-8")

    L = ["\\begin{tabular}{lrrrrrr}", "\\toprule",
         "Case & Cells & Cores & Time steps & Wall time (min) & $\\mu$s/cell/step & Peak MB \\\\", "\\midrule"]
    for n in order + [n for n in results if "window" in n]:
        c = results[n]["cost"]
        L.append(f"{tex_name(n)} & {c['cells']:,} & {c['cores']} & {c['steps']:,} & {c['wall_s'] / 60:.1f} & "
                 f"{c.get('us_per_cell_step', float('nan')):.2f} & {c['peak_MB']:.0f} \\\\".replace(",", "{,}"))
    if speed:
        L.append("\\midrule")
        L.append("\\multicolumn{7}{l}{3D speed-up test (10 s): " + ", ".join(
            f"{k} core{'s' if k > 1 else ''} {v:.0f} s" for k, v in sorted(speed.items())) + "} \\\\")
    versions = ", ".join(sorted({r["cost"]["version"] for r in results.values()}))
    L += ["\\midrule", f"\\multicolumn{{7}}{{l}}{{OpenFOAM {versions}; $\\mu$s/cell/step counts every core used}} \\\\",
          "\\bottomrule", "\\end{tabular}"]
    (TAB / "tab_s4_cost.tex").write_text("\n".join(L) + "\n", encoding="utf-8")


# ---------------------------------------------------------------------------
def main():
    def finished(p):
        """Only complete runs: status ok and every frame of the window saved
        (a run still in progress, or one that crashed, would give wrong averages)."""
        st_file = p / "run_stats.txt"
        if not (p / "frames").exists() or not st_file.exists():
            return False
        st = {a.strip(): b.strip() for a, b in (l.split(":", 1) for l in st_file.read_text().splitlines() if ":" in l)}
        info = json.loads((p / "case_info.json").read_text())
        dt = info["write_interval"]
        # written times k*dt with 0 < t <= end_time and t >= average_from
        want = sum(1 for k in range(1, int(round(info["end_time"] / dt)) + 1) if k * dt >= info["average_from"] - 1e-9)
        have = len(list((p / "frames").glob("t_*.bin")))
        if st.get("status") != "ok" or have < want:
            print(f"  skipped {p.name}: status {st.get('status')}, {have} of {want} frames")
            return False
        return True

    names = sorted(p.name for p in RUNS.glob("s4_*") if "speedup" not in p.name and finished(p))
    if not names:
        sys.exit("No Stage 4 results. Run the WSL scripts first (see the README).")
    OUT.mkdir(parents=True, exist_ok=True)
    results, runs = {}, {}
    for name in names:
        try:
            run, Tm, Um, res = analyse_run(name)
        except (ValueError, FileNotFoundError) as err:
            print(f"  skipped {name}: {err}")
            continue
        results[name], runs[name] = res, (run, Tm, Um)
        m, c = res["metrics"], res["checks"]
        print(f"{name:32s} RTI {m['RTI']:5.1f} %  RCI_HI {m['RCI_HI']:5.1f} %  max inlet {m['inlet_max_C']:5.2f} C  "
              f"T_ret {m['T_return_C']:.2f} C (se {res['time_stats']['T_return']['se']:.3f})  "
              f"mass {c['mass_tiles_vs_vents_pct']:+.3f} %  energy {c['energy_balance_pct']:+.2f} %")

    # ---- Mesh study (2D, realizable k-eps, r = 2) --------------------------------------
    gci = {}
    trio = [f"s4_2d_h{h}cm_realizableKE" for h in ("5", "2.5", "1.25")]
    if all(n in results for n in trio):
        def q(n, key):
            return results[n]["metrics"][key] if key in results[n]["metrics"] else results[n]["time_stats"][key]["mean"]

        def se(n, key):
            k = {"T_return_C": "T_return", "inlet_max_C": "inlet_max", "inlet_mean_C": "inlet_mean",
                 "T_cold_aisle_top_C": "T_cold_top"}.get(key, key)
            return results[n]["time_stats"][k]["se"] if k in results[n]["time_stats"] else 0.0

        for key, label in (("inlet_max_C", "highest rack inlet ($^\\circ$C)"),
                           ("inlet_mean_C", "mean rack inlet ($^\\circ$C)"),
                           ("T_cold_aisle_top_C", "cold aisle at rack-top height ($^\\circ$C)"),
                           ("T_room", "room-mean temperature ($^\\circ$C)")):
            phi3, phi2, phi1 = (q(n, key) for n in trio)
            g = s3.gci(phi1, phi2, phi3, 2.0)
            noise = 2 * max(se(n, key) for n in trio)
            note = "monotonic" if g["monotonic"] and g.get("converging") else "not monotonic"
            if abs(phi1 - phi2) < noise:
                note = f"$|\\phi_1-\\phi_2|<$ 2 s.e. ({noise:.3f})"
            if not (g["monotonic"] and g.get("converging")):
                g.update({"p": None, "phi_ext": None, "gci_fine": None})
            g["note"] = note
            g["noise_2se"] = noise
            g["spread_K"] = max(phi1, phi2, phi3) - min(phi1, phi2, phi3)
            g["at_inlets"] = key.startswith("inlet")
            gci[label] = g

    # ---- Speed-up -------------------------------------------------------------------
    speed = {}
    for p in RUNS.glob("s4_3d_speedup_np*"):
        st = {a.strip(): b.strip() for a, b in (l.split(":", 1) for l in
              (p / "run_stats.txt").read_text().splitlines() if ":" in l)}
        if st.get("status") == "ok":
            speed[int(st["cores"])] = float(st["wall_time_s"])

    # ---- Figures --------------------------------------------------------------------
    FIG.mkdir(parents=True, exist_ok=True)
    base = "s4_2d_h2.5cm_realizableKE"
    if base in runs:
        fig_2d_field(*runs[base], OUT / "fig_s4_2d_baseline.png",
                     "2D baseline room (2.5 cm, realizable k-$\\varepsilon$): time-averaged temperature and streamlines")
    fig_profiles(results, runs, OUT / "fig_s4_profiles.png")
    fig_window(results, OUT / "fig_s4_window.png")
    d3 = "s4_3d_h10cm_realizableKE"
    if d3 in runs:
        fig_3d(*runs[d3], results[d3], OUT / "fig_s4_3d.png")
    if 1 in speed and len(speed) > 1:
        fig_speedup(speed, OUT / "fig_s4_speedup.png")
    for f in OUT.glob("fig_s4_*.png"):
        shutil.copy(f, FIG / f.name)
    write_tables(results, gci, speed)
    summary = {"runs": {k: {kk: vv for kk, vv in v.items() if kk != "series"} for k, v in results.items()},
               "series": {k: v["series"] for k, v in results.items()},
               "gci": gci, "speedup_wall_s": speed}
    (OUT / "room_summary.json").write_text(json.dumps(summary, indent=1, default=float))
    print("GCI (2D, realizable k-eps):")
    for k, g in gci.items():
        print(f"  {k:36s} {g['phi3']:.3f} {g['phi2']:.3f} {g['phi1']:.3f}  {g['note']}")
    if speed:
        print("Speed-up:", {k: f"{speed[min(speed)] / v * min(speed):.2f}x" for k, v in sorted(speed.items())})
    print(f"Saved {OUT / 'room_summary.json'}")


if __name__ == "__main__":
    main()
