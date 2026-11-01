"""
s4b_04_analyse_kuzay.py  --  Stage 4b, step 4: compare our simplified model of
the Kuzay et al. (2022) data centre with their measurements.

Run it AFTER the Stage 4b runs (Windows, in the project folder):
    wsl -d Ubuntu-24.04 bash wsl/s4b_run_kuzay_cases.sh
and after scripts/s4b_01_kuzay_measurements.py.

For every finished run in results/stage4b/runs/ it
  1. samples the exhaust temperature where the measured sensors are: 5 cm
     behind the back of rack 3, averaged across the rack's width, at the
     middle height of slots 20, 22, ..., 42 (and again 0.14 m behind, where
     the authors' own CFD probes were);
  2. averages over the window (150-300 s), with batch-means standard errors
     and a first-half/second-half check that the run had settled;
  3. checks conservation (cooler supply = cooler return, server front =
     back, heat carried away by the cooler = server heat);
  4. compares with the measurements: bias (mean of model - measured), RMS
     error, largest error, the RMS error left after removing the bias
     ("shape" error), and the same for the exhaust temperature measured
     relative to the cooler's return temperature (which removes the effect
     of heat sources the model does not have, see the paper);
  5. compares the effect of closing the door, the 10 cm and 5 cm meshes and
     the two turbulence models;
then writes figures paper/figures/fig_s4b_*.png, tables
paper/tables/tab_s4b_*.tex and results/stage4b/kuzay_summary.json.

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
from room_frames import Run                # noqa: E402

RUNS = PROJECT_DIR / "results" / "stage4b" / "runs"
OUT = PROJECT_DIR / "results" / "stage4b"
FIG = PROJECT_DIR / "paper" / "figures"
TAB = PROJECT_DIR / "paper" / "tables"
GEOM = json.loads((PROJECT_DIR / "config" / "kuzay_room.json").read_text())
CP = json.loads((PROJECT_DIR / "config" / "room_baseline.json").read_text())["air"]["cp"]
N_BATCH = 5
PLATFORM = GEOM["platform"]["height"]      # heights in the paper are measured from the rack floor

# Helpers shared with Stage 4 (same code, not a copy)
_spec = importlib.util.spec_from_file_location("s4_02", PROJECT_DIR / "scripts" / "s4_02_analyse_room.py")
s4 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s4)
batch_stats = s4.batch_stats


# ---------------------------------------------------------------------------
# The grid of cells as a 3D array (the BoxMesh is a tensor grid)
# ---------------------------------------------------------------------------
def grid_index(run):
    """Cell centres sorted into a 3D array: returns (xc, yc, zc, ix, iy, iz),
    so that cell n sits at [ix[n], iy[n], iz[n]] of an (nx, ny, nz) array."""
    out = []
    for a in range(3):
        c = np.round(run.xyz[:, a], 7)
        u = np.unique(c)
        out.append((u, np.searchsorted(u, c)))
    (xc, ix), (yc, iy), (zc, iz) = out
    return xc, yc, zc, ix, iy, iz


def cell_edges(levels, counts):
    """Cell edges along one direction from the block levels and cells per block."""
    e = [levels[0]]
    for a, b, n in zip(levels[:-1], levels[1:], counts):
        e += list(np.linspace(a, b, n + 1)[1:])
    return np.array(e)


def to_array(run, field, g):
    xc, yc, zc, ix, iy, iz = g
    A = np.full((len(xc), len(yc), len(zc)), np.nan)
    A[ix, iy, iz] = field
    return A


# ---------------------------------------------------------------------------
# Where the sensors are
# ---------------------------------------------------------------------------
def sensor_weights(run, g, distance):
    """A matrix W (n_sensors x n_cells) such that W @ T is the temperature at
    the sensors: `distance` behind the back of rack 3, at the middle height of
    each sensor's slot, averaged across the rack's width. Linear interpolation
    in y (distance) and z (height) between cell centres."""
    xc, yc, zc, ix, iy, iz = g
    x0, x1 = GEOM["racks_x"]["rack3"]
    y_back = GEOM["rack_row"]["y_back"]
    cols = np.where((xc > x0) & (xc < x1))[0]
    hot_rows = np.where(yc < y_back)[0]
    lookup = {(a, b, c): n for n, (a, b, c) in enumerate(zip(ix, iy, iz))}
    z_s = [GEOM["rack_row"]["slot1_bottom_z"] + (u - 0.5) * GEOM["rack_row"]["u_height"]
           for u in GEOM["sensors"]["slots_U"]]
    W = np.zeros((len(z_s), run.n))

    def bracket(centres, value):
        """Two neighbouring indices of `centres` (sorted) and the linear weights."""
        k = int(np.clip(np.searchsorted(centres, value) - 1, 0, len(centres) - 2))
        w = (value - centres[k]) / (centres[k + 1] - centres[k])
        return (k, 1 - w), (k + 1, w)

    y_t = y_back - distance
    ys = yc[hot_rows]
    for s, z in enumerate(z_s):
        for kz, wz in bracket(zc, z):
            for ky, wy in bracket(ys, y_t):
                cells = [lookup[(c, hot_rows[ky], kz)] for c in cols]
                W[s, cells] += wz * wy / len(cells)
    return W, np.array(z_s)


def width_spread(run, g, Tm, distance):
    """Highest minus lowest temperature across the rack width at each sensor
    (time-averaged field): how much the result depends on where along the
    door the sensor actually hangs."""
    xc, yc, zc, ix, iy, iz = g
    A = to_array(run, Tm, g)
    x0, x1 = GEOM["racks_x"]["rack3"]
    cols = np.where((xc > x0) & (xc < x1))[0]
    y_t = GEOM["rack_row"]["y_back"] - distance
    out = []
    for u in GEOM["sensors"]["slots_U"]:
        z = GEOM["rack_row"]["slot1_bottom_z"] + (u - 0.5) * GEOM["rack_row"]["u_height"]
        vals = []
        for c in cols:
            prof_y = np.array([np.interp(z, zc, A[c, j, :]) for j in range(len(yc))])
            ok = ~np.isnan(prof_y) & (yc < GEOM["rack_row"]["y_back"])
            vals.append(np.interp(y_t, yc[ok], prof_y[ok]))
        out.append(max(vals) - min(vals))
    return np.array(out)


def flow_paths(run, g, Tm, Um):
    """Where the cooler's surplus air reaches the hot aisle (time-averaged, kg/s):
      end_in  : in through the plane x' = 2.83 m (just past the end of the row), y' < 0.754 m
      over_in / over_out : in / out through the plane y' = 0.754 m above the racks, along the row
    and the fastest time-averaged speed along the rack fronts (first cells in front of racks 3
    and 4, from the cooler supply level up), the thin layer that sets the time step."""
    xc, yc, zc, ix, iy, iz = g
    sp = run.info["mesh"]
    dx = np.diff(cell_edges(sp["xs"], sp["nx"]))
    dy = np.diff(cell_edges(sp["ys"], sp["ny"]))
    dz = np.diff(cell_edges(sp["zs"], sp["nz"]))
    rho = run.info["rho_supply"]
    y_back, y_front = GEOM["rack_row"]["y_back"], GEOM["rack_row"]["y_front"]
    top = GEOM["rack_row"]["slot1_bottom_z"] + 42 * GEOM["rack_row"]["u_height"]
    Ux, Uy = to_array(run, Um[:, 0], g), to_array(run, Um[:, 1], g)
    i = int(np.argmin(np.abs(xc - 2.83)))
    rows = yc < y_back
    q = Ux[i][rows] * dy[rows][:, None] * dz[None, :]
    j = int(np.argmin(np.abs(yc - y_back)))            # the row of cells just behind the racks' backs
    above, along = zc > top, xc < GEOM["racks_x"]["rack1"][1]
    qy = Uy[along][:, j, :][:, above] * dx[along][:, None] * dz[above][None, :]
    jf = int(np.searchsorted(yc, y_front))              # first row of cells in front of the racks
    sel = (xc < GEOM["racks_x"]["rack3"][1])
    up = zc > GEOM["cooler"]["supply_z"][0]
    layer = np.abs(Ux[sel][:, jf, :][:, up])
    return {"end_in_kg_s": float(rho * np.nansum(np.clip(-q, 0, None))),
            "end_out_kg_s": float(rho * np.nansum(np.clip(q, 0, None))),
            "over_in_kg_s": float(rho * np.nansum(np.clip(-qy, 0, None))),
            "over_out_kg_s": float(rho * np.nansum(np.clip(qy, 0, None))),
            "front_layer_max_speed_m_s": float(np.nanmax(layer))}


# ---------------------------------------------------------------------------
# One run
# ---------------------------------------------------------------------------
def analyse_run(name):
    run = Run(RUNS / name)
    info = run.info
    idx = run.window()
    if len(idx) < 2 * N_BATCH:
        raise ValueError(f"{name}: only {len(idx)} frames in the averaging window")
    g = grid_index(run)
    W5, z_s = sensor_weights(run, g, GEOM["sensors"]["distance_behind_rack_m"])
    W14, _ = sensor_weights(run, g, GEOM["sensors"]["distance_sensitivity_m"])
    servers = list(info["racks"])
    T_sum = np.zeros(run.n)
    U_sum = np.zeros((run.n, 3))
    prof5, prof14 = [], []
    ser = {k: [] for k in ("T_return", "m_tiles", "m_vents", "T_room", "inlet_min", "inlet_mean")}
    srv = {s: {"m": [], "m_front": [], "T_out": [], "T_in": []} for s in servers}
    for i in idx:
        T, U = run.cells(i)
        T_sum += T
        U_sum += U
        prof5.append(W5 @ T)
        prof14.append(W14 @ T)
        f = run.flows(i)
        ser["T_return"].append(f["T_return"])
        ser["m_tiles"].append(f["m_tiles"])
        ser["m_vents"].append(f["m_vents"])
        ser["T_room"].append(T.mean())
        t_in = [f["racks"][s]["T_in_flux"] for s in servers]
        ser["inlet_min"].append(min(t_in))
        ser["inlet_mean"].append(float(np.mean(t_in)))
        for s in servers:
            srv[s]["m"].append(f["racks"][s]["m"])
            srv[s]["m_front"].append(f["racks"][s]["m_front"])
            srv[s]["T_out"].append(f["racks"][s]["T_out"])
            srv[s]["T_in"].append(f["racks"][s]["T_in_flux"])
    Tm, Um = T_sum / len(idx), U_sum / len(idx)
    np.savez_compressed(OUT / f"{name}_mean.npz", T=Tm.astype(np.float32), U=Um.astype(np.float32))
    prof5, prof14 = np.array(prof5), np.array(prof14)
    p_stats = [batch_stats(prof5[:, s]) for s in range(len(z_s))]
    stats = {k: batch_stats(v) for k, v in ser.items()}
    stats["exhaust_mean"] = batch_stats(prof5.mean(axis=1))

    # ---- Conservation -------------------------------------------------------------
    m_t, m_v = np.mean(ser["m_tiles"]), np.mean(ser["m_vents"])
    T_ret = float(np.sum(np.array(ser["T_return"]) * np.array(ser["m_vents"])) / np.sum(ser["m_vents"]))
    q_total = sum(sv["power_W"] for sv in info["servers"])
    heat_out = m_v * CP * (T_ret - info["supply_C"])
    rise = {s: float(np.mean(srv[s]["T_out"]) - np.mean(srv[s]["T_in"])) for s in servers}
    want = {sv["name"]: sv["power_W"] / (np.mean(srv[sv["name"]]["m"]) * CP) for sv in info["servers"]}
    checks = {
        "mass_supply_vs_return_pct": float(100 * (m_v / m_t - 1)),
        "server_front_vs_back_pct": float(100 * max(abs(np.mean(srv[s]["m_front"]) / np.mean(srv[s]["m"]) - 1)
                                                    for s in servers)),
        "server_rise_error_K": float(max(abs(rise[s] - want[s]) for s in servers)),
        "energy_balance_pct": float(100 * (heat_out / q_total - 1)),
        "cooler_flow_kg_s": float(m_t), "cooler_flow_expected_kg_s": float(info["m_cooler_kg_s"]),
    }
    cost = {"cells": run.n, "cores": int(run.stats.get("cores", 1)),
            "wall_s": float(run.stats.get("wall_time_s", "nan")),
            "steps": int(run.stats.get("time_steps", 0) or 0),
            "peak_MB": float(run.stats.get("peak_memory_MB", "nan")),
            "version": run.stats.get("openfoam_version", "?"), "status": run.stats.get("status", "?"),
            "cells_blockMesh": run.stats.get("cells_blockMesh", "?")}
    if cost["steps"]:
        cost["us_per_cell_step"] = cost["wall_s"] * cost["cores"] * 1e6 / (cost["cells"] * cost["steps"])
    # Where the warm air of the hot aisle sits, behind rack 3: in the top part of the
    # rack (slots 37-42) and above the racks (up to the ceiling)
    x0, x1 = GEOM["racks_x"]["rack3"]
    behind = (run.xyz[:, 0] > x0) & (run.xyz[:, 0] < x1) & (run.xyz[:, 1] < GEOM["rack_row"]["y_back"])
    z = run.xyz[:, 2]
    top = GEOM["rack_row"]["slot1_bottom_z"] + 42 * GEOM["rack_row"]["u_height"]
    upper_rack = behind & (z > top - 6 * GEOM["rack_row"]["u_height"]) & (z < top)
    above = behind & (z > top)
    res = {
        "flow_paths": flow_paths(run, g, Tm, Um),
        "hot_aisle_upper_rack3_C": float(Tm[upper_rack].mean()), "hot_aisle_above_racks_C": float(Tm[above].mean()),
        "name": name, "design": info["design"], "model": info["model"], "h": info["h"],
        "frames_in_window": int(len(idx)), "window": [info["average_from"], info["end_time"]],
        "z_sensor_m": z_s.tolist(),
        "profile_C": [p[0] for p in p_stats], "profile_se_C": [p[1] for p in p_stats],
        "profile_half_diff_C": [p[2] for p in p_stats],
        "profile_14cm_C": prof14.mean(axis=0).tolist(),
        "width_spread_K": width_spread(run, g, Tm, GEOM["sensors"]["distance_behind_rack_m"]).tolist(),
        "T_return_C": T_ret, "time_stats": {k: {"mean": v[0], "se": v[1], "half_diff": v[2]}
                                            for k, v in stats.items()},
        "server_T_in_C": {s: float(np.mean(srv[s]["T_in"])) for s in servers},
        "server_T_out_C": {s: float(np.mean(srv[s]["T_out"])) for s in servers},
        "checks": checks, "cost": cost, "it_power_W": q_total,
        "series": {"t": run.times[idx].tolist(), "exhaust_mean": prof5.mean(axis=1).tolist(),
                   **{k: list(map(float, v)) for k, v in ser.items()}},
    }
    return run, Tm, Um, g, res


# ---------------------------------------------------------------------------
# Comparison with the measurements
# ---------------------------------------------------------------------------
def compare(res, meas):
    """Error measures of one run against the measurements of the same design."""
    d = meas["designs"][res["design"]]
    slots = [str(u) for u in GEOM["sensors"]["slots_U"]]
    m = np.array([d["sensors"][s]["mean_C"] for s in slots])
    p = np.array(res["profile_C"])
    e = p - m
    # The same, with each temperature taken relative to the cooler's return temperature
    m_rel = m - d["cooler"]["return_C"]
    p_rel = p - res["T_return_C"]
    e_rel = p_rel - m_rel
    out = {"bias_K": float(e.mean()), "rmse_K": float(np.sqrt(np.mean(e ** 2))),
           "max_abs_K": float(np.abs(e).max()), "max_at_U": int(slots[int(np.argmax(np.abs(e)))]),
           "shape_rmse_K": float(np.sqrt(np.mean((e - e.mean()) ** 2))),
           "rel_bias_K": float(e_rel.mean()), "rel_rmse_K": float(np.sqrt(np.mean(e_rel ** 2))),
           "errors_K": e.tolist(),
           "rmse_14cm_K": float(np.sqrt(np.mean((np.array(res["profile_14cm_C"]) - m) ** 2))),
           "return_error_K": float(res["T_return_C"] - d["cooler"]["return_C"]),
           "min_inlet_error_K": float(res["time_stats"]["inlet_min"]["mean"] - d["cooler"]["min_rack_inlet_C"]),
           "measured_peak_C": float(m.max()), "model_peak_C": float(p.max()),
           "measured_peak_U": int(slots[int(np.argmax(m))]), "model_peak_U": int(slots[int(np.argmax(p))])}
    return out


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def server_slots_rack3(info):
    return [(sv["first"], sv["first"] + sv["height"]) for sv in info["servers"] if sv["rack"] == 3]


def slot_bottom(u):
    return GEOM["rack_row"]["slot1_bottom_z"] + (u - 1) * GEOM["rack_row"]["u_height"] - PLATFORM


def fig_profiles(results, meas, infos, path):
    fig, axes = plt.subplots(1, 2, figsize=(10, 5.2), sharey=True)
    slots = [str(u) for u in GEOM["sensors"]["slots_U"]]
    styles = {(0.05, "realizableKE"): ("#d62728", "-", "o", "model, 5 cm, realizable $k$-$\\varepsilon$"),
              (0.1, "realizableKE"): ("#ff9896", "--", "s", "model, 10 cm, realizable $k$-$\\varepsilon$"),
              (0.1, "kOmegaSST"): ("#1f77b4", "-.", "^", "model, 10 cm, SST")}
    for ax, design in zip(axes, ("open", "closed")):
        d = meas["designs"][design]
        z = np.array([d["sensors"][s]["z_model_m"] for s in slots]) - PLATFORM
        m = np.array([d["sensors"][s]["mean_C"] for s in slots])
        dd = np.array([meas["day_to_day_range_C"].get(s, np.nan) for s in slots])
        info = infos.get(design)
        if info:
            for a, b in server_slots_rack3(info):
                ax.axhspan(slot_bottom(a), slot_bottom(b), color="0.85", lw=0)
        ax.errorbar(m, z, xerr=np.where(np.isnan(dd), 0, dd / 2), fmt="ko", ms=5, capsize=2,
                    label="measured (2 h mean; bar = half the 3-day range)")
        for (h, model), (col, ls, mk, lab) in styles.items():
            for n, r in results.items():
                if r["design"] == design and abs(r["h"] - h) < 1e-9 and r["model"] == model \
                        and "window" not in n:
                    p = np.array(r["profile_C"])
                    ax.plot(p, z, color=col, ls=ls, marker=mk, ms=4, label=lab)
                    if h == 0.05 and model == "realizableKE":
                        w = np.array(r["width_spread_K"]) / 2
                        ax.fill_betweenx(z, p - w, p + w, color=col, alpha=0.12, lw=0)
        ax.axvline(d["cooler"]["return_C"], color="k", ls=":", lw=1)
        ax.text(d["cooler"]["return_C"] + 0.15, 1.97, "measured return", fontsize=7, va="top")
        ax.set_title(f"{d['label']}", fontsize=9)
        ax.set_xlabel("exhaust temperature behind rack 3 ($^\\circ$C)")
        ax.set_xlim(20, 37)
    axes[0].set_ylabel("height above the rack floor (m)")
    axes[0].legend(fontsize=6.5, loc="lower right")
    fig.suptitle("Rack-3 exhaust: model against measurement (grey bands: slots of the loaded servers;"
                 " shading: range across the rack width)", fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def fig_fields(pairs, path):
    """Time-averaged temperature: plan at the height of slot 34 and a vertical
    section through the middle of rack 3, door open and door closed."""
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.2), gridspec_kw={"width_ratios": [1.75, 1]})
    vmin, vmax = 20.5, 30.0
    for row, (design, (run, Tm, Um, g)) in enumerate(pairs.items()):
        xc, yc, zc, ix, iy, iz = g
        sp = run.info["mesh"]
        ex, ey, ez = (cell_edges(sp["xs"], sp["nx"]), cell_edges(sp["ys"], sp["ny"]), cell_edges(sp["zs"], sp["nz"]))
        A = to_array(run, Tm, g)
        Ux, Uy, Uz = (to_array(run, Um[:, c], g) for c in range(3))
        z34 = GEOM["rack_row"]["slot1_bottom_z"] + 33.5 * GEOM["rack_row"]["u_height"]
        kz = int(np.argmin(np.abs(zc - z34)))
        ax = axes[row, 0]
        pc = ax.pcolormesh(ex, ey, A[:, :, kz].T, cmap="coolwarm", vmin=vmin, vmax=vmax, shading="flat")
        st = 3
        X, Y = np.meshgrid(xc, yc, indexing="ij")
        ax.quiver(X[::st, ::st], Y[::st, ::st], Ux[::st, ::st, kz], Uy[::st, ::st, kz], scale=12, width=0.002)
        ax.set_aspect("equal")
        ax.set_title(f"door {design}: plan at {z34 - PLATFORM:.2f} m above the rack floor (slot 34)", fontsize=8)
        ax.set_xlabel("x' (m)")
        ax.set_ylabel("y' (m)")
        x3 = 0.5 * sum(GEOM["racks_x"]["rack3"])
        ix3 = int(np.argmin(np.abs(xc - x3)))
        ax = axes[row, 1]
        ax.pcolormesh(ey, ez, A[ix3, :, :].T, cmap="coolwarm", vmin=vmin, vmax=vmax, shading="flat")
        Y2, Z2 = np.meshgrid(yc, zc, indexing="ij")
        ax.quiver(Y2[::2, ::3], Z2[::2, ::3], Uy[ix3, ::2, ::3], Uz[ix3, ::2, ::3], scale=12, width=0.003)
        ax.set_aspect("equal")
        ax.set_title(f"door {design}: section through rack 3 (x' = {x3:.2f} m)", fontsize=8)
        ax.set_xlabel("y' (m): hot aisle | rack | cold side")
        ax.set_ylabel("z' (m)")
    fig.colorbar(pc, ax=axes, shrink=0.7, label="time-averaged temperature ($^\\circ$C)")
    fig.savefig(path, dpi=200)
    plt.close(fig)


def fig_window(res, path):
    s = res["series"]
    t = np.array(s["t"])
    fig, ax = plt.subplots(figsize=(7, 3.4))
    for key, col, lab in (("T_return", "#d62728", "cooler return temperature"),
                          ("exhaust_mean", "#1f77b4", "mean of the 12 exhaust sensors"),
                          ("T_room", "#2ca02c", "room-mean temperature")):
        ax.plot(t, s[key], color=col, lw=1.0, label=lab)
    ax.axvspan(150, 300, color="k", alpha=0.06)
    ax.set_xlabel("simulated time (s)")
    ax.set_ylabel("temperature ($^\\circ$C)")
    ax.legend(fontsize=7)
    ax.set_title("Window test (door open, 10 cm, 800 s from 23 $^\\circ$C); grey = averaging window", fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------
def tex_name(name):
    return (name.replace("s4b_", "").replace("_", " ").replace("realizableKE", "realizable $k$--$\\varepsilon$")
            .replace("kOmegaSST", "SST").replace("open", "door open").replace("closed", "door closed"))


def write_tables(results, comp, meas):
    TAB.mkdir(parents=True, exist_ok=True)
    slots = [str(u) for u in GEOM["sensors"]["slots_U"]]
    base = {d: f"s4b_{d}_h5cm_realizableKE" for d in ("open", "closed")}
    L = ["\\begin{tabular}{rrrrrrrr}", "\\toprule",
         " & & \\multicolumn{3}{c}{door open} & \\multicolumn{3}{c}{door closed} \\\\",
         "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}",
         "Slot & Height (m) & measured & model & error & measured & model & error \\\\", "\\midrule"]
    for k, s in enumerate(slots):
        z = meas["designs"]["open"]["sensors"][s]["z_model_m"] - PLATFORM
        row = [f"{s}U", f"{z:.2f}"]
        for d in ("open", "closed"):
            mv = meas["designs"][d]["sensors"][s]["mean_C"]
            if base[d] in results:
                pv = results[base[d]]["profile_C"][k]
                row += [f"{mv:.2f}", f"{pv:.2f}", f"{pv - mv:+.2f}"]
            else:
                row += [f"{mv:.2f}", "--", "--"]
        L.append(" & ".join(row) + " \\\\")
    L += ["\\bottomrule", "\\end{tabular}"]
    (TAB / "tab_s4b_profile.tex").write_text("\n".join(L) + "\n", encoding="utf-8")

    L = ["\\begin{tabular}{lrrrrrrr}", "\\toprule",
         "Run & bias & RMS & largest & shape RMS & RMS rel. & $T_{ret}$ & $T_{in,min}$ \\\\",
         " & (K) & (K) & (K) & (K) & return (K) & ($^\\circ$C) & ($^\\circ$C) \\\\", "\\midrule"]
    order = [n for n in results if "window" not in n]
    for n in order:
        c, r = comp[n], results[n]
        L.append(f"{tex_name(n)} & {c['bias_K']:+.2f} & {c['rmse_K']:.2f} & {c['max_abs_K']:.2f} ({c['max_at_U']}U) & "
                 f"{c['shape_rmse_K']:.2f} & {c['rel_rmse_K']:.2f} & {r['T_return_C']:.2f} & "
                 f"{r['time_stats']['inlet_min']['mean']:.2f} \\\\")
    L.append("\\midrule")
    for d in ("open", "closed"):
        cm = meas["designs"][d]["cooler"]
        L.append(f"measured, door {d} & & & & & & {cm['return_C']:.2f} & {cm['min_rack_inlet_C']:.2f} \\\\")
    L += ["\\bottomrule", "\\end{tabular}"]
    (TAB / "tab_s4b_summary.tex").write_text("\n".join(L) + "\n", encoding="utf-8")

    L = ["\\begin{tabular}{lrrrrrr}", "\\toprule",
         "Run & Cells & Cores & Time steps & Wall time (min) & $\\mu$s/cell/step & Peak MB \\\\", "\\midrule"]
    for n in results:
        c = results[n]["cost"]
        L.append(f"{tex_name(n)} & {c['cells']:,} & {c['cores']} & {c['steps']:,} & {c['wall_s'] / 60:.1f} & "
                 f"{c.get('us_per_cell_step', float('nan')):.2f} & {c['peak_MB']:.0f} \\\\".replace(",", "{,}"))
    versions = ", ".join(sorted({r["cost"]["version"] for r in results.values()}))
    L += ["\\midrule", f"\\multicolumn{{7}}{{l}}{{OpenFOAM {versions}; $\\mu$s/cell/step counts every core used}} \\\\",
          "\\bottomrule", "\\end{tabular}"]
    (TAB / "tab_s4b_cost.tex").write_text("\n".join(L) + "\n", encoding="utf-8")


# ---------------------------------------------------------------------------
def finished(p):
    """Only complete runs: status ok and every frame of the window saved."""
    st_file = p / "run_stats.txt"
    if not (p / "frames").exists() or not st_file.exists():
        return False
    st = {a.strip(): b.strip() for a, b in (l.split(":", 1) for l in st_file.read_text().splitlines() if ":" in l)}
    info = json.loads((p / "case_info.json").read_text())
    dt = info["write_interval"]
    want = sum(1 for k in range(1, int(round(info["end_time"] / dt)) + 1) if k * dt >= info["average_from"] - 1e-9)
    have = len(list((p / "frames").glob("t_*.bin")))
    if st.get("status") != "ok" or have < want:
        print(f"  skipped {p.name}: status {st.get('status')}, {have} of {want} frames")
        return False
    return True


def main():
    meas_file = OUT / "measurements.json"
    if not meas_file.exists():
        sys.exit("Run scripts/s4b_01_kuzay_measurements.py first.")
    meas = json.loads(meas_file.read_text())
    pref = ["s4b_open_h5cm_realizableKE", "s4b_closed_h5cm_realizableKE", "s4b_open_h10cm_realizableKE",
            "s4b_closed_h10cm_realizableKE", "s4b_open_h10cm_kOmegaSST", "s4b_open_h10cm_window"]
    names = [n for n in pref if (RUNS / n).exists() and finished(RUNS / n)]
    names += sorted(p.name for p in RUNS.glob("s4b_*") if p.name not in pref and finished(p))
    if not names:
        sys.exit("No Stage 4b results. Run the WSL script first (see the README).")
    results, runs, comp = {}, {}, {}
    for name in names:
        try:
            run, Tm, Um, g, res = analyse_run(name)
        except (ValueError, FileNotFoundError) as err:
            print(f"  skipped {name}: {err}")
            continue
        results[name], runs[name] = res, (run, Tm, Um, g)
        k = res["checks"]
        if "window" in name:               # averaged from t = 0: not compared with the measurements
            print(f"{name:32s} (window test) T_ret {res['T_return_C']:.2f} C  energy {k['energy_balance_pct']:+.2f} %")
            continue
        comp[name] = compare(res, meas)
        c = comp[name]
        print(f"{name:32s} bias {c['bias_K']:+5.2f} K  RMS {c['rmse_K']:4.2f} K  shape {c['shape_rmse_K']:4.2f} K  "
              f"rel {c['rel_rmse_K']:4.2f} K  T_ret {res['T_return_C']:.2f} C  "
              f"mass {k['mass_supply_vs_return_pct']:+.3f} %  energy {k['energy_balance_pct']:+.2f} %")
    # ---- Door, mesh and model comparisons ---------------------------------------------
    diffs = {}

    def diff(a, b, label):
        if a in results and b in results:
            dp = np.array(results[a]["profile_C"]) - np.array(results[b]["profile_C"])
            diffs[label] = {"per_sensor_K": dp.tolist(), "max_abs_K": float(np.abs(dp).max()),
                            "mean_K": float(dp.mean()),
                            "T_return_K": results[a]["T_return_C"] - results[b]["T_return_C"],
                            "T_room_K": results[a]["time_stats"]["T_room"]["mean"]
                                        - results[b]["time_stats"]["T_room"]["mean"]}
    diff("s4b_closed_h5cm_realizableKE", "s4b_open_h5cm_realizableKE", "door closed - open (5 cm)")
    diff("s4b_closed_h10cm_realizableKE", "s4b_open_h10cm_realizableKE", "door closed - open (10 cm)")
    diff("s4b_open_h5cm_realizableKE", "s4b_open_h10cm_realizableKE", "5 cm - 10 cm (door open)")
    diff("s4b_closed_h5cm_realizableKE", "s4b_closed_h10cm_realizableKE", "5 cm - 10 cm (door closed)")
    diff("s4b_open_h10cm_kOmegaSST", "s4b_open_h10cm_realizableKE", "SST - realizable (door open, 10 cm)")
    meas_door = np.array([meas["door_effect_measured_C"][str(u)] for u in GEOM["sensors"]["slots_U"]])
    for k, v in diffs.items():
        print(f"  {k:38s} largest {v['max_abs_K']:.2f} K, mean {v['mean_K']:+.2f} K, return {v['T_return_K']:+.2f} K")
    print(f"  measured door effect (closed - open): mean {meas_door.mean():+.2f} K, "
          f"largest {np.abs(meas_door).max():.2f} K")

    # ---- Figures --------------------------------------------------------------------
    FIG.mkdir(parents=True, exist_ok=True)
    infos = {}
    for d in ("open", "closed"):
        n = f"s4b_{d}_h5cm_realizableKE"
        n = n if n in runs else f"s4b_{d}_h10cm_realizableKE"
        if n in runs:
            infos[d] = runs[n][0].info
    fig_profiles(results, meas, infos, OUT / "fig_s4b_profiles.png")
    pairs = {d: runs[f"s4b_{d}_h5cm_realizableKE"] for d in ("open", "closed")
             if f"s4b_{d}_h5cm_realizableKE" in runs}
    if len(pairs) < 2:                         # fall back on the 10 cm runs
        pairs = {d: runs[f"s4b_{d}_h10cm_realizableKE"] for d in ("open", "closed")
                 if f"s4b_{d}_h10cm_realizableKE" in runs}
    if pairs:
        fig_fields(pairs, OUT / "fig_s4b_fields.png")
    if "s4b_open_h10cm_window" in results:
        fig_window(results["s4b_open_h10cm_window"], OUT / "fig_s4b_window.png")
    for f in OUT.glob("fig_s4b_*.png"):
        shutil.copy(f, FIG / f.name)
    write_tables(results, comp, meas)
    summary = {"runs": {k: {kk: vv for kk, vv in v.items() if kk != "series"} for k, v in results.items()},
               "series": {k: v["series"] for k, v in results.items()},
               "comparison": comp, "differences": diffs,
               "measured_door_effect_K": meas_door.tolist()}
    (OUT / "kuzay_summary.json").write_text(json.dumps(summary, indent=1, default=float))
    print(f"Saved {OUT / 'kuzay_summary.json'}")


if __name__ == "__main__":
    main()
