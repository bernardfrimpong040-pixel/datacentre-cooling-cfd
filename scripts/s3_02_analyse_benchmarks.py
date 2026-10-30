"""
s3_02_analyse_benchmarks.py  --  Stage 3, step 2: compare every benchmark run
with its published data, estimate the mesh error (grid convergence index) and
measure the cost of the solver on this laptop.

Run it AFTER (Windows):  wsl -d Ubuntu-24.04 bash wsl/s3_run_benchmarks.sh

What it does:
  1. Lid-driven cavity: u on the vertical centre line and v on the horizontal
     centre line against Ghia et al. (1982), Re = 100 and 1000.
  2. Heated cavity: u_max, v_max and the hot-wall Nusselt number against de
     Vahl Davis (1983) for Ra = 1e4, 1e5, 1e6; ideal gas versus Boussinesq.
  3. Backward-facing step: reattachment length against Driver & Seegmiller
     (1985) for three turbulence models.
  4. Grid convergence index (Roache 1994; Celik et al. 2008) for one quantity
     of each benchmark, from the three meshes.
  5. Cost: microseconds per cell per iteration and memory per million cells,
     which replace the Stage 1 rules of thumb for the room cases.
  6. Figures, LaTeX tables and results/stage3/benchmark_summary.json.

Run time: about 10 seconds.
"""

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
from foam_case import RectMesh, read_internal_field  # noqa: E402

RUNS = PROJECT_DIR / "results" / "stage3" / "runs"
OUT = PROJECT_DIR / "results" / "stage3"
DATA = PROJECT_DIR / "data" / "benchmarks"
FIG = PROJECT_DIR / "paper" / "figures"
TAB = PROJECT_DIR / "paper" / "tables"


# ---------------------------------------------------------------------------
# Reading one run
# ---------------------------------------------------------------------------
def read_kv(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        if ":" in line:
            a, b = line.split(":", 1)
            out[a.strip()] = b.strip()
    return out


def load_run(name):
    """Return info, cell centres, U (and T) for run `name`, or None if missing/failed."""
    folder = RUNS / name
    if not (folder / "U").exists():
        return None
    info = json.loads((folder / "case_info.json").read_text())
    mesh = RectMesh.from_spec(info["mesh"])
    run = {"info": info, "xy": mesh.cell_centres(), "U": read_internal_field(folder / "U"),
           "stats": read_kv(folder / "run_stats.txt"), "name": name}
    if (folder / "T").exists():
        try:
            run["T"] = read_internal_field(folder / "T")
        except ValueError:          # isothermal cases write a uniform T
            run["T"] = None
    return run


def read_csv(path):
    """Read a CSV whose first lines are '#' comments (the source notes) into
    a dict {column name: numpy array}."""
    lines = [l for l in Path(path).read_text(encoding="utf-8").splitlines()
             if l.strip() and not l.startswith("#")]
    names = lines[0].split(",")
    rows = np.array([[float(v) for v in l.split(",")] for l in lines[1:]])
    return {n: rows[:, i] for i, n in enumerate(names)}


def column_values(xy, values, x0):
    """Values on the vertical line x = x0 of a structured mesh: average of the two
    nearest columns of cell centres (exact for a line midway between them)."""
    xs = np.unique(np.round(xy[:, 0], 12))
    order = np.argsort(np.abs(xs - x0))
    xa, xb = xs[order[0]], xs[order[1]]
    wa = abs(xb - x0) / abs(xb - xa)              # linear weights
    sa, sb = np.isclose(xy[:, 0], xa), np.isclose(xy[:, 0], xb)
    ya, yb = xy[sa, 1], xy[sb, 1]
    ia, ib = np.argsort(ya), np.argsort(yb)
    return ya[ia], wa * values[sa][ia] + (1 - wa) * values[sb][ib]


def row_values(xy, values, y0):
    """Same as column_values for the horizontal line y = y0."""
    swapped = xy[:, ::-1]
    return column_values(swapped, values, y0)


def peak_parabola(x, f, i):
    """Refine the extreme value at index i with a parabola through 3 points."""
    if i == 0 or i == len(f) - 1:
        return x[i], f[i]
    x0, x1, x2 = x[i - 1:i + 2]
    f0, f1, f2 = f[i - 1:i + 2]
    denom = (x0 - x1) * (x0 - x2) * (x1 - x2)
    a = (x2 * (f1 - f0) + x1 * (f0 - f2) + x0 * (f2 - f1)) / denom
    b = (x2 ** 2 * (f0 - f1) + x1 ** 2 * (f2 - f0) + x0 ** 2 * (f1 - f2)) / denom
    if a == 0:
        return x[i], f[i]
    c = f1 - a * x1 ** 2 - b * x1          # the parabola passes through (x1, f1)
    xv = -b / (2 * a)                      # top of f = a x^2 + b x + c
    return xv, a * xv ** 2 + b * xv + c


def wall_nusselt(xy, T, wall, t_wall, L, dT):
    """Local Nusselt numbers along the left (wall = "left") or right ("right")
    wall of a uniform 2D mesh, from a 2nd-order one-sided gradient: a parabola
    through (0, Tw), (h/2, T1), (3h/2, T2), with distance n measured INTO the
    cavity from the wall, has slope at the wall
        dT/dn = (9 T1 - T2 - 8 Tw) / (3 h).
    Heat flowing out of the wall into the air is counted positive:
        Nu = -(dT/dn) L / dT.
    Returns (Nu along the wall, y of the wall cells)."""
    xs = np.unique(np.round(xy[:, 0], 12))
    h = xs[1] - xs[0]
    i1, i2 = (0, 1) if wall == "left" else (-1, -2)
    c1, c2 = np.isclose(xy[:, 0], xs[i1]), np.isclose(xy[:, 0], xs[i2])
    o1, o2 = np.argsort(xy[c1, 1]), np.argsort(xy[c2, 1])
    dTdn = (9 * T[c1][o1] - T[c2][o2] - 8 * t_wall) / (3 * h)
    return -dTdn * L / dT, np.sort(xy[c1, 1])


# ---------------------------------------------------------------------------
# Grid convergence index (Celik et al. 2008, constant refinement ratio)
# ---------------------------------------------------------------------------
def gci(phi_fine, phi_med, phi_coarse, r):
    """Observed order p, extrapolated value and GCI_fine for 3 meshes, refinement ratio r.

        e21 = phi_med - phi_fine,  e32 = phi_coarse - phi_med
        p   = |ln|e32/e21|| / ln r
        phi_ext = (r^p phi_fine - phi_med) / (r^p - 1)
        GCI_fine = 1.25 |(phi_fine - phi_med)/phi_fine| / (r^p - 1)
    """
    e21, e32 = phi_med - phi_fine, phi_coarse - phi_med
    out = {"phi1": phi_fine, "phi2": phi_med, "phi3": phi_coarse, "r": r}
    if e21 == 0 or e32 == 0:
        out.update({"p": None, "phi_ext": phi_fine, "gci_fine": 0.0, "monotonic": True,
                    "converging": e32 != 0})
        return out
    monotonic = (e32 / e21) > 0
    # Converging means the changes SHRINK as the mesh is refined: |e32| > |e21|.
    # If they grow, the formula below would still give a positive p and a small
    # GCI, which would be misleading, so this case is flagged.
    converging = abs(e32) > abs(e21)
    p = abs(math.log(abs(e32 / e21))) / math.log(r)
    rp = r ** p
    out.update({"p": p, "phi_ext": (rp * phi_fine - phi_med) / (rp - 1),
                "gci_fine": 1.25 * abs((phi_fine - phi_med) / phi_fine) / (rp - 1),
                "monotonic": monotonic, "converging": converging})
    return out


# ---------------------------------------------------------------------------
# 1. Lid-driven cavity
# ---------------------------------------------------------------------------
def analyse_cavity(summary):
    gu = read_csv(DATA / "ghia1982_u_vertical_centreline.csv")
    gv = read_csv(DATA / "ghia1982_v_horizontal_centreline.csv")
    res = {}
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.0))
    styles = {32: ":", 64: "--", 128: "-"}
    for re_, n in [(100, 64), (1000, 32), (1000, 64), (1000, 128)]:
        run = load_run(f"s3_cavity_Re{re_}_n{n}")
        if run is None:
            continue
        L, U = run["info"]["L"], run["info"]["U_lid"]
        y, u = column_values(run["xy"], run["U"][:, 0], L / 2)
        x, v = row_values(run["xy"], run["U"][:, 1], L / 2)
        # Add the wall values so interpolation works up to the walls
        y_full = np.concatenate([[0.0], y / L, [1.0]]); u_full = np.concatenate([[0.0], u / U, [1.0]])
        x_full = np.concatenate([[0.0], x / L, [1.0]]); v_full = np.concatenate([[0.0], v / U, [0.0]])
        u_at = np.interp(gu["y"], y_full, u_full)
        v_at = np.interp(gv["x"], x_full, v_full)
        ref_u, ref_v = gu[f"u_Re{re_}"], gv[f"v_Re{re_}"]
        # Compare at Ghia's own point y = 0.1719 (their most negative tabulated u at
        # Re 1000) rather than at our true minimum, which lies between their points.
        k_ref = int(np.argmin(gu["u_Re1000"]))
        u_pt = u_at[k_ref]
        res[f"Re{re_}_n{n}"] = {
            "rms_u": float(np.sqrt(np.mean((u_at - ref_u) ** 2))),
            "rms_v": float(np.sqrt(np.mean((v_at - ref_v) ** 2))),
            "max_abs_u": float(np.max(np.abs(u_at - ref_u))),
            "max_abs_v": float(np.max(np.abs(v_at - ref_v))),
            "u_pt": float(u_pt), "u_pt_ghia": float(ref_u[k_ref]), "y_pt": float(gu["y"][k_ref]),
        }
        label = f"Re {re_}, {n}$^2$"
        color = "#1f77b4" if re_ == 100 else "#d62728"
        axes[0].plot(u_full, y_full, ls=styles[n], color=color, lw=1.4, label=label)
        axes[1].plot(x_full, v_full, ls=styles[n], color=color, lw=1.4, label=label)
    for re_, mk in [(100, "o"), (1000, "s")]:
        axes[0].plot(gu[f"u_Re{re_}"], gu["y"], mk, mfc="none", color="k", ms=5, label=f"Ghia et al., Re {re_}")
        axes[1].plot(gv["x"], gv[f"v_Re{re_}"], mk, mfc="none", color="k", ms=5, label=f"Ghia et al., Re {re_}")
    axes[0].set_xlabel("$u/U_{lid}$ on $x = L/2$"); axes[0].set_ylabel("$y/L$")
    axes[1].set_xlabel("$x/L$"); axes[1].set_ylabel("$v/U_{lid}$ on $y = L/2$")
    axes[0].legend(fontsize=7); axes[1].legend(fontsize=7)
    fig.suptitle("Lid-driven cavity: this work (lines) against Ghia et al. (1982)", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / "fig_s3_cavity.png", dpi=200); plt.close(fig)
    summary["cavity"] = res
    if all(f"Re1000_n{n}" in res for n in (32, 64, 128)):
        summary.setdefault("gci", {})["cavity u(y=0.1719) (Re 1000)"] = gci(
            res["Re1000_n128"]["u_pt"], res["Re1000_n64"]["u_pt"], res["Re1000_n32"]["u_pt"], 2.0)


# ---------------------------------------------------------------------------
# 2. Heated cavity
# ---------------------------------------------------------------------------
def heated_quantities(run):
    """Benchmark numbers of one heated-cavity run.

    The benchmark of de Vahl Davis assumes the strict Boussinesq limit, in which
    the flow is centro-symmetric: the fastest flow to the right near the top
    (u_max) equals the fastest flow to the left near the bottom (|u_min|), and
    likewise for v. Our runs keep the density variation in every term (ideal gas,
    or OpenFOAM's Boussinesq law, which also uses rho(T) in the inertia), so the
    hot side runs slightly faster: an asymmetry of order dT / (2 T0) = 1.7 %,
    the error size found in Stage 2. We therefore compare the AVERAGE of the two
    peaks with the benchmark, and report the asymmetry separately.
    """
    info = run["info"]
    L, alpha, dT, T0 = info["L"], info["alpha"], info["dT"], info["T0"]
    xy, U, T = run["xy"], run["U"], run["T"]
    y, u = column_values(xy, U[:, 0], L / 2)
    x, v = row_values(xy, U[:, 1], L / 2)
    u, v = u * L / alpha, v * L / alpha                         # scale by kappa/L
    y_um, u_max = peak_parabola(y / L, u, int(np.argmax(u)))
    _, u_min = peak_parabola(y / L, -u, int(np.argmax(-u)))     # size of the most negative u
    x_vm, v_max = peak_parabola(x / L, v, int(np.argmax(v)))
    _, v_min = peak_parabola(x / L, -v, int(np.argmax(-v)))
    # Hot wall (left): heat flows from the wall into the air, Nu > 0.
    # Cold wall (right): heat flows from the air into the wall, so the formula
    # gives Nu < 0 there; its size must equal the hot-wall value in steady state.
    nu_hot, yw = wall_nusselt(xy, T, "left", T0 + dT / 2, L, dT)
    nu_cold, _ = wall_nusselt(xy, T, "right", T0 - dT / 2, L, dT)
    nu_cold = -nu_cold
    return {"u_max": float(u_max), "u_min_abs": float(u_min), "y_umax": float(y_um),
            "v_max": float(v_max), "v_min_abs": float(v_min), "x_vmax": float(x_vm),
            "u_sym": float((u_max + u_min) / 2), "v_sym": float((v_max + v_min) / 2),
            "asym_u_pct": float(100 * (u_max - u_min) / ((u_max + u_min) / 2)),
            "asym_v_pct": float(100 * (v_max - v_min) / ((v_max + v_min) / 2)),
            "Nu_hot": float(np.mean(nu_hot)), "Nu_cold": float(np.mean(nu_cold)),
            "Nu_avg": float((np.mean(nu_hot) + np.mean(nu_cold)) / 2),
            "Nu_max": float(np.max(nu_hot)), "y_Numax": float(yw[int(np.argmax(nu_hot))] / L)}


def analyse_heated(summary):
    ref = read_csv(DATA / "devahldavis1983_table5.csv")
    refd = {ra: {k: ref[k][i] for k in ref} for i, ra in enumerate(ref["Ra"])}
    res = {}
    names = [("Ra1e4_n64", 1e4), ("Ra1e5_n32", 1e5), ("Ra1e5_n64", 1e5), ("Ra1e5_n128", 1e5),
             ("Ra1e6_n128", 1e6), ("Ra1e5_n64_boussinesq", 1e5)]
    for tag, ra in names:
        run = load_run(f"s3_heated_{tag}")
        if run is None or run.get("T") is None:
            continue
        q = heated_quantities(run)
        r = refd[ra]
        q.update({"ref_u_max": float(r["u_max"]), "ref_v_max": float(r["v_max"]),
                  "ref_Nu": float(r["Nu_bar"]), "ref_Nu_max": float(r["Nu_max"])})
        q["err_u_max_pct"] = 100 * (q["u_sym"] / q["ref_u_max"] - 1)     # symmetric average
        q["err_v_max_pct"] = 100 * (q["v_sym"] / q["ref_v_max"] - 1)
        q["wall_balance_pct"] = 100 * (q["Nu_hot"] / q["Nu_cold"] - 1)   # heat in = heat out?
        q["err_Nu_pct"] = 100 * (q["Nu_avg"] / q["ref_Nu"] - 1)
        q["err_Nu_max_pct"] = 100 * (q["Nu_max"] / q["ref_Nu_max"] - 1)
        res[tag] = q
    summary["heated"] = res
    if all(k in res for k in ("Ra1e5_n32", "Ra1e5_n64", "Ra1e5_n128")):
        g = summary.setdefault("gci", {})
        for k, label in (("Nu_avg", "heated Nu (Ra 1e5)"), ("u_sym", "heated u_max (Ra 1e5)")):
            g[label] = gci(res["Ra1e5_n128"][k], res["Ra1e5_n64"][k], res["Ra1e5_n32"][k], 2.0)
    # Figure: (a) the Ra = 1e5 flow itself, (b) the errors of every finest-mesh run
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.0), gridspec_kw={"width_ratios": [1, 1.25]})
    run = load_run("s3_heated_Ra1e5_n128")
    if run is not None and run.get("T") is not None:
        L, n = run["info"]["L"], run["info"]["n"]
        # cells are stored row by row (x fastest) for a single block, so reshape to n x n
        order = np.lexsort((run["xy"][:, 0], run["xy"][:, 1]))
        X = run["xy"][order, 0].reshape(n, n) / L
        Y = run["xy"][order, 1].reshape(n, n) / L
        T = run["T"][order].reshape(n, n)
        Uc = run["U"][order, 0].reshape(n, n)
        Vc = run["U"][order, 1].reshape(n, n)
        theta = (T - run["info"]["T0"]) / run["info"]["dT"]          # -0.5 cold ... +0.5 hot
        cs = axes[0].contourf(X, Y, theta, levels=np.linspace(-0.5, 0.5, 21), cmap="coolwarm")
        axes[0].streamplot(X[0], Y[:, 0], Uc, Vc, color="k", density=0.9, linewidth=0.6, arrowsize=0.7)
        fig.colorbar(cs, ax=axes[0], label="$(T - T_0)/\\Delta T$", ticks=[-0.5, 0, 0.5])
        axes[0].set_aspect("equal")
        axes[0].set_xlabel("$x/L$  (hot wall on the left)"); axes[0].set_ylabel("$y/L$")
        axes[0].set_title("(a) Ra = $10^5$, $128^2$: temperature and streamlines", fontsize=9)
    labels, groups = [], [("err_u_max_pct", "$\\bar u_{max}$"), ("err_v_max_pct", "$\\bar v_{max}$"),
                          ("err_Nu_pct", "$\\overline{Nu}$")]
    cases = [("Ra1e4_n64", "Ra $10^4$, $64^2$"), ("Ra1e5_n64", "Ra $10^5$, $64^2$"),
             ("Ra1e5_n64_boussinesq", "Ra $10^5$, $64^2$, Bq."), ("Ra1e5_n128", "Ra $10^5$, $128^2$"),
             ("Ra1e6_n128", "Ra $10^6$, $128^2$")]
    cases = [c for c in cases if c[0] in res]
    width = 0.26
    for j, (key, lab) in enumerate(groups):
        axes[1].bar(np.arange(len(cases)) + (j - 1) * width, [res[c][key] for c, _ in cases], width,
                    label=lab, color=["#1f77b4", "#2ca02c", "#d62728"][j])
    axes[1].axhspan(-1, 1, color="k", alpha=0.08, label="$\\pm1\\%$")
    axes[1].axhline(0, color="k", lw=0.6)
    axes[1].set_xticks(np.arange(len(cases)))
    axes[1].set_xticklabels([lab for _, lab in cases], rotation=20, ha="right", fontsize=8)
    axes[1].set_ylabel("difference from de Vahl Davis (%)")
    axes[1].set_title("(b) error of each benchmark quantity", fontsize=9)
    axes[1].legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(OUT / "fig_s3_heated.png", dpi=200); plt.close(fig)


# ---------------------------------------------------------------------------
# 3. Backward-facing step
# ---------------------------------------------------------------------------
def near_wall_u(run):
    """x/H and u of the first cell row above the floor behind the step."""
    xy, U, H = run["xy"], run["U"], run["info"]["H"]
    behind = xy[:, 0] > 0
    ymin = xy[behind, 1].min()
    sel = behind & np.isclose(xy[:, 1], ymin)
    o = np.argsort(xy[sel, 0])
    return xy[sel, 0][o] / H, U[sel, 0][o]


def reattachment(xh, u):
    """Last place where the near-wall velocity changes from backward (u < 0) to forward."""
    cross = [xh[i] + (xh[i + 1] - xh[i]) * (-u[i]) / (u[i + 1] - u[i])
             for i in range(len(u) - 1) if u[i] < 0 <= u[i + 1]]
    return float(cross[-1]) if cross else float("nan")


def boundary_layer_thickness(run, x_over_h=-4.0):
    """Thickness delta_99 of the boundary layer on the step top (y = H) at
    x = x_over_h * H: the height above the wall where u first reaches 99 % of
    the fastest velocity in that column (the core of the channel)."""
    xy, U, H = run["xy"], run["U"], run["info"]["H"]
    xs = np.unique(np.round(xy[:, 0], 12))
    x0 = xs[np.argmin(np.abs(xs - x_over_h * H))]          # nearest column of cells
    col = np.isclose(xy[:, 0], x0)
    o = np.argsort(xy[col, 1])
    y, u = xy[col, 1][o] - H, U[col, 0][o]                  # height above the step top
    lower = y < 0.5 * (y.max() + y.min())                   # lower half: the step-top layer
    y, u = y[lower], u[lower]
    target = 0.99 * u.max()
    i = int(np.argmax(u >= target))                         # first cell at or above 99 %
    if i == 0:
        return float(y[0] / H)
    return float((y[i - 1] + (y[i] - y[i - 1]) * (target - u[i - 1]) / (u[i] - u[i - 1])) / H)


def analyse_bfs(summary):
    ref = json.loads((DATA / "driver_seegmiller1985.json").read_text())
    res = {}
    fig, ax = plt.subplots(figsize=(7.0, 3.4))
    for model, level, style in [("realizableKE", "coarse", ":"), ("realizableKE", "medium", "--"),
                                ("realizableKE", "fine", "-"), ("kEpsilon", "medium", "-"),
                                ("kOmegaSST", "medium", "-")]:
        run = load_run(f"s3_bfs_{model}_{level}")
        if run is None:
            continue
        xh, u = near_wall_u(run)
        xr = reattachment(xh, u)
        res[f"{model}_{level}"] = {"x_r_over_H": xr,
                                   "delta99_over_H_at_minus4H": boundary_layer_thickness(run),
                                   "error_pct": 100 * (xr / ref["reattachment_x_over_H"] - 1),
                                   "within_experimental_band": bool(abs(xr - ref["reattachment_x_over_H"])
                                                                    <= ref["reattachment_uncertainty"])}
        color = {"realizableKE": "#d62728", "kEpsilon": "#1f77b4", "kOmegaSST": "#2ca02c"}[model]
        if level == "medium" or model == "realizableKE":
            ax.plot(xh, u / run["info"]["U0"], ls=style, color=color, lw=1.3,
                    label=f"{model}, {level} (x$_r$/H = {xr:.2f})")
    xr0, dx = ref["reattachment_x_over_H"], ref["reattachment_uncertainty"]
    ax.axvspan(xr0 - dx, xr0 + dx, color="k", alpha=0.15, label="experiment, 6.26 $\\pm$ 0.10")
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlim(0, 12)
    ax.set_xlabel("$x/H$ behind the step")
    ax.set_ylabel("near-wall $u/U_{ref}$")
    ax.legend(fontsize=7, loc="lower right")
    ax.set_title("Backward-facing step: where the flow re-attaches to the floor", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / "fig_s3_bfs.png", dpi=200); plt.close(fig)
    summary["bfs"] = res
    lv = {k: res.get(f"realizableKE_{k}", {}).get("x_r_over_H") for k in ("coarse", "medium", "fine")}
    if all(v is not None for v in lv.values()):
        summary.setdefault("gci", {})["step x_r/H (realizable k-eps)"] = gci(lv["fine"], lv["medium"], lv["coarse"], 1.5)


# ---------------------------------------------------------------------------
# 5. Cost of the solver on this machine
# ---------------------------------------------------------------------------
def analyse_cost(summary):
    speed_file = PROJECT_DIR / "results" / "stage1" / "openfoam_speed.txt"
    ico_us = float(read_kv(speed_file)["microseconds_per_cell_step"]) if speed_file.exists() else None
    rows = []
    for folder in sorted(RUNS.glob("s3_*")):
        if not (folder / "run_stats.txt").exists():      # still running
            continue
        st = read_kv(folder / "run_stats.txt")
        info = json.loads((folder / "case_info.json").read_text())
        mesh = RectMesh.from_spec(info["mesh"])
        cells, iters = mesh.n_cells(), int(st.get("iterations", 0) or 0)
        wall = float(st.get("wall_time_s", "nan"))
        rows.append({"case": folder.name, "cells": cells, "iterations": iters, "wall_s": wall,
                     "converged": st.get("converged"), "status": st.get("status"),
                     "us_per_cell_iter": wall * 1e6 / (cells * iters) if iters else float("nan"),
                     "peak_MB": float(st.get("peak_memory_MB", "nan")),
                     "version": st.get("openfoam_version"),
                     "cells_blockMesh": st.get("cells_blockMesh")})
    summary["runs"] = rows
    ok = [r for r in rows if r["status"] == "ok" and r["iterations"] > 0]
    if ok:
        cells = np.array([r["cells"] for r in ok], float)
        mem = np.array([r["peak_MB"] for r in ok], float)
        good = mem > 0
        # straight line memory = fixed + slope x cells (needs at least 2 different mesh sizes)
        if len(np.unique(cells[good])) >= 2:
            slope, intercept = np.polyfit(cells[good], mem[good], 1)
        else:
            slope, intercept = float("nan"), float("nan")
        big = [r for r in ok if r["cells"] >= 8000]
        us = float(np.median([r["us_per_cell_iter"] for r in big])) if big else float("nan")
        summary["cost"] = {"median_us_per_cell_iter_8k_plus": us,
                           "F_measured": us / ico_us if ico_us else None,
                           "memory_MB_fixed": float(intercept),
                           "memory_GB_per_million_cells": float(slope) * 1e6 / 1024,
                           "icoFoam_us": ico_us,
                           "note": "cases ran several at a time, so these include sharing the machine"}


# ---------------------------------------------------------------------------
# 6. Tables
# ---------------------------------------------------------------------------
def write_tables(s):
    TAB.mkdir(parents=True, exist_ok=True)
    if s.get("cavity"):
        L = ["\\begin{tabular}{lrrrrrr}", "\\toprule",
             "Case & RMS $u$ & RMS $v$ & max $|\\Delta u|$ & max $|\\Delta v|$ & $u(0.1719L)$ & Ghia \\\\", "\\midrule"]
        for k, r in s["cavity"].items():
            L.append(f"{k.replace('_n', ', ').replace('Re', 'Re ')}$^2$ & {r['rms_u']:.4f} & {r['rms_v']:.4f} & "
                     f"{r['max_abs_u']:.4f} & {r['max_abs_v']:.4f} & {r['u_pt']:.4f} & {r['u_pt_ghia']:.4f} \\\\")
        L += ["\\bottomrule", "\\end{tabular}"]
        (TAB / "tab_s3_cavity.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    if s.get("heated"):
        L = ["\\begin{tabular}{lrrrrrrr}", "\\toprule",
             "Case & $\\bar u_{max}$ & err.\\ (\\%) & $\\bar v_{max}$ & err.\\ (\\%) & asym.\\ $u$ (\\%) & "
             "$\\overline{Nu}$ & err.\\ (\\%) \\\\", "\\midrule"]
        for k, r in s["heated"].items():
            ra, rest = k.split("_n", 1)
            n = rest.split("_")[0]
            name = f"$10^{{{ra[-1]}}}$, ${n}^2$" + (", Bq." if "boussinesq" in k else "")
            L.append(f"{name} & {r['u_sym']:.2f} & {r['err_u_max_pct']:+.2f} & {r['v_sym']:.2f} & "
                     f"{r['err_v_max_pct']:+.2f} & {r['asym_u_pct']:.2f} & {r['Nu_avg']:.3f} & {r['err_Nu_pct']:+.2f} \\\\")
        L += ["\\midrule"]
        for ra in ("1e4", "1e5", "1e6"):
            r = next((v for k, v in s["heated"].items() if k.startswith(f"Ra{ra}")), None)
            if r:
                L.append(f"de Vahl Davis $10^{{{ra[-1]}}}$ & {r['ref_u_max']:.2f} & -- & {r['ref_v_max']:.2f} & -- & 0 & "
                         f"{r['ref_Nu']:.3f} & -- \\\\")
        L += ["\\bottomrule", "\\end{tabular}"]
        (TAB / "tab_s3_heated.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    if s.get("bfs"):
        L = ["\\begin{tabular}{llrrc}", "\\toprule",
             "Model & Mesh & $x_r/H$ & error (\\%) & within $\\pm0.10$ \\\\", "\\midrule"]
        for k, r in s["bfs"].items():
            model, level = k.rsplit("_", 1)
            L.append(f"{model} & {level} & {r['x_r_over_H']:.2f} & {r['error_pct']:+.1f} & "
                     f"{'yes' if r['within_experimental_band'] else 'no'} \\\\")
        L += ["\\midrule", "Experiment & -- & 6.26 & -- & -- \\\\", "\\bottomrule", "\\end{tabular}"]
        (TAB / "tab_s3_bfs.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    if s.get("gci"):
        L = ["\\begin{tabular}{lrrrrrrc}", "\\toprule",
             "Quantity & $\\phi_3$ (coarse) & $\\phi_2$ & $\\phi_1$ (fine) & $p$ & $\\phi_{ext}$ & GCI$_{fine}$ & monotonic \\\\",
             "\\midrule"]
        def latex_name(k):          # plain-text key -> LaTeX (an "_" alone would break LaTeX)
            for a, b in (("u(y=0.1719)", "$u(y{=}0.1719L)$"), ("u_max", "$\\bar u_{max}$"), ("x_r/H", "$x_r/H$"),
                         ("Nu", "$\\overline{Nu}$"), ("1e5", "$10^5$"), ("k-eps", "$k$--$\\varepsilon$")):
                k = k.replace(a, b)
            return k
        for k, g in s["gci"].items():
            p = f"{g['p']:.2f}" if g["p"] is not None else "--"
            L.append(f"{latex_name(k)} & {g['phi3']:.4f} & {g['phi2']:.4f} & {g['phi1']:.4f} & {p} & "
                     f"{g['phi_ext']:.4f} & {100 * g['gci_fine']:.2f}\\,\\% & {'yes' if g['monotonic'] else 'no'} \\\\")
        L += ["\\bottomrule", "\\end{tabular}"]
        (TAB / "tab_s3_gci.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    if s.get("runs"):
        L = ["\\begin{tabular}{lrrrrr}", "\\toprule",
             "Case & Cells & Iterations & Time (s) & $\\mu$s/cell/it & Peak MB \\\\", "\\midrule"]
        for r in s["runs"]:
            L.append(f"{r['case'].replace('s3_', '').replace('_', '\\_')} & {r['cells']:,} & {r['iterations']:,} & "
                     f"{r['wall_s']:.0f} & {r['us_per_cell_iter']:.2f} & {r['peak_MB']:.0f} \\\\".replace(",", "{,}"))
        versions = ", ".join(sorted({str(r["version"]) for r in s["runs"]}))
        L += ["\\midrule", f"\\multicolumn{{6}}{{l}}{{OpenFOAM {versions}; several runs at a time, one core each}} \\\\"]
        L += ["\\bottomrule", "\\end{tabular}"]
        (TAB / "tab_s3_cost.tex").write_text("\n".join(L) + "\n", encoding="utf-8")


def main():
    if not RUNS.exists() or not any(RUNS.glob("s3_*")):
        sys.exit("No Stage 3 results. Run first:  wsl -d Ubuntu-24.04 bash wsl/s3_run_benchmarks.sh")
    OUT.mkdir(parents=True, exist_ok=True)
    summary = {}
    analyse_cavity(summary)
    analyse_heated(summary)
    analyse_bfs(summary)
    analyse_cost(summary)
    (OUT / "benchmark_summary.json").write_text(json.dumps(summary, indent=2, default=float))
    write_tables(summary)
    for f in ("fig_s3_cavity.png", "fig_s3_heated.png", "fig_s3_bfs.png"):
        if (OUT / f).exists():
            shutil.copy(OUT / f, FIG / f)

    # ---- Printed summary --------------------------------------------------------
    print("Lid-driven cavity (RMS difference from Ghia et al., in units of U_lid):")
    for k, r in summary.get("cavity", {}).items():
        print(f"  {k:12s} RMS u {r['rms_u']:.4f}  RMS v {r['rms_v']:.4f}  u(y=0.1719) {r['u_pt']:.4f} (Ghia {r['u_pt_ghia']:.4f})")
    print("Heated cavity (error of the symmetric averages against de Vahl Davis):")
    for k, r in summary.get("heated", {}).items():
        print(f"  {k:22s} u_max {r['err_u_max_pct']:+6.2f} %  v_max {r['err_v_max_pct']:+6.2f} %  "
              f"Nu {r['Nu_avg']:.3f} ({r['err_Nu_pct']:+.2f} %)  asymmetry u {r['asym_u_pct']:.2f} %  "
              f"hot/cold wall {r['wall_balance_pct']:+.3f} %")
    print("Backward-facing step (experiment x_r/H = 6.26 +/- 0.10):")
    for k, r in summary.get("bfs", {}).items():
        print(f"  {k:22s} x_r/H = {r['x_r_over_H']:.2f} ({r['error_pct']:+.1f} %);  "
              f"inlet boundary layer at x = -4H: {r['delta99_over_H_at_minus4H']:.2f} H")
    print("Grid convergence index:")
    for k, g in summary.get("gci", {}).items():
        p = f"{g['p']:.2f}" if g["p"] is not None else "-"
        print(f"  {k:32s} p = {p}, GCI_fine = {100 * g['gci_fine']:.2f} %, monotonic: {g['monotonic']}, "
              f"converging: {g['converging']}")
    c = summary.get("cost")
    if c:
        print(f"Cost: {c['median_us_per_cell_iter_8k_plus']:.2f} us per cell per iteration (cases >= 8k cells); "
              f"F = {c['F_measured'] if c['F_measured'] is None else round(c['F_measured'], 2)}; "
              f"memory about {c['memory_MB_fixed']:.0f} MB + {c['memory_GB_per_million_cells']:.2f} GB per million cells")
    print(f"Saved {OUT / 'benchmark_summary.json'}")


if __name__ == "__main__":
    main()
