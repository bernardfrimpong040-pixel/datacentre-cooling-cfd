"""
s5b_03_analyse.py  --  Stage 5b, step 3: analyse the Stage 5b runs.

Run it AFTER wsl/s5b_run_cases.sh and scripts/s5b_02_tracer.py. It

  1. analyses the steady room cases (tile layouts and jets, SST repeats) with
     the Stage 5a code (scripts/s5a_03_analyse_design.py: time averages over
     the window, metrics, conservation, settling, tracer), and compares them
     with the Stage 5a runs they change (results/stage5a/design_summary.json);
  2. follows the two cooling-unit failure runs frame by frame (one frame per
     second): the hottest and the mean inlet band, the return temperature and
     the airflows; the time at which the first inlet band passes 27 C (the
     ASHRAE recommended limit) and 32 C (the A1 allowable limit), and where;
  3. compares the measured room with LUMPED racks against the measurements
     and against the Stage 4b runs with one patch pair per server (same 10 cm
     mesh), with the Stage 4b code (scripts/s4b_04_analyse_kuzay.py);
  4. writes 5 figures, 3 LaTeX tables and results/stage5b/stage5b_summary.json.

Run time: about 2-4 minutes.
"""

import importlib.util
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_DIR / "src"))
from room_frames import Run  # noqa: E402


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


A5 = load("s5a_03", PROJECT_DIR / "scripts" / "s5a_03_analyse_design.py")   # Stage 5a analysis
K4 = load("s4b_04", PROJECT_DIR / "scripts" / "s4b_04_analyse_kuzay.py")     # Stage 4b analysis
RUNS = PROJECT_DIR / "results" / "stage5b" / "runs"
OUT = PROJECT_DIR / "results" / "stage5b"
A5.RUNS, A5.OUT, A5.TRACER = RUNS, OUT, OUT / "tracer"          # point the Stage 5a code at Stage 5b
A5.LABEL.update({"s5b_jet50": "tile strip 0.6 m (same airflow)", "s5b_jet33": "tile strip 0.4 m (same airflow)"})
K4.RUNS = RUNS
FIG = PROJECT_DIR / "paper" / "figures"
TAB = PROJECT_DIR / "paper" / "tables"
S5A = PROJECT_DIR / "results" / "stage5a"
T_REC, T_ALLOW = 27.0, 32.0            # ASHRAE recommended upper limit; class A1 allowable upper limit

TILES = ["s5b_jet50", "s5b_jet33", "s5b_tiles_mid", "s5b_tiles_hot"]
SST = {"s5b_sst_base": "s5a_base", "s5b_sst_phi0.9": "s5a_phi0.9", "s5b_sst_cac_phi0.9": "s5a_cac_phi0.9"}
FAIL = ["s5b_fail", "s5b_fail_cac"]
LUMPED = {"s5b_kuzay_open_lumped_h10cm": "s4b_open_h10cm_realizableKE",
          "s5b_kuzay_closed_lumped_h10cm": "s4b_closed_h10cm_realizableKE"}
LABEL = {"s5a_base": "baseline (full tiles)", "s5b_jet50": "tile strip 0.6 m (jets $\\times$2)",
         "s5b_jet33": "tile strip 0.4 m (jets $\\times$3)", "s5b_tiles_mid": "tiles at racks 2--4 only",
         "s5b_tiles_hot": "20\\% of the tiles in the hot aisles", "s5b_sst_base": "baseline, SST",
         "s5b_sst_phi0.9": "$\\phi=0.9$, SST", "s5b_sst_cac_phi0.9": "CAC, $\\phi=0.9$, SST",
         "s5a_phi0.9": "$\\phi=0.9$", "s5a_cac_phi0.9": "CAC, $\\phi=0.9$",
         "s5b_fail": "open room", "s5b_fail_cac": "cold-aisle containment"}
END_RACKS = ("A1", "A5", "B1", "B5")


def plain(s):
    """A label without LaTeX, for figure titles drawn by matplotlib."""
    return (s.replace("$\\times$", "x").replace("$\\phi=", "phi = ").replace("$", "").replace("\\%", "%")
            .replace("--", "-"))


def finished(p):
    return A5.finished(p)


# ---------------------------------------------------------------------------
# 1. Steady room cases
# ---------------------------------------------------------------------------
def band_rms(a, b):
    """RMS and largest difference between two sets of inlet bands {rack: [10 values]}."""
    d = np.concatenate([np.array(a[r]) - np.array(b[r]) for r in a])
    return float(np.sqrt(np.mean(d ** 2))), float(np.abs(d).max())


def profiles(res):
    """Mean inlet temperature in each of the ten 0.2 m bands: over all racks, and over the end racks."""
    b = res["inlet_bands"]
    allr = np.mean([b[r] for r in b], axis=0)
    ends = np.mean([b[r] for r in END_RACKS], axis=0)
    return allr.tolist(), ends.tolist()


# ---------------------------------------------------------------------------
# 2. Failure runs
# ---------------------------------------------------------------------------
def first_crossing(t, series, limit):
    """First time at which series passes limit (linear between frames), or None."""
    s = np.asarray(series)
    above = np.where(s > limit)[0]
    if len(above) == 0:
        return None
    k = above[0]
    if k == 0:
        return float(t[0])
    return float(t[k - 1] + (limit - s[k - 1]) * (t[k] - t[k - 1]) / (s[k] - s[k - 1]))


def analyse_failure(name):
    run = Run(RUNS / name)
    info = run.info
    racks = list(info["racks"])
    ser = {k: [] for k in ("inlet_max", "inlet_mean", "T_return", "m_tiles", "m_vents", "T_room")}
    rack_max = {r: [] for r in racks}
    where = []
    for i in range(len(run.times)):
        T, _ = run.cells(i)
        bands = run.inlet_bands(T)
        f = run.flows(i)
        b = np.concatenate([bands[r] for r in racks])
        ser["inlet_max"].append(float(b.max()))
        ser["inlet_mean"].append(float(b.mean()))
        ser["T_return"].append(f["T_return"])
        ser["m_tiles"].append(f["m_tiles"])
        ser["m_vents"].append(f["m_vents"])
        ser["T_room"].append(float(T.mean()))
        for r in racks:
            rack_max[r].append(float(bands[r].max()))
        k = int(np.argmax(b))
        where.append((racks[k // 10], k % 10))
    t = run.times
    # The state just BEFORE the failure: the last frame of the Stage 5a run it starts from
    before = None
    src = (info.get("started_from") or {}).get("run")
    if src and (S5A / "runs" / src / "frames").exists():
        b_run = Run(S5A / "runs" / src)
        T0, _ = b_run.cells(len(b_run.times) - 1)
        b0 = np.concatenate(list(b_run.inlet_bands(T0).values()))
        f0 = b_run.flows(len(b_run.times) - 1)
        before = {"run": src, "time_s": float(b_run.times[-1]), "inlet_max": float(b0.max()),
                  "inlet_mean": float(b0.mean()), "T_return": f0["T_return"], "m_tiles": f0["m_tiles"]}
    out = {"name": name, "before": before, "t": t.tolist(), "series": ser, "rack_max": rack_max,
           "phi": info["phi"], "started_from": info.get("started_from"), "frames": int(len(t))}
    for lim, key in ((T_REC, "27"), (T_ALLOW, "32")):
        tc = first_crossing(t, ser["inlet_max"], lim)
        out[f"t_first_{key}C_s"] = tc
        if tc is not None:
            k = int(np.searchsorted(t, tc))
            rk, bd = where[min(k, len(where) - 1)]
            out[f"first_{key}C_at"] = {"rack": rk, "band_m": [0.2 * bd, 0.2 * bd + 0.2]}
        out[f"t_mean_inlet_{key}C_s"] = first_crossing(t, ser["inlet_mean"], lim)
        out[f"racks_over_{key}C_at_end"] = [r for r in racks if rack_max[r][-1] > lim]
    last = t >= t[-1] - 10.0                    # the last 10 s
    out["end"] = {k: float(np.mean(np.array(v)[last])) for k, v in ser.items()}
    out["start"] = {k: float(v[0]) for k, v in ser.items()}
    st = run.stats
    out["cost"] = {"wall_s": float(st.get("wall_time_s", "nan")), "steps": int(st.get("time_steps", 0) or 0),
                   "status": st.get("status", "?"), "version": st.get("openfoam_version", "?")}
    # Ideal end state (well mixed): r = 1 - phi, inlets T_sup + rise (1 - phi) / phi, return T_sup + Q / (m c_p)
    q, m_t = info["q_total_W"], info["m_tiles_kg_s"]
    out["mixed_limits"] = {"inlet_C": info["supply_C"] + A5.RISE * (1 - info["phi"]) / info["phi"],
                           "return_C": info["supply_C"] + q / (m_t * A5.CP)}
    return run, out


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
Z_BANDS = np.arange(10) * 0.2 + 0.1


def fig_tiles(res, ref, path):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.6), sharey=True)
    cases = [("s5a_base", ref["s5a_base"], "k", "-"), ("s5b_jet50", res.get("s5b_jet50"), "#1f77b4", "-"),
             ("s5b_jet33", res.get("s5b_jet33"), "#17becf", "--"),
             ("s5b_tiles_mid", res.get("s5b_tiles_mid"), "#d62728", "-"),
             ("s5b_tiles_hot", res.get("s5b_tiles_hot"), "#ff7f0e", "-."),
             ("s5a_phi0.9", ref.get("s5a_phi0.9"), "0.5", ":")]
    for n, r, col, ls in cases:
        if r is None:
            continue
        allr, ends = profiles(r)
        lab = plain(LABEL.get(n, n)) + (" (Stage 5a)" if n.startswith("s5a") else "")
        axes[0].plot(allr, Z_BANDS, color=col, ls=ls, marker="o", ms=3, label=lab)
        axes[1].plot(ends, Z_BANDS, color=col, ls=ls, marker="o", ms=3, label=lab)
    for ax, title in zip(axes, ("mean over all 10 racks", "mean over the 4 end racks")):
        ax.axvline(T_REC, color="r", lw=0.8, ls=":")
        ax.set_xlabel("rack inlet temperature ($^\\circ$C)")
        ax.set_title(title, fontsize=9)
    axes[0].set_ylabel("height of the inlet band (m)")
    axes[1].legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def fig_sst(res, ref, path):
    fig, ax = plt.subplots(figsize=(5.2, 4.8))
    for (n, r_name), col in zip(SST.items(), ("k", "#d62728", "#1f77b4")):
        if n not in res or r_name not in ref:
            continue
        a = np.concatenate([ref[r_name]["inlet_bands"][r] for r in res[n]["inlet_bands"]])
        b = np.concatenate([res[n]["inlet_bands"][r] for r in res[n]["inlet_bands"]])
        ax.plot(a, b, "o", ms=3, color=col, alpha=0.7, label=plain(LABEL[r_name] if r_name != "s5a_base" else "baseline"))
    ax.plot([18, 32], [18, 32], "k-", lw=0.6)
    ax.set_xlabel("inlet band, realizable $k$-$\\varepsilon$ ($^\\circ$C)")
    ax.set_ylabel("inlet band, $k$-$\\omega$ SST ($^\\circ$C)")
    ax.set_aspect("equal")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def fig_failure(fails, path):
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.0))
    for (n, f), col in zip(fails.items(), ("#d62728", "#1f77b4")):
        t = np.array(f["t"])
        s = f["series"]
        lab = plain(LABEL[n])
        axes[0].plot(t, s["inlet_max"], color=col, label=lab + ": hottest band")
        axes[0].plot(t, s["inlet_mean"], color=col, ls="--", label=lab + ": mean band")
        axes[1].plot(t, s["T_return"], color=col, label=lab)
        axes[2].plot(t, s["m_tiles"], color=col, label=lab + ": tiles")
        axes[2].plot(t, s["m_vents"], color=col, ls="--", label=lab + ": return grille")
    f0 = next(iter(fails.values()))
    for lim, txt in ((T_REC, "27 C recommended"), (T_ALLOW, "32 C allowable (A1)")):
        axes[0].axhline(lim, color="k", lw=0.7, ls=":")
        axes[0].text(2, lim + 0.2, txt, fontsize=7)
    axes[1].axhline(f0["mixed_limits"]["return_C"], color="k", lw=0.7, ls=":")
    axes[1].text(2, f0["mixed_limits"]["return_C"] - 1.2, "steady end value, $T_{sup}+Q/(\\dot m c_p)$", fontsize=7)
    axes[0].set_ylabel("rack inlet temperature ($^\\circ$C)")
    axes[1].set_ylabel("return temperature ($^\\circ$C)")
    axes[2].set_ylabel("mass flow (kg/s)")
    for ax in axes:
        ax.set_xlabel("time after the failure (s)")
        ax.legend(fontsize=6.5)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def fig_lumped(kres, ref4b, meas, path):
    fig, axes = plt.subplots(1, 2, figsize=(10, 5.0), sharey=True)
    slots = [str(u) for u in K4.GEOM["sensors"]["slots_U"]]
    for ax, design in zip(axes, ("open", "closed")):
        d = meas["designs"][design]
        z = np.array([d["sensors"][s]["z_model_m"] for s in slots]) - K4.PLATFORM
        ax.plot([d["sensors"][s]["mean_C"] for s in slots], z, "ko", ms=5, label="measured")
        for n, ref in LUMPED.items():
            if design not in n:
                continue
            if ref in ref4b:
                ax.plot(ref4b[ref]["profile_C"], z, color="#ff9896", ls="--", marker="s", ms=4,
                        label="model, one patch pair per server (Stage 4b, 10 cm)")
            if n in kres:
                ax.plot(kres[n]["profile_C"], z, color="#2ca02c", ls="-", marker="^", ms=4,
                        label="model, lumped racks (10 cm)")
        ax.axvline(d["cooler"]["return_C"], color="k", ls=":", lw=1)
        ax.set_title(d["label"], fontsize=9)
        ax.set_xlabel("exhaust temperature behind rack 3 ($^\\circ$C)")
    axes[0].set_ylabel("height above the rack floor (m)")
    axes[0].legend(fontsize=7, loc="lower right")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------
def f2(v, d=2):
    return "--" if v is None else f"{v:.{d}f}"


def write_tables(res, ref, fails, kcomp, ref4b_comp):
    TAB.mkdir(parents=True, exist_ok=True)
    rows = []
    order = [("s5a_base", ref), *[(n, res) for n in TILES], ("s5a_phi0.9", ref),
             *[(n, res) for n in SST]]
    for n, src in order:
        if n not in src:
            continue
        r = src[n]
        m, t = r["metrics"], r["tracer"] or {}
        lab = LABEL.get(n, n) + (" (5a)" if n.startswith("s5a") else "")
        rows.append(f"    {lab} & {m['RTI']:.1f} & {m['RCI_HI']:.1f} & {m['inlet_max_C']:.2f} ({m['inlet_max_rack']}) & "
                    f"{m['inlet_mean_C']:.2f} & {f2(t.get('recirc_tracer_mean'), 3)} & {f2(t.get('bypass_tracer'), 3)} \\\\")
    (TAB / "tab_s5b_metrics.tex").write_text(
        "\\begin{tabular}{lrrlrrr}\n  \\toprule\n"
        "  Case & RTI (\\%) & RCI$_{\\text{HI}}$ (\\%) & max $T_{in}$ ($^\\circ$C) & mean $T_{in}$ ($^\\circ$C) & "
        "$\\bar r$ & $b$ \\\\\n  \\midrule\n" + "\n".join(rows) + "\n  \\bottomrule\n\\end{tabular}\n")
    rows = []
    for n, f in fails.items():
        a27, a32 = f.get("first_27C_at"), f.get("first_32C_at")
        b0 = (f["before"] or {}).get("inlet_max")
        rows.append(f"    {LABEL[n]} & {f2(b0)} & {f2(f['t_first_27C_s'], 0)}"
                    f"{' (' + a27['rack'] + ')' if a27 else ''} & {f2(f['t_first_32C_s'], 0)}"
                    f"{' (' + a32['rack'] + ')' if a32 else ''} & {f2(f['t_mean_inlet_27C_s'], 0)} & "
                    f"{f['end']['inlet_max']:.1f} & {f['end']['inlet_mean']:.1f} & {f['end']['T_return']:.1f} & "
                    f"{len(f['racks_over_27C_at_end'])} \\\\")
    (TAB / "tab_s5b_failure.tex").write_text(
        "\\begin{tabular}{lrrrrrrrr}\n  \\toprule\n"
        "  & \\multicolumn{1}{c}{hottest band} & \\multicolumn{3}{c}{time to pass (s)} & "
        "\\multicolumn{3}{c}{at 290--300 s ($^\\circ$C)} & racks \\\\\n"
        "  Case & before ($^\\circ$C) & any band 27~$^\\circ$C & any band 32~$^\\circ$C & mean band 27~$^\\circ$C & "
        "hottest & mean & return & $>27$~$^\\circ$C \\\\\n  \\midrule\n" + "\n".join(rows) +
        "\n  \\bottomrule\n\\end{tabular}\n")
    rows = []
    for n, r in LUMPED.items():
        for name, c, lab in ((r, ref4b_comp.get(r), "per server"), (n, kcomp.get(n), "lumped racks")):
            if c is None:
                continue
            design = "door open" if "open" in name else "door closed"
            rows.append(f"    {design}, {lab} & {c['bias_K']:+.2f} & {c['rmse_K']:.2f} & {c['shape_rmse_K']:.2f} & "
                        f"{c['max_abs_K']:.1f} (U{c['max_at_U']}) & {c['return_error_K']:+.2f} \\\\")
    (TAB / "tab_s5b_lumped.tex").write_text(
        "\\begin{tabular}{lrrrrr}\n  \\toprule\n"
        "  Model (10 cm) & bias (K) & RMS (K) & shape RMS (K) & largest (K) & return error (K) \\\\\n"
        "  \\midrule\n" + "\n".join(rows) + "\n  \\bottomrule\n\\end{tabular}\n")


# ---------------------------------------------------------------------------
def main():
    OUT.mkdir(parents=True, exist_ok=True)
    s5a_file = S5A / "design_summary.json"
    if not s5a_file.exists():
        sys.exit("Run Stage 5a first (results/stage5a/design_summary.json is missing).")
    ref = json.loads(s5a_file.read_text())["runs"]
    res, runs = {}, {}
    # ---- 1. steady room cases ------------------------------------------------------
    for n in TILES + list(SST):
        if not ((RUNS / n).exists() and finished(RUNS / n)):
            continue
        run, Tm, Um, r = A5.analyse_run(n)
        res[n], runs[n] = r, (run, Tm, Um)
        m, c, t = r["metrics"], r["checks"], r["tracer"]
        print(f"{n:20s} RTI {m['RTI']:6.1f} %  RCI_HI {m['RCI_HI']:5.1f} %  max inlet {m['inlet_max_C']:5.2f} C "
              f"({m['inlet_max_rack']})  mean {m['inlet_mean_C']:5.2f} C  "
              f"r {t['recirc_tracer_mean'] if t else float('nan'):.3f}  b {t['bypass_tracer'] if t else float('nan'):.3f}  "
              f"energy {c['energy_balance_pct']:+.2f} %")
    compare = {}
    for n in TILES:
        if n in res:
            rms, mx = band_rms(res[n]["inlet_bands"], ref["s5a_base"]["inlet_bands"])
            allr, ends = profiles(res[n])
            b_all, b_ends = profiles(ref["s5a_base"])
            compare[n] = {"vs": "s5a_base", "rms_K": rms, "max_K": mx,
                          "bottom_band_change_K": allr[0] - b_all[0], "top_band_change_K": allr[-1] - b_all[-1],
                          "end_racks_top_change_K": ends[-1] - b_ends[-1]}
    for n, r_name in SST.items():
        if n in res and r_name in ref:
            rms, mx = band_rms(res[n]["inlet_bands"], ref[r_name]["inlet_bands"])
            tr_a, tr_b = res[n]["tracer"] or {}, ref[r_name]["tracer"] or {}
            compare[n] = {"vs": r_name, "rms_K": rms, "max_K": mx,
                          "inlet_max_change_K": res[n]["metrics"]["inlet_max_C"] - ref[r_name]["metrics"]["inlet_max_C"],
                          "recirc_change": (tr_a.get("recirc_tracer_mean", np.nan) - tr_b.get("recirc_tracer_mean", np.nan)),
                          "bypass_change": (tr_a.get("bypass_tracer", np.nan) - tr_b.get("bypass_tracer", np.nan))}
    for n, c in compare.items():
        print(f"  {n:20s} vs {c['vs']:16s}: bands differ by {c['rms_K']:.2f} K RMS, {c['max_K']:.2f} K at most")

    # ---- 2. failure runs --------------------------------------------------------------
    fails, fail_runs = {}, {}
    for n in FAIL:
        if (RUNS / n).exists() and finished(RUNS / n):
            run, f = analyse_failure(n)
            fails[n], fail_runs[n] = f, run
            print(f"{n:20s} hottest band {(f['before'] or {}).get('inlet_max', float('nan')):.2f} C before -> {f['end']['inlet_max']:.2f} C at the end; "
                  f"first band > 27 C at {f2(f['t_first_27C_s'], 1)} s, > 32 C at {f2(f['t_first_32C_s'], 1)} s; "
                  f"return {f['end']['T_return']:.1f} C (steady end value {f['mixed_limits']['return_C']:.1f} C)")

    # ---- 3. lumped racks in the measured room --------------------------------------
    meas_file = PROJECT_DIR / "results" / "stage4b" / "measurements.json"
    k4_file = PROJECT_DIR / "results" / "stage4b" / "kuzay_summary.json"
    kres, kcomp, ref4b, ref4b_comp = {}, {}, {}, {}
    if meas_file.exists() and k4_file.exists():
        meas = json.loads(meas_file.read_text())
        k4 = json.loads(k4_file.read_text())
        ref4b, ref4b_comp = k4["runs"], k4["comparison"]
        for n in LUMPED:
            if (RUNS / n).exists() and finished(RUNS / n):
                _, _, _, _, r = K4.analyse_run(n)
                kres[n], kcomp[n] = r, K4.compare(r, meas)
                c, c0 = kcomp[n], ref4b_comp.get(LUMPED[n], {})
                print(f"{n:32s} bias {c['bias_K']:+5.2f} K  RMS {c['rmse_K']:4.2f} K  shape {c['shape_rmse_K']:4.2f} K"
                      f"   (per server: bias {c0.get('bias_K', np.nan):+5.2f}, RMS {c0.get('rmse_K', np.nan):4.2f}, "
                      f"shape {c0.get('shape_rmse_K', np.nan):4.2f})")
    else:
        meas = None
        print("  (measured room skipped: run Stage 4b first)")

    # ---- Figures and tables ------------------------------------------------------------
    FIG.mkdir(parents=True, exist_ok=True)
    if any(n in res for n in TILES):
        fig_tiles(res, ref, OUT / "fig_s5b_tiles.png")
        base_run = Run(S5A / "runs" / "s5a_base")
        npz = np.load(S5A / "s5a_base_mean.npz")
        sec = {"s5a_base": (base_run, npz["T"].astype(float), npz["U"].astype(float)), **runs}
        A5.fig_sections(sec, ["s5a_base", "s5b_jet33"], OUT / "fig_s5b_jets.png")
    if any(n in res for n in SST):
        fig_sst(res, ref, OUT / "fig_s5b_sst.png")
    if fails:
        fig_failure(fails, OUT / "fig_s5b_failure.png")
    if kres and meas:
        fig_lumped(kres, ref4b, meas, OUT / "fig_s5b_lumped.png")
    for f in OUT.glob("fig_s5b_*.png"):
        shutil.copy(f, FIG / f.name)
    write_tables(res, ref, fails, kcomp, ref4b_comp)
    summary = {"runs": {k: {kk: vv for kk, vv in v.items() if kk != "series"} for k, v in res.items()},
               "series": {k: v["series"] for k, v in res.items()}, "compare": compare,
               "failure": fails, "lumped": {"runs": kres, "comparison": kcomp,
                                             "per_server_comparison": {LUMPED[n]: ref4b_comp.get(LUMPED[n]) for n in kres}}}
    (OUT / "stage5b_summary.json").write_text(json.dumps(summary, indent=1, default=float))
    print(f"Saved {OUT / 'stage5b_summary.json'}")


if __name__ == "__main__":
    main()
