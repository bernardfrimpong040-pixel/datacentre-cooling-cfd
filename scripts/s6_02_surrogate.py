"""
s6_02_surrogate.py  --  Stage 6, step 2: the fast model ("surrogate") of the rack
inlet temperatures, and how well it reproduces the CFD.

THE MODEL. For one airflow pattern (one CFD case), s6_01_influence.py gave the
tables C (exhaust of rack j in inlet band b), F (exhaust of rack j in the air
entering rack i) and v (exhaust of rack j at the return grilles). Write
theta = T - T_sup for every temperature above the supply. Rack i heats its
air by its rise dT_i = Q_i / (m_i c_p), so

    theta_out,i = theta_in,i + dT_i,      theta_in = F theta_out
    =>  (I - F) theta_out = dT            (10 equations, one per rack)

and then  theta_band = C theta_out,  theta_return = v . theta_out.
Solving it takes microseconds, so it can be run millions of times.

Between airflow patterns. The open-room cases at phi = 0.8, 0.9, 1.0, 1.1
(baseline) and 1.3 give five sets of tables; for any phi in 0.8-1.3 the
tables are interpolated linearly between the two nearest cases.

WHAT IS TESTED HERE
  1. reproduction: each case's own tables, with its own CFD rises, give back
     its CFD inlet bands (they differ only by the closure error of the Stage 5a
     tracer: the averaged flow instead of the time-dependent one);
  2. energy: m_tiles * theta_return equals the sum of m_i dT_i (exact algebra);
  3. leave-one-out: phi = 0.9, 1.0 and 1.1 predicted from their two
     neighbours WITHOUT using their own CFD, against their CFD;
  4. the hot rack: rack A3 at 15 kW predicted with the BASELINE tables,
     keeping its airflow (so its rise is 36 K), against the CFD case
     s5a_hotrack, which tripled A3's airflow instead. The baseline tables
     cannot know that the airflow pattern changes; this test measures how much
     that matters.

Output: results/stage6/surrogate_summary.json, paper/figures/fig_s6_surrogate.png,
paper/tables/tab_s6_validation.tex. Run time: a few seconds.
"""

import json
import sys
import time
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT_DIR = Path(__file__).resolve().parent.parent
INF = PROJECT_DIR / "results" / "stage6" / "influence"
OUT = PROJECT_DIR / "results" / "stage6"
FIG = PROJECT_DIR / "paper" / "figures"
TAB = PROJECT_DIR / "paper" / "tables"
CP = json.loads((PROJECT_DIR / "config" / "room_baseline.json").read_text())["air"]["cp"]
OPEN = {0.8: "s5a_phi0.8", 0.9: "s5a_phi0.9", 1.0: "s5a_phi1.0", 1.1: "s5a_base", 1.3: "s5a_phi1.3"}


def load(name):
    """The influence tables of one case (None if it has not been computed)."""
    f = INF / f"{name}.npz"
    if not f.exists():
        return None
    d = dict(np.load(f))
    d.update(json.loads((INF / f"{name}.json").read_text()))
    return d


def solve(C, F, v, rise):
    """The fast model. rise: (..., 10) rack temperature rises. Returns theta_out (..., 10),
    theta_bands (..., 10 racks, 10 bands) and theta_return (...), all relative to the supply."""
    n = F.shape[-1]
    A = np.eye(n) - F                                   # (I - F) theta_out = rise
    th_out = np.linalg.solve(A, rise[..., None])[..., 0]
    th_bands = np.einsum("...ibj,...j->...ib", C, th_out)
    th_ret = np.einsum("...j,...j->...", v, th_out)
    return th_out, th_bands, th_ret


class OpenRoom:
    """Tables of the open room, interpolated linearly in the airflow ratio phi (0.8-1.3)."""

    def __init__(self, exclude=()):
        self.phis, self.C, self.F, self.v = [], [], [], []
        for p, name in sorted(OPEN.items()):
            d = load(name)
            if d is None or name in exclude:
                continue
            self.phis.append(p)
            self.C.append(d["C"])
            self.F.append(d["F"])
            self.v.append(d["v"])
            self.m_rack = d["m_rack"]
        self.phis = np.array(self.phis)
        self.C, self.F, self.v = np.array(self.C), np.array(self.F), np.array(self.v)

    def tables(self, phi):
        """C, F, v at the airflow ratios phi (array), by linear interpolation between neighbours."""
        phi = np.atleast_1d(np.asarray(phi, float))
        if phi.min() < self.phis[0] - 1e-9 or phi.max() > self.phis[-1] + 1e-9:
            raise ValueError(f"phi outside the range of the CFD cases ({self.phis[0]}-{self.phis[-1]})")
        k = np.clip(np.searchsorted(self.phis, phi, side="right") - 1, 0, len(self.phis) - 2)
        w = (phi - self.phis[k]) / (self.phis[k + 1] - self.phis[k])
        mix = lambda X: X[k] * (1 - w)[(...,) + (None,) * (X.ndim - 1)] + X[k + 1] * w[(...,) + (None,) * (X.ndim - 1)]
        return mix(self.C), mix(self.F), mix(self.v)


def errors(pred, cfd):
    d = (pred - cfd).ravel()
    return {"rms_K": float(np.sqrt(np.mean(d ** 2))), "max_abs_K": float(np.abs(d).max()),
            "hottest_pred_C": float(pred.max()), "hottest_cfd_C": float(cfd.max()),
            "hottest_error_K": float(pred.max() - cfd.max()), "mean_error_K": float(d.mean())}


def main():
    names = sorted(p.stem for p in INF.glob("*.npz"))
    if not names:
        sys.exit("Run python scripts/s6_01_influence.py first.")
    res = {"reproduction": {}, "energy": {}, "leave_one_out": {}, "hot_rack": {}}
    # ---- 1-2. every case reproduces itself; energy identity ---------------------------
    for n in names:
        d = load(n)
        th_out, th_b, th_ret = solve(d["C"], d["F"], d["v"], d["rise"])
        e = errors(d["supply_C"] + th_b, d["bands_cfd"])
        e["T_out_error_K"] = float(np.abs(d["supply_C"] + th_out - d["T_out"]).max())
        res["reproduction"][n] = e
        heat = float(np.sum(d["m_rack"] * d["rise"]))            # sum m_i dT_i  (kg K/s)
        res["energy"][n] = {"m_tiles_theta_return": float(d["m_tiles_kg_s"] * th_ret), "sum_m_rise": heat,
                            "rel_error": float(d["m_tiles_kg_s"] * th_ret / heat - 1)}
    # ---- 3. leave one out along phi ------------------------------------------------------
    room = OpenRoom()
    t0 = time.perf_counter()
    for _ in range(1000):
        C, F, v = room.tables(1.05)
        solve(C[0], F[0], v[0], np.full(10, 12.0))
    us_per_eval = (time.perf_counter() - t0) / 1000 * 1e6
    for p in (0.9, 1.0, 1.1):
        name = OPEN[p]
        d = load(name)
        if d is None:
            continue
        loo = OpenRoom(exclude=(name,))
        C, F, v = loo.tables(p)
        _, th_b, _ = solve(C[0], F[0], v[0], d["rise"])
        e = errors(d["supply_C"] + th_b, d["bands_cfd"])
        _, th_own, _ = solve(d["C"], d["F"], d["v"], d["rise"])
        e["vs_own_tables_rms_K"] = float(np.sqrt(np.mean((th_b - th_own) ** 2)))   # interpolation error alone
        k = np.searchsorted(loo.phis, p)
        e["neighbours"] = [float(loo.phis[k - 1]), float(loo.phis[k])]     # the two nodes it is interpolated from
        res["leave_one_out"][name] = e
    # ---- 4. the hot rack -------------------------------------------------------------------
    b, h = load("s5a_base"), load("s5a_hotrack")
    if b is not None and h is not None:
        names_r = b["racks"]
        a3 = names_r.index("A3")
        rise_a = b["rise"].copy()
        rise_a[a3] = 3 * b["rise"][a3]                       # 15 kW at the baseline airflow: three times the rise
        _, th_a, _ = solve(b["C"], b["F"], b["v"], rise_a)
        res["hot_rack"] = {
            "same_airflow_rise_36K": errors(b["supply_C"] + th_a, h["bands_cfd"]),
            "own_tables": res["reproduction"].get("s5a_hotrack"),
            "baseline_cfd_vs_hotrack_cfd": errors(b["bands_cfd"], h["bands_cfd"])}
    res["us_per_evaluation"] = us_per_eval
    res["phi_nodes"] = [float(x) for x in room.phis]
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "surrogate_summary.json").write_text(json.dumps(res, indent=1))

    # ---- print, table, figure --------------------------------------------------------------
    rep = res["reproduction"]
    print("Reproduction of each case by its own tables (RMS / hottest band error, K):")
    for n, e in rep.items():
        print(f"  {n:20s} {e['rms_K']:.2f} / {e['hottest_error_K']:+.2f}   energy identity {res['energy'][n]['rel_error']:+.1e}")
    print("Leave one out along phi:")
    for n, e in res["leave_one_out"].items():
        print(f"  {n:12s} RMS {e['rms_K']:.2f} K, hottest {e['hottest_pred_C']:.2f} vs CFD {e['hottest_cfd_C']:.2f} C, "
              f"interpolation alone {e['vs_own_tables_rms_K']:.2f} K")
    for k, e in res["hot_rack"].items():
        if e:
            print(f"  hot rack, {k:32s} RMS {e['rms_K']:.2f} K, hottest {e['hottest_pred_C']:.2f} vs {e['hottest_cfd_C']:.2f} C")
    print(f"One evaluation of the fast model: {us_per_eval:.0f} microseconds")

    label = {"s5a_phi0.9": "$\\phi=0.9$", "s5a_phi1.0": "$\\phi=1.0$", "s5a_base": "$\\phi=1.1$ (baseline)"}
    rows = []
    for n, e in res["leave_one_out"].items():
        rows.append(f"    leave one out, {label[n]} & {e['rms_K']:.2f} & {e['max_abs_K']:.2f} & {e['hottest_pred_C']:.2f} & "
                    f"{e['hottest_cfd_C']:.2f} \\\\")
    hr = res["hot_rack"]
    if hr:
        for k, lab in (("same_airflow_rise_36K", "hot rack from the baseline tables"),
                       ("own_tables", "hot rack from its own tables"),
                       ("baseline_cfd_vs_hotrack_cfd", "baseline CFD taken as the answer")):
            e = hr[k]
            rows.append(f"    {lab} & {e['rms_K']:.2f} & {e['max_abs_K']:.2f} & {e['hottest_pred_C']:.2f} & "
                        f"{e['hottest_cfd_C']:.2f} \\\\")
    rr = [e["rms_K"] for e in rep.values()]
    rows.insert(0, f"    reproduction, all {len(rep)} cases & {min(rr):.2f}--{max(rr):.2f} & "
                   f"{max(e['max_abs_K'] for e in rep.values()):.2f} & & \\\\")
    TAB.mkdir(parents=True, exist_ok=True)
    (TAB / "tab_s6_validation.tex").write_text(
        "\\begin{tabular}{lrrrr}\n  \\toprule\n"
        "  Test & RMS (K) & largest (K) & hottest, model ($^\\circ$C) & hottest, CFD ($^\\circ$C) \\\\\n  \\midrule\n"
        + "\n".join(rows) + "\n  \\bottomrule\n\\end{tabular}\n")

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.6))
    ax = axes[0]
    for (n, e), col in zip(res["leave_one_out"].items(), ("#d62728", "#ff7f0e", "#1f77b4")):
        d = load(n)
        C, F, v = OpenRoom(exclude=(n,)).tables(d["phi"])
        _, th_b, _ = solve(C[0], F[0], v[0], d["rise"])
        ax.plot(d["bands_cfd"].ravel(), d["supply_C"] + th_b.ravel(), "o", ms=3, color=col,
                label=f"phi = {d['phi']:.1f}, left out")
    lim = [17.5, 32]
    ax.plot(lim, lim, "k-", lw=0.7)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("inlet band, CFD ($^\\circ$C)")
    ax.set_ylabel("inlet band, fast model ($^\\circ$C)")
    ax.set_title("(a) airflow ratio left out, predicted from its neighbours", fontsize=9)
    ax.legend(fontsize=8)
    ax = axes[1]
    if hr:
        z = np.arange(10) * 0.2 + 0.1
        b, h = load("s5a_base"), load("s5a_hotrack")
        a3 = b["racks"].index("A3")
        for i, r in enumerate(b["racks"]):
            if r not in ("A1", "A3"):
                continue
            ax.plot(h["bands_cfd"][i], z, "k-o", ms=3, label=f"{r}: CFD (s5a_hotrack)")
            rise_a = b["rise"].copy()
            rise_a[a3] *= 3
            _, th_a, _ = solve(b["C"], b["F"], b["v"], rise_a)
            ax.plot(b["supply_C"] + th_a[i], z, "--", color="#d62728", label=f"{r}: fast model, baseline tables")
            ax.plot(b["bands_cfd"][i], z, "-", color="0.6", lw=0.8, label=f"{r}: baseline CFD")
    ax.set_xlabel("inlet temperature ($^\\circ$C)")
    ax.set_ylabel("height of the inlet band (m)")
    ax.set_title("(b) one 15 kW rack (A3) from the baseline tables", fontsize=9)
    ax.legend(fontsize=6.5)
    fig.tight_layout()
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / "fig_s6_surrogate.png", dpi=200)
    fig.savefig(FIG / "fig_s6_surrogate.png", dpi=200)
    plt.close(fig)
    print(f"Saved {OUT / 'surrogate_summary.json'}")


if __name__ == "__main__":
    main()
