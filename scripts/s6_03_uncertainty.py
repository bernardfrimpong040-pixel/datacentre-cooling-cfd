"""
s6_03_uncertainty.py  --  Stage 6, step 3: sensitivity and uncertainty analysis
with the fast model of s6_02_surrogate.py.

Because one evaluation of the fast model takes microseconds, the hottest rack
inlet can be computed for hundreds of thousands of combinations of uncertain
inputs. We ask two questions.

1. SENSITIVITY: which uncertain input matters most for the hottest inlet?
   Inputs (open room, all independent and uniform):
     phi       the airflow ratio, 0.9-1.1 (around 1.0, where the room is close
               to the 27 C limit)
     T_sup     the supply temperature, 17-19 C
     P_A1..B5  each rack's power, 0.8-1.2 x 5 kW, with its airflow unchanged
               (so its rise is 12 K x the factor)
   Measure: Sobol' indices. The first-order index S_i is the share of the
   variance of the output that input i causes on its own; the total index
   ST_i adds every interaction with the other inputs. Estimated with the
   Saltelli et al. (2010) design: two random matrices A and B (N rows), and
   for each input i a matrix AB_i = A with column i taken from B; then
       S_i  = mean( f(B) (f(AB_i) - f(A)) ) / Var(Y)        (Saltelli 2010)
       ST_i = mean( (f(A) - f(AB_i))^2 ) / (2 Var(Y))        (Jansen 1999; recommended by Saltelli et al. 2010)
   The same code is first checked on the Ishigami function, whose indices
   are known exactly (check C5).

2. UNCERTAINTY: how likely is the hottest inlet to pass 27 C when the room is
   run at a nominal airflow ratio phi0 but the actual ratio is anywhere within
   +-0.05 of it, the supply temperature within 17-19 C and the rack powers
   within +-20 %? Answered for phi0 = 0.85 ... 1.25, without and with the
   error of the model itself (a normal error added to the hottest inlet, whose
   standard deviation combines the leave-one-out error of the fast model, the
   difference between the two turbulence models, and the difference between
   the two computers).

Output: results/stage6/uq_summary.json, paper/figures/fig_s6_uq.png,
paper/tables/tab_s6_sobol.tex. Run time: about 30 seconds.
"""

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT_DIR = Path(__file__).resolve().parent.parent
spec = importlib.util.spec_from_file_location("s6_02", PROJECT_DIR / "scripts" / "s6_02_surrogate.py")
sg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sg)
OUT = PROJECT_DIR / "results" / "stage6"
FIG = PROJECT_DIR / "paper" / "figures"
TAB = PROJECT_DIR / "paper" / "tables"
SEED = 20261101
LIMIT = 27.0
SD_SHOWN = (0.5, 1.0, 2.0)          # other model-error standard deviations shown for comparison (K)


# ---------------------------------------------------------------------------
# Sobol' indices (any model f: (N, d) array of inputs in [0, 1] -> (N,) outputs)
# ---------------------------------------------------------------------------
def sobol(f, d, n, rng, groups=None, n_boot=200):
    """First-order and total Sobol' indices of f for d inputs uniform on [0, 1]^d.
    groups: optional {name: [columns]} for indices of groups of inputs.
    Returns {name: {"S": .., "ST": .., "S_ci": (lo, hi), "ST_ci": (lo, hi)}}."""
    A, B = rng.random((n, d)), rng.random((n, d))
    fA, fB = f(A), f(B)
    # Subtract the mean first: the indices do not change, but the first-order estimate, which multiplies
    # f(B) by a difference, is much less noisy when f is centred (the hottest inlet is about 25 C, its
    # spread only about 2 K)
    mean = np.mean(np.concatenate([fA, fB]))
    fA, fB = fA - mean, fB - mean
    var = np.var(np.concatenate([fA, fB]), ddof=1)
    sets = {f"x{i}": [i] for i in range(d)}
    sets.update(groups or {})
    out = {}
    for name, cols in sets.items():
        AB = A.copy()
        AB[:, cols] = B[:, cols]
        fAB = f(AB) - mean
        s_i = fB * (fAB - fA)                      # Saltelli et al. (2010), first order
        st_i = (fA - fAB) ** 2                     # Jansen (1999), total
        S, ST = s_i.mean() / var, 0.5 * st_i.mean() / var
        bs, bt = [], []
        for _ in range(n_boot):                    # bootstrap over the N rows for 95 % intervals
            k = rng.integers(0, n, n)
            v = np.var(np.concatenate([fA[k], fB[k]]), ddof=1)
            bs.append(s_i[k].mean() / v)
            bt.append(0.5 * st_i[k].mean() / v)
        out[name] = {"S": float(S), "ST": float(ST), "S_ci": [float(x) for x in np.percentile(bs, [2.5, 97.5])],
                     "ST_ci": [float(x) for x in np.percentile(bt, [2.5, 97.5])]}
    out["_var"] = float(var)
    out["_mean"] = float(mean)
    return out


def ishigami(u, a=7.0, b=0.1):
    """The Ishigami (Ishigami and Homma 1990) test function, inputs mapped from [0,1] to [-pi, pi]."""
    x = -np.pi + 2 * np.pi * u
    return np.sin(x[:, 0]) + a * np.sin(x[:, 1]) ** 2 + b * x[:, 2] ** 4 * np.sin(x[:, 0])


def ishigami_exact(a=7.0, b=0.1):
    """Its exact Sobol' indices (from the variance decomposition of the function)."""
    v1 = 0.5 * (1 + b * np.pi ** 4 / 5) ** 2
    v2 = a ** 2 / 8
    v13 = b ** 2 * np.pi ** 8 * (1 / 18 - 1 / 50)
    v = v1 + v2 + v13
    return {"S": [v1 / v, v2 / v, 0.0], "ST": [(v1 + v13) / v, v2 / v, v13 / v]}


# ---------------------------------------------------------------------------
# The room as a function of uncertain inputs
# ---------------------------------------------------------------------------
class RoomModel:
    def __init__(self, phi_lo, phi_hi):
        self.room = sg.OpenRoom()
        self.phi_lo, self.phi_hi = phi_lo, phi_hi
        base = sg.load("s5a_base")
        self.rise0 = float(np.mean(base["rise"]))          # 12 K: every CFD case heats each rack's air by 12 K

    def __call__(self, u, out="max"):
        """u: (N, 12) in [0,1]: phi, T_sup, then the ten rack power factors."""
        phi = self.phi_lo + (self.phi_hi - self.phi_lo) * u[:, 0]
        t_sup = 17.0 + 2.0 * u[:, 1]
        rise = self.rise0 * (0.8 + 0.4 * u[:, 2:12])
        C, F, v = self.room.tables(phi)
        _, th_b, _ = sg.solve(C, F, v, rise)
        y = t_sup[:, None] + th_b.reshape(len(u), -1)
        return y.max(axis=1) if out == "max" else y.mean(axis=1)


def model_error_sd():
    """Standard deviation of the error of the hottest inlet that the fast model's inputs cannot vary,
    from three comparisons, all for the OPEN room (the room this analysis is about):
    (a) the leave-one-out error of the fast model, (b) the turbulence model (SST minus realizable
    k-epsilon, Stage 5b, the two open-room cases), (c) the two computers (Section 10.4, open-room cases).
    Combined as if independent (root of the sum of squares). This is a rough estimate, which is why
    the figure also shows other values. Stops if a part is missing, so that the result never
    silently depends on which earlier stages happen to have been run."""
    parts = {}
    s = json.loads((OUT / "surrogate_summary.json").read_text())
    e = [v["hottest_error_K"] for v in s["leave_one_out"].values()]
    parts["fast model, leave one out"] = float(np.sqrt(np.mean(np.square(e))))
    f5b = PROJECT_DIR / "results" / "stage5b" / "stage5b_summary.json"
    fm = PROJECT_DIR / "results" / "machine_comparison.json"
    if not f5b.exists() or not fm.exists():
        sys.exit("Run Stage 5b (s5b_03_analyse.py) and scripts/s5b_05_compare_machines.py first: the model "
                 "error uses both.")
    c = json.loads(f5b.read_text())["compare"]
    d = [c[n]["inlet_max_change_K"] for n in ("s5b_sst_base", "s5b_sst_phi0.9")]
    parts["turbulence model (SST - realizable)"] = float(np.sqrt(np.mean(np.square(d))))
    m = json.loads(fm.read_text())["stage5a"]
    open_room = ("s5a_base", "s5a_phi0.8", "s5a_phi0.9", "s5a_phi1.0", "s5a_phi1.3")
    d = [m[n]["inlet_max"][1] - m[n]["inlet_max"][0] for n in open_room if n in m]
    parts["two computers"] = float(np.sqrt(np.mean(np.square(d))))
    return parts, float(np.sqrt(sum(v ** 2 for v in parts.values())))


def main():
    if not (OUT / "surrogate_summary.json").exists():
        sys.exit("Run python scripts/s6_02_surrogate.py first.")
    rng = np.random.default_rng(SEED)
    res = {}
    # ---- the estimator on a function with known answers -----------------------------------
    ish = sobol(ishigami, 3, 2 ** 15, rng, n_boot=100)
    exact = ishigami_exact()
    res["ishigami"] = {"estimated": {k: {"S": ish[f"x{k}"]["S"], "ST": ish[f"x{k}"]["ST"]} for k in range(3)},
                       "exact": exact,
                       "max_abs_error": float(max(max(abs(ish[f"x{k}"]["S"] - exact["S"][k]),
                                                       abs(ish[f"x{k}"]["ST"] - exact["ST"][k])) for k in range(3)))}
    print(f"Ishigami check: largest error of an index {res['ishigami']['max_abs_error']:.3f}")
    # ---- sensitivity of the hottest inlet around phi = 1.0 -----------------------------------
    model = RoomModel(0.9, 1.1)
    names = ["phi", "T_sup"] + [f"P_{r}" for r in sg.load("s5a_base")["racks"]]
    groups = {"all rack powers": list(range(2, 12))}
    sob = {}
    for n in (2 ** 13, 2 ** 14):                      # two sample sizes: the estimates must agree (check C6)
        sob[n] = sobol(model, 12, n, np.random.default_rng(SEED + n), groups=groups)
    res["sobol"] = {}
    for n, s in sob.items():
        res["sobol"][str(n)] = {(names[int(k[1:])] if k.startswith("x") else k): v for k, v in s.items()}
    big = res["sobol"][str(2 ** 14)]
    print(f"Hottest inlet, phi 0.9-1.1: mean {big['_mean']:.2f} C, standard deviation {np.sqrt(big['_var']):.2f} K")
    for k in ["phi", "T_sup", "all rack powers"] + [f"P_{r}" for r in ("A1", "A5", "B1", "B5", "A3")]:
        print(f"   {k:16s} S {big[k]['S']:.3f}  ST {big[k]['ST']:.3f}")
    # ---- probability of passing 27 C ----------------------------------------------------------
    parts, sd = model_error_sd()
    res["model_error"] = {"parts_K": parts, "sd_K": sd}
    phis = np.round(np.arange(0.85, 1.2501, 0.05), 2)
    pr = []
    for p0 in phis:
        m = RoomModel(max(0.8, p0 - 0.05), min(1.3, p0 + 0.05))
        u = np.random.default_rng(SEED + int(round(p0 * 100))).random((40000, 12))
        y = m(u)
        z = np.random.default_rng(SEED + 7).standard_normal(len(y))       # the same draws for every sd
        pr.append({"phi0": float(p0), "p_exceed": float(np.mean(y > LIMIT)),
                   "p_exceed_with_model_error": float(np.mean(y + sd * z > LIMIT)),
                   "p_exceed_sd": {f"{s:.1f}": float(np.mean(y + s * z > LIMIT)) for s in SD_SHOWN},
                   "hottest_mean_C": float(y.mean()), "hottest_p95_C": float(np.percentile(y, 95))})
    res["exceedance"] = pr
    for q in pr:
        print(f"   phi0 {q['phi0']:.2f}: P(hottest > 27 C) {q['p_exceed']:.3f}, with model error "
              f"{q['p_exceed_with_model_error']:.3f}; hottest mean {q['hottest_mean_C']:.2f} C")
    print(f"Model error standard deviation {sd:.2f} K from {parts}")
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "uq_summary.json").write_text(json.dumps(res, indent=1))

    # ---- table and figure -----------------------------------------------------------------------
    rows = []
    for k, lab in (("phi", "airflow ratio $\\phi$ (0.9--1.1)"), ("T_sup", "supply temperature (17--19~$^\\circ$C)"),
                   ("all rack powers", "all ten rack powers together ($\\pm20\\%$)"),
                   ("P_A1", "power of rack A1 alone"), ("P_A3", "power of rack A3 alone"),
                   ("P_B5", "power of rack B5 alone")):
        v = big[k]
        z = lambda x: f"{0.0 if abs(x) < 5e-4 else x:.3f}"          # print -0.000 as 0.000
        rows.append(f"    {lab} & {z(v['S'])} [{z(v['S_ci'][0])}, {z(v['S_ci'][1])}] & "
                    f"{z(v['ST'])} [{z(v['ST_ci'][0])}, {z(v['ST_ci'][1])}] \\\\")
    TAB.mkdir(parents=True, exist_ok=True)
    (TAB / "tab_s6_sobol.tex").write_text(
        "\\begin{tabular}{lll}\n  \\toprule\n  Input & first-order $S_i$ [95\\% interval] & total $S_{Ti}$ [95\\% interval] \\\\\n"
        "  \\midrule\n" + "\n".join(rows) + "\n  \\bottomrule\n\\end{tabular}\n")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3))
    ax = axes[0]
    keys = ["phi", "T_sup"] + [f"P_{r}" for r in sg.load("s5a_base")["racks"]]
    x = np.arange(len(keys))
    ax.bar(x - 0.2, [big[k]["S"] for k in keys], 0.4, label="first order $S_i$", color="#1f77b4")
    ax.bar(x + 0.2, [big[k]["ST"] for k in keys], 0.4, label="total $S_{Ti}$", color="#ff7f0e")
    ax.set_xticks(x)
    ax.set_xticklabels(["phi", "T_sup"] + [r for r in sg.load("s5a_base")["racks"]], fontsize=8)
    ax.set_ylabel("Sobol' index of the hottest inlet")
    ax.set_title("(a) what the hottest inlet depends on (phi 0.9-1.1)", fontsize=9)
    ax.legend(fontsize=8)
    ax = axes[1]
    ax.plot(phis, [q["p_exceed"] for q in pr], "o-", color="#1f77b4", label="fast model only")
    for s, col in zip(SD_SHOWN, ("#9ecae1", "#6baed6", "#08519c")):
        ax.plot(phis, [q["p_exceed_sd"][f"{s:.1f}"] for q in pr], ":", color=col, lw=1,
                label=f"with a model error of sd {s:.1f} K")
    ax.plot(phis, [q["p_exceed_with_model_error"] for q in pr], "s--", color="#d62728",
            label=f"with the estimated model error (sd {sd:.1f} K)")
    ax.set_xlabel("nominal airflow ratio $\\phi_0$ (actual within $\\pm$0.05)")
    ax.set_ylabel("probability that the hottest inlet > 27 $^\\circ$C")
    ax.set_title("(b) chance of leaving the recommended range", fontsize=9)
    ax.set_ylim(-0.03, 1.03)
    ax.legend(fontsize=8)
    fig.tight_layout()
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / "fig_s6_uq.png", dpi=200)
    fig.savefig(FIG / "fig_s6_uq.png", dpi=200)
    plt.close(fig)
    print(f"Saved {OUT / 'uq_summary.json'}")


if __name__ == "__main__":
    main()
