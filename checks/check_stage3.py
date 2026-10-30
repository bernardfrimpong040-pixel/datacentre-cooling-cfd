"""
check_stage3.py  --  Automatic checks for Stage 3 (validation benchmarks).

Normal use (all checks must PASS):
    python checks/check_stage3.py
Proof that every check can catch a mistake (each must FAIL):
    python checks/check_stage3.py --demo-broken

The checks:
  C1  the published benchmark numbers we typed in are complete and agree with
      9 spot values typed a second time (a consistency check against typing
      slips, not an independent source)
  C2  all 15 runs finished, converged, used OpenFOAM v26xx, and the mesh
      OpenFOAM built has exactly the cells our Python reader expects
  C3  lid-driven cavity: finest meshes agree with Ghia et al. (1982)
  C4  heated cavity: finest meshes agree with de Vahl Davis (1983), and the
      ideal-gas and Boussinesq runs agree with each other
  C5  backward-facing step: realizable k-epsilon (fine mesh) reattaches near
      the measured 6.26 step heights; the other models are in a sane range
  C6  grid convergence: every GCI is recomputed here from the three saved
      values, matches the saved one, and is small
  C7  the analysis tools themselves are right: they are tested on made-up
      inputs whose answers are known exactly
  C8  Stage 3 outputs exist, references are all verified, and the Stage 1
      and Stage 2 checks still pass (nothing broke)

Run time: about 5 seconds.
Developer note: as before, results from a non-v26xx OpenFOAM are only
accepted when the environment variable DC_DEV_MACHINE=1 is set.
"""

import importlib.util
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

PROJECT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_DIR / "checks"))
sys.path.insert(0, str(PROJECT_DIR / "src"))
import check_stage1 as s1          # noqa: E402
import check_stage2 as s2          # noqa: E402

RES = PROJECT_DIR / "results" / "stage3"
DATA = PROJECT_DIR / "data" / "benchmarks"
BROKEN = PROJECT_DIR / "checks" / "broken_inputs" / "stage3"
DEV = os.environ.get("DC_DEV_MACHINE") == "1"

# Load the analysis script as a module so its tools can be tested (C7)
_spec = importlib.util.spec_from_file_location(
    "s3_02", PROJECT_DIR / "scripts" / "s3_02_analyse_benchmarks.py")
ana = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ana)

EXPECTED_RUNS = 15
# Acceptance limits (explained in the paper, Section "Validation")
CAVITY_RMS_MAX = 0.01        # RMS difference from Ghia, in units of the lid speed
HEATED_ERR_MAX_PCT = 1.0     # u_max, v_max and mean Nu, finest meshes, Ra 1e4 and 1e5
HEATED_ERR_MAX_PCT_1E6 = 2.0 # Ra 1e6: boundary layer only ~4 cells thick on the 128^2 mesh
WALL_BALANCE_MAX_PCT = 0.5   # hot-wall Nu against cold-wall Nu
ASYM_MAX_PCT = 3.4           # 2 x dT/(2 T0): twice the Stage 2 density-error estimate
EOS_DIFF_MAX_PCT = 1.0       # ideal gas versus Boussinesq at Ra = 1e5
BFS_FINE_MAX_PCT = 5.0       # realizable k-eps (fine) against 6.26
BFS_ANY_RANGE = (4.5, 8.0)   # every model must at least land here
GCI_MAX = 0.05               # 5 % on the finest mesh
P_RANGE = (0.5, 4.0)         # sensible observed orders for 2nd-order schemes


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


# ---------------------------------------------------------------- C1
# Spot values re-read from the original tables (row, column, value)
SPOT = {
    "ghia1982_u_vertical_centreline.csv": [("y", 0.9766, "u_Re1000", 0.65928),
                                            ("y", 0.5000, "u_Re100", -0.20581),
                                            ("y", 0.1719, "u_Re1000", -0.38289)],
    "ghia1982_v_horizontal_centreline.csv": [("x", 0.2344, "v_Re1000", 0.32235),
                                              ("x", 0.9063, "v_Re1000", -0.51550),
                                              ("x", 0.2344, "v_Re100", 0.17527)],
    "devahldavis1983_table5.csv": [("Ra", 1e5, "Nu_bar", 4.519), ("Ra", 1e6, "v_max", 219.36),
                                   ("Ra", 1e4, "u_max", 16.178)],
}
ROWS = {"ghia1982_u_vertical_centreline.csv": 17, "ghia1982_v_horizontal_centreline.csv": 17,
        "devahldavis1983_table5.csv": 4}


def check_data(data_dir):
    for fname, n in ROWS.items():
        path = Path(data_dir) / fname
        if not path.exists():
            return False, f"{fname} missing"
        if "Checked" not in path.read_text(encoding="utf-8"):
            return False, f"{fname} has no source note"
        d = ana.read_csv(path)
        first = next(iter(d.values()))
        if len(first) != n:
            return False, f"{fname}: {len(first)} rows, the published table has {n}"
        for key, at, col, val in SPOT[fname]:
            i = int(np.argmin(np.abs(d[key] - at)))
            if abs(d[key][i] - at) > 1e-9 * max(1, abs(at)) or abs(d[col][i] - val) > 1e-9 * max(1, abs(val)):
                return False, f"{fname}: {col} at {key} = {at} is {d[col][i]}, table says {val}"
    js = load(Path(data_dir) / "driver_seegmiller1985.json")
    if js["reattachment_x_over_H"] != 6.26 or js["reattachment_uncertainty"] != 0.10:
        return False, "Driver & Seegmiller reattachment must be 6.26 +/- 0.10"
    return True, "Ghia (17 + 17 rows), de Vahl Davis (4 Ra) and Driver & Seegmiller agree with 9 spot values typed again"


# ---------------------------------------------------------------- C2
def check_runs(summary_path):
    if not Path(summary_path).exists():
        return False, ("no results -- run: wsl -d Ubuntu-24.04 bash wsl/s3_run_benchmarks.sh, "
                       "then python scripts/s3_02_analyse_benchmarks.py")
    runs = load(summary_path).get("runs", [])
    if len(runs) != EXPECTED_RUNS:
        return False, f"{len(runs)} runs found, expected {EXPECTED_RUNS}"
    for r in runs:
        if r["status"] != "ok":
            return False, f"{r['case']}: status {r['status']}"
        if r["converged"] != "yes":
            return False, f"{r['case']} did not converge in {r['iterations']} iterations"
        if not str(r["version"]).startswith("v26") and not DEV:
            return False, f"{r['case']} ran with OpenFOAM {r['version']}, not v26xx"
        made = str(r.get("cells_blockMesh"))
        if not made.isdigit():
            return False, f"{r['case']}: OpenFOAM's cell count was not recorded (re-run this case)"
        if int(made) != r["cells"]:
            return False, f"{r['case']}: OpenFOAM made {made} cells, Python expects {r['cells']}"
    versions = sorted({r["version"] for r in runs})
    return True, f"all {len(runs)} runs converged ({', '.join(versions)}); cell counts agree"


# ---------------------------------------------------------------- C3
def check_cavity(summary_path):
    cav = load(summary_path).get("cavity", {})
    for key in ("Re100_n64", "Re1000_n128"):
        if key not in cav:
            return False, f"{key} missing"
        r = cav[key]
        if max(r["rms_u"], r["rms_v"]) > CAVITY_RMS_MAX:
            return False, f"{key}: RMS difference u {r['rms_u']:.4f}, v {r['rms_v']:.4f} > {CAVITY_RMS_MAX}"
    a, b = cav["Re100_n64"], cav["Re1000_n128"]
    return True, (f"RMS vs Ghia: Re 100 u {a['rms_u']:.4f} v {a['rms_v']:.4f}; "
                  f"Re 1000 u {b['rms_u']:.4f} v {b['rms_v']:.4f} (limit {CAVITY_RMS_MAX})")


# ---------------------------------------------------------------- C4
def check_heated(summary_path):
    h = load(summary_path).get("heated", {})
    worst = 0.0
    for key, limit in (("Ra1e4_n64", HEATED_ERR_MAX_PCT), ("Ra1e5_n128", HEATED_ERR_MAX_PCT),
                       ("Ra1e6_n128", HEATED_ERR_MAX_PCT_1E6)):
        if key not in h:
            return False, f"{key} missing"
        for e in ("err_u_max_pct", "err_v_max_pct", "err_Nu_pct"):
            worst = max(worst, abs(h[key][e]))
            if abs(h[key][e]) > limit:
                return False, f"{key}: {e} = {h[key][e]:+.2f} % (limit {limit} %)"
    for key, r in h.items():
        # Energy: the heat entering at the hot wall must leave at the cold wall
        if abs(r["wall_balance_pct"]) > WALL_BALANCE_MAX_PCT:
            return False, f"{key}: hot and cold wall Nu differ by {r['wall_balance_pct']:+.2f} %"
        # Density effect: the hot side runs faster, by about dT/(2 T0) = 1.7 % (Stage 2), not more
        if not (0.0 < r["asym_u_pct"] < ASYM_MAX_PCT):
            return False, f"{key}: u asymmetry {r['asym_u_pct']:.2f} % outside 0-{ASYM_MAX_PCT} %"
    if "Ra1e5_n64_boussinesq" not in h or "Ra1e5_n64" not in h:
        return False, "the ideal-gas / Boussinesq pair at Ra 1e5 is missing"
    g, b = h["Ra1e5_n64"], h["Ra1e5_n64_boussinesq"]
    diff = max(abs(100 * (b[k] / g[k] - 1)) for k in ("u_sym", "v_sym", "Nu_avg"))
    if diff > EOS_DIFF_MAX_PCT:
        return False, f"ideal gas and Boussinesq differ by {diff:.2f} % (limit {EOS_DIFF_MAX_PCT} %)"
    bal = max(abs(r["wall_balance_pct"]) for r in h.values())
    return True, (f"worst error on finest meshes {worst:.2f} %; hot/cold wall balance within {bal:.3f} %; "
                  f"ideal gas vs Boussinesq {diff:.2f} %")


# ---------------------------------------------------------------- C5
def check_bfs(summary_path):
    b = load(summary_path).get("bfs", {})
    if "realizableKE_fine" not in b:
        return False, "realizableKE_fine missing"
    for key in ("realizableKE_coarse", "realizableKE_medium", "kEpsilon_medium", "kOmegaSST_medium"):
        if key not in b:
            return False, f"{key} missing"
    for key, r in b.items():
        if not (BFS_ANY_RANGE[0] <= r["x_r_over_H"] <= BFS_ANY_RANGE[1]):
            return False, f"{key}: x_r/H = {r['x_r_over_H']:.2f} outside {BFS_ANY_RANGE}"
    e = b["realizableKE_fine"]["error_pct"]
    if abs(e) > BFS_FINE_MAX_PCT:
        return False, f"realizableKE fine mesh: x_r/H error {e:+.1f} % (limit {BFS_FINE_MAX_PCT} %)"
    parts = ", ".join(f"{k.replace('_medium', '')} {v['x_r_over_H']:.2f}"
                      for k, v in b.items() if k.endswith("medium"))
    return True, f"realizable k-eps fine {b['realizableKE_fine']['x_r_over_H']:.2f} ({e:+.1f} %); medium: {parts}"


# ---------------------------------------------------------------- C6
def gci_independent(f1, f2, f3, r):
    """Celik et al. (2008), written out again here (not imported) so a mistake in
    the analysis script cannot hide itself."""
    e21, e32 = f2 - f1, f3 - f2
    if e21 == 0:
        return 0.0
    p = abs(math.log(abs(e32 / e21))) / math.log(r)
    return 1.25 * abs(e21 / f1) / (r ** p - 1)


def check_gci(summary_path):
    g = load(summary_path).get("gci", {})
    if len(g) < 4:
        return False, f"only {len(g)} GCI result(s); expected 4 (cavity, 2 heated, step)"
    worst = 0.0
    for name, v in g.items():
        mine = gci_independent(v["phi1"], v["phi2"], v["phi3"], v["r"])
        if abs(mine - v["gci_fine"]) > 1e-9 + 1e-6 * mine:
            return False, f"{name}: saved GCI {v['gci_fine']:.5f}, recomputed {mine:.5f}"
        if not v.get("monotonic") or not v.get("converging"):
            return False, f"{name}: the three meshes do not converge monotonically, so the GCI is not valid"
        if v["p"] is None or not (P_RANGE[0] <= v["p"] <= P_RANGE[1]):
            return False, f"{name}: observed order p = {v['p']} outside {P_RANGE}"
        if v["gci_fine"] > GCI_MAX:
            return False, f"{name}: GCI_fine {100 * v['gci_fine']:.2f} % > {100 * GCI_MAX:.0f} %"
        worst = max(worst, v["gci_fine"])
    return True, f"{len(g)} GCIs recomputed and matched; largest {100 * worst:.2f} % (limit {100 * GCI_MAX:.0f} %)"


# ---------------------------------------------------------------- C7
def check_tools(tools):
    """Feed the analysis functions inputs whose answers are known exactly."""
    # (a) GCI: phi(h) = 1 + h^2 on h = 0.25, 0.5, 1 -> order 2, extrapolated 1
    g = tools.gci(1 + 0.25 ** 2, 1 + 0.5 ** 2, 1 + 1.0, 2.0)
    if g["p"] is None or abs(g["p"] - 2) > 1e-9 or abs(g["phi_ext"] - 1) > 1e-9:
        return False, f"GCI on 1 + h^2 gave p = {g['p']}, phi_ext = {g['phi_ext']} (should be 2 and 1)"
    # (b) reattachment: u = x - 6.26 changes sign exactly at 6.26
    x = np.linspace(0, 12, 49)
    xr = tools.reattachment(x, x - 6.26)
    if abs(xr - 6.26) > 1e-9:
        return False, f"reattachment of u = x - 6.26 found at {xr} (should be 6.26)"
    # (c) peak of a parabola is found exactly between grid points
    xs = np.linspace(0, 1, 11)
    xp, fp = tools.peak_parabola(xs, 3 - (xs - 0.437) ** 2, int(np.argmax(3 - (xs - 0.437) ** 2)))
    if abs(xp - 0.437) > 1e-9 or abs(fp - 3) > 1e-9:
        return False, f"parabola peak found at ({xp:.4f}, {fp:.4f}), should be (0.437, 3)"
    # (d) line sampling midway between two cell columns is exact for a linear field
    n = 8
    c = (np.arange(n) + 0.5) / n
    X, Y = np.meshgrid(c, c)
    xy = np.column_stack([X.ravel(), Y.ravel()])
    y, val = tools.column_values(xy, 2 * xy[:, 0] + xy[:, 1], 0.5)
    if not np.allclose(val, 1 + y):
        return False, "centre-line sampling of 2x + y at x = 0.5 is not 1 + y"
    # (e) the wall Nusselt number of the analysis script is exact for a quadratic
    #     temperature profile, on both walls and with the right signs. On a 10-cell
    #     box of side L = 1 with dT = 1: T = 0.5 - 0.3 n + 2 n^2 from the hot wall
    #     (n = distance into the cavity), so Nu_hot = 0.3 exactly; mirrored, the
    #     cold wall has T = -0.5 + 0.3 n - 2 n^2 and must give Nu = -0.3 (heat leaving).
    n = 10
    c = (np.arange(n) + 0.5) / n
    X, Y = np.meshgrid(c, c)
    xy = np.column_stack([X.ravel(), Y.ravel()])
    hot = 0.5 - 0.3 * xy[:, 0] + 2 * xy[:, 0] ** 2
    nu_h, _ = tools.wall_nusselt(xy, hot, "left", 0.5, 1.0, 1.0)
    d = 1 - xy[:, 0]
    cold = -0.5 + 0.3 * d - 2 * d ** 2
    nu_c, _ = tools.wall_nusselt(xy, cold, "right", -0.5, 1.0, 1.0)
    if not (np.allclose(nu_h, 0.3) and np.allclose(nu_c, -0.3)):
        return False, f"wall Nusselt gives {nu_h.mean():.4f} (hot) and {nu_c.mean():.4f} (cold); should be 0.3 and -0.3"
    return True, "GCI, reattachment, peak finder, line sampling and wall Nusselt (both walls) exact on test inputs"


# ---------------------------------------------------------------- C8
STAGE3_OUTPUTS = [
    "results/stage3/benchmark_summary.json", "results/stage3/run_plan.json",
    "paper/figures/fig_s3_cavity.png", "paper/figures/fig_s3_heated.png", "paper/figures/fig_s3_bfs.png",
    "paper/tables/tab_s3_cavity.tex", "paper/tables/tab_s3_heated.tex", "paper/tables/tab_s3_bfs.tex",
    "paper/tables/tab_s3_gci.tex", "paper/tables/tab_s3_cost.tex",
]


def check_outputs_refs_regression(base_dir, tex_path, bib_path):
    missing = [p for p in STAGE3_OUTPUTS if not (Path(base_dir) / p).exists()]
    if missing:
        return False, f"{len(missing)} Stage 3 output(s) missing, e.g. {missing[0]}"
    ok, ref_msg = s1.check_references(tex_path, bib_path)
    if not ok:
        return False, "references: " + ref_msg
    # Stage 2 regression (C1-C6; C7 needs the Stage 2 run results, C8 includes Stage 1)
    for name, func in s2.normal_run()[:6] + [s2.normal_run()[7]]:
        ok, msg = func()
        if not ok:
            return False, f"Stage 2 check {name} now fails: {msg}"
    return True, f"all {len(STAGE3_OUTPUTS)} outputs present; {ref_msg}; Stage 1 and 2 checks still pass"


# ---------------------------------------------------------------- runner
def normal_run():
    summ = RES / "benchmark_summary.json"
    return [
        ("C1 benchmark data", lambda: check_data(DATA)),
        ("C2 runs converged", lambda: check_runs(summ)),
        ("C3 lid-driven cavity", lambda: check_cavity(summ)),
        ("C4 heated cavity", lambda: check_heated(summ)),
        ("C5 backward-facing step", lambda: check_bfs(summ)),
        ("C6 grid convergence", lambda: check_gci(summ)),
        ("C7 analysis tools", lambda: check_tools(ana)),
        ("C8 outputs, refs, Stages 1-2", lambda: check_outputs_refs_regression(
            PROJECT_DIR, PROJECT_DIR / "paper" / "main.tex", PROJECT_DIR / "paper" / "references.bib")),
    ]


def broken_run():
    sys.path.insert(0, str(BROKEN))
    import broken_tools          # noqa: E402  (a copy of the tools with one slip)
    return [
        ("C1 benchmark data (Ghia value mistyped)", lambda: check_data(BROKEN / "data_bad")),
        ("C2 runs converged (one run stopped early)", lambda: check_runs(BROKEN / "summary_not_converged.json")),
        ("C3 lid-driven cavity (centre line read at x = L/4)", lambda: check_cavity(BROKEN / "summary_bad_cavity.json")),
        ("C4 heated cavity (velocity scaled by nu/L not kappa/L)",
         lambda: check_heated(BROKEN / "summary_bad_heated.json")),
        ("C5 backward-facing step (reattachment read in metres)",
         lambda: check_bfs(BROKEN / "summary_bad_bfs.json")),
        ("C6 grid convergence (factor 1.25 left out)", lambda: check_gci(BROKEN / "summary_bad_gci.json")),
        ("C7 analysis tools (GCI uses r^p instead of r^p - 1)", lambda: check_tools(broken_tools)),
        ("C8 outputs, refs, Stages 1-2 (uncited key)",
         lambda: check_outputs_refs_regression(PROJECT_DIR, s1.BROKEN_DIR / "main_bad_cite.tex",
                                               PROJECT_DIR / "paper" / "references.bib")),
    ]


def main():
    demo = "--demo-broken" in sys.argv
    checks = broken_run() if demo else normal_run()
    print("=" * 78)
    print(" STAGE 3 CHECKS" + ("  --  DEMO WITH BROKEN INPUTS (each should FAIL)" if demo else ""))
    print("=" * 78)
    results = []
    for name, func in checks:
        try:
            ok, msg = func()
        except Exception as err:
            ok, msg = False, f"crashed: {type(err).__name__}: {err}"
        results.append(ok)
        print(f" [{'PASS' if ok else 'FAIL'}] {name}\n        {msg}")
    print("=" * 78)
    if demo:
        if not any(results):
            print(f" ALL CHECKS CAUGHT THE FAULT ({len(results)}/{len(results)} failed as intended)")
            sys.exit(0)
        print(f" WARNING: {results.count(True)} check(s) did NOT catch their fault")
        sys.exit(1)
    if all(results):
        print(f" ALL {len(results)} CHECKS PASSED")
        sys.exit(0)
    print(f" {results.count(False)} CHECK(S) FAILED -- fix before moving to Stage 4")
    sys.exit(1)


if __name__ == "__main__":
    main()
