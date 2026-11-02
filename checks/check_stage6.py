"""
check_stage6.py  --  Automatic checks for Stage 6 (the fast model, sensitivity
and uncertainty).

Normal use (all checks must PASS):
    python checks/check_stage6.py
Proof that every check can catch a mistake (each must FAIL):
    python checks/check_stage6.py --demo-broken

The checks:
  C1  influence tables: every tracer value lies in 0-1, the ten rack tracers
      add up to the Stage 5 tracer of the same case (to 1e-5), and the share of
      the return air that came from no rack (1 - sum of v) equals the Stage 5
      bypass (to 1e-4)
  C2  superposition: the inlet bands built from the ten rack tracers with the
      CFD exhaust temperatures differ from the CFD bands by exactly the Stage 5
      closure error (to 1e-3 K RMS), which the Stage 5 tracer obtained from ONE
      transport solution of the temperature: two independent calculations of
      the same thing
  C3  energy: the tile airflow times the return temperature rise equals the
      sum of the racks' airflow times their rises, in every case, to 1e-3 (the
      time-averaged face fluxes conserve mass only to about 1e-4 of the inflow,
      Section 10.2, which limits this identity)
  C4  the table interpolation in phi returns each CFD case's own tables at its
      own phi, and the leave-one-out errors in surrogate_summary.json are
      recomputed independently and agree
  C5  the Sobol' estimator gives the exact indices of the Ishigami function
      to within 0.02
  C6  the room's Sobol' indices agree to 0.03 between N = 8192 and N = 16384
      samples, every first-order index is below its total index (+0.02), and
      the first-order indices add up to at most 1.05
  C7  the fast model's solution of (I - F) theta = rise equals an independent
      step-by-step calculation (each rack re-heating the others' air, summed
      until nothing changes) to 1e-9 K
  C8  outputs exist (figures, tables), references verified, Stage 5b checks
      C1 and C8 still pass

Run time: about 1 minute.
"""

import importlib.util
import json
import os
import sys
from pathlib import Path

import numpy as np

PROJECT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_DIR / "checks"))
import check_stage1 as s1          # noqa: E402
import check_stage5b as s5b        # noqa: E402


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


sg = load_module("s6_02", PROJECT_DIR / "scripts" / "s6_02_surrogate.py")
uq = load_module("s6_03", PROJECT_DIR / "scripts" / "s6_03_uncertainty.py")
RES = PROJECT_DIR / "results" / "stage6"
BROKEN = PROJECT_DIR / "checks" / "broken_inputs" / "stage6"
DEV = os.environ.get("DC_DEV_MACHINE") == "1"


def stage5_tracer(meta):
    f = PROJECT_DIR / "results" / meta["stage"] / "tracer" / f"{meta['name']}.json"
    return json.loads(f.read_text()) if f.exists() else None


# ---------------------------------------------------------------- C1
def check_influence(inf_dir):
    files = sorted(Path(inf_dir).glob("*.json"))
    if not files:
        return False, "no influence tables -- run python scripts/s6_01_influence.py"
    for f in files:
        meta = json.loads(f.read_text())
        d = np.load(f.with_suffix(".npz"))
        if meta["tracer_min"] < -1e-6 or meta["tracer_max"] > 1 + 1e-6:
            return False, f"{meta['name']}: tracer outside 0-1 ({meta['tracer_min']:.4f} to {meta['tracer_max']:.4f})"
        if meta["sum_of_tracers_vs_stage5_tracer_max"] is None or meta["sum_of_tracers_vs_stage5_tracer_max"] > 1e-5:
            return False, f"{meta['name']}: the ten rack tracers do not add up to the Stage 5 tracer"
        t5 = stage5_tracer(meta)
        if t5 is not None and abs((1 - d["v"].sum()) - t5["bypass_tracer"]) > 1e-4:
            return False, (f"{meta['name']}: bypass from the tables {1 - d['v'].sum():.4f}, "
                           f"Stage 5 tracer {t5['bypass_tracer']:.4f}")
    return True, f"{len(files)} cases: tracers in 0-1, add up to the Stage 5 tracer, bypass agrees"


# ---------------------------------------------------------------- C2
def check_reproduction(inf_dir):
    worst = 0.0
    n_compared = 0                                     # how many cases had a Stage 5 tracer to compare with
    for f in sorted(Path(inf_dir).glob("*.json")):
        meta = json.loads(f.read_text())
        d = dict(np.load(f.with_suffix(".npz")))
        th_b = np.einsum("ibj,j->ib", d["C"], d["T_out"] - meta["supply_C"])     # CFD exhaust temperatures
        rms = float(np.sqrt(np.mean((meta["supply_C"] + th_b - d["bands_cfd"]) ** 2)))
        t5 = stage5_tracer(meta)
        if t5 is None:
            continue
        gap = abs(rms - t5["closure_rms_K"])
        n_compared += 1
        worst = max(worst, gap)
        if gap > 1e-3:
            return False, (f"{meta['name']}: the ten tracers give the CFD bands to {rms:.3f} K RMS, the Stage 5 "
                           f"closure check said {t5['closure_rms_K']:.3f} K")
    if n_compared == 0:                                # nothing compared is not a pass
        return False, "no case could be compared with a Stage 5 tracer result"
    return True, (f"superposition of the ten tracers equals the Stage 5 closure to {worst:.1e} K "
                  f"in all {n_compared} cases")


# ---------------------------------------------------------------- C3
def check_energy(inf_dir):
    worst = 0.0
    for f in sorted(Path(inf_dir).glob("*.json")):
        meta = json.loads(f.read_text())
        d = dict(np.load(f.with_suffix(".npz")))
        _, _, th_ret = sg.solve(d["C"], d["F"], d["v"], d["rise"])
        rel = float(meta["m_tiles_kg_s"] * th_ret / np.sum(d["m_rack"] * d["rise"]) - 1)
        worst = max(worst, abs(rel))
        if abs(rel) > 1e-3:
            return False, f"{meta['name']}: energy identity off by {rel:+.2e}"
    return True, f"m_tiles x return rise = sum of m_i x rise_i to {worst:.1e} in every case"


# ---------------------------------------------------------------- C4
def check_interpolation(summary_path):
    room = sg.OpenRoom()
    for p, name in sg.OPEN.items():
        d = sg.load(name)
        if d is None:
            continue
        C, F, v = room.tables(p)
        if (np.abs(C[0] - d["C"]).max() > 1e-12 or np.abs(F[0] - d["F"]).max() > 1e-12
                or np.abs(v[0] - d["v"]).max() > 1e-12):        # all three tables must come back exactly
            return False, f"interpolation at phi = {p} does not return the tables of {name}"
    s = json.loads(Path(summary_path).read_text())
    for name, e in s["leave_one_out"].items():
        d = sg.load(name)
        C, F, v = sg.OpenRoom(exclude=(name,)).tables(d["phi"])
        _, th_b, _ = sg.solve(C[0], F[0], v[0], d["rise"])
        rms = float(np.sqrt(np.mean((d["supply_C"] + th_b - d["bands_cfd"]) ** 2)))
        if abs(rms - e["rms_K"]) > 1e-9:
            return False, f"{name}: leave-one-out RMS recomputed {rms:.4f} K, summary says {e['rms_K']:.4f} K"
    return True, (f"interpolation exact at all {len(room.phis)} CFD airflow ratios; leave-one-out errors "
                  f"recomputed: " + ", ".join(f"{k} {v['rms_K']:.2f} K" for k, v in s['leave_one_out'].items()))


# ---------------------------------------------------------------- C5
def check_sobol_estimator(estimator=None):
    est = estimator or uq.sobol
    r = est(uq.ishigami, 3, 2 ** 14, np.random.default_rng(1), n_boot=10)
    ex = uq.ishigami_exact()
    worst = max(max(abs(r[f"x{k}"]["S"] - ex["S"][k]), abs(r[f"x{k}"]["ST"] - ex["ST"][k])) for k in range(3))
    if worst > 0.02:
        return False, f"Ishigami function: an estimated index is {worst:.3f} away from its exact value"
    return True, (f"Ishigami function: estimated indices within {worst:.3f} of the exact ones "
                  f"(S = {', '.join(f'{x:.3f}' for x in ex['S'])})")


# ---------------------------------------------------------------- C6
def check_sobol_room(uq_path):
    s = json.loads(Path(uq_path).read_text())["sobol"]
    a, b = s[str(2 ** 13)], s[str(2 ** 14)]
    keys = [k for k in b if not k.startswith("_")]
    worst = max(max(abs(a[k]["S"] - b[k]["S"]), abs(a[k]["ST"] - b[k]["ST"])) for k in keys)
    if worst > 0.03:
        return False, f"Sobol' indices change by {worst:.3f} between N = 8192 and 16384: not converged"
    for k in keys:
        if b[k]["S"] > b[k]["ST"] + 0.02:
            return False, f"{k}: first-order index {b[k]['S']:.3f} above its total index {b[k]['ST']:.3f}"
    total_s = sum(b[k]["S"] for k in keys if k != "all rack powers")
    if total_s > 1.05:
        return False, f"first-order indices add up to {total_s:.3f} (> 1)"
    return True, f"indices agree to {worst:.3f} between N = 8192 and 16384; S <= ST; sum of S = {total_s:.3f}"


# ---------------------------------------------------------------- C7
def fixed_point(F, rise, n_max=10000):
    """theta_out = rise + F theta_out, summed term by term (rise + F rise + F F rise + ...)."""
    th, term = rise.copy(), rise.copy()
    for _ in range(n_max):
        term = F @ term
        th = th + term
        if np.abs(term).max() < 1e-13:
            break
    return th


def check_solver(solver=None):
    solve = solver or sg.solve
    worst = 0.0
    files = sorted((RES / "influence").glob("*.npz"))
    if not files:                                      # nothing to test is not a pass
        return False, "no influence tables found in results/stage6/influence"
    for f in files:
        d = dict(np.load(f))
        th_out, _, _ = solve(d["C"], d["F"], d["v"], d["rise"])
        ref = fixed_point(d["F"], d["rise"])
        worst = max(worst, float(np.abs(th_out - ref).max()))
        if worst > 1e-9:
            return False, f"{f.stem}: the fast model's exhaust temperatures differ from the step-by-step sum by {worst:.2e} K"
    return True, f"exhaust temperatures equal the step-by-step sum to {worst:.1e} K in all {len(files)} cases"


# ---------------------------------------------------------------- C8
OUTPUTS = ["results/stage6/surrogate_summary.json", "results/stage6/uq_summary.json",
           "paper/figures/fig_s6_surrogate.png", "paper/figures/fig_s6_uq.png",
           "paper/tables/tab_s6_validation.tex", "paper/tables/tab_s6_sobol.tex"]


def check_outputs(base_dir, tex_path, bib_path):
    missing = [p for p in OUTPUTS if not (Path(base_dir) / p).exists()]
    if missing:
        return False, f"{len(missing)} output(s) missing, e.g. {missing[0]}"
    ok, ref_msg = s1.check_references(tex_path, bib_path)
    if not ok:
        return False, "references: " + ref_msg
    for name, func in [s5b.normal_run()[0], s5b.normal_run()[7]]:
        ok, msg = func()
        if not ok:
            return False, f"Stage 5b check {name} now fails: {msg}"
    return True, f"{len(OUTPUTS)} outputs; {ref_msg}; Stage 5b C1 and C8 still pass"


# ---------------------------------------------------------------- runner
def normal_run():
    return [
        ("C1 influence tables", lambda: check_influence(RES / "influence")),
        ("C2 reproduction = closure", lambda: check_reproduction(RES / "influence")),
        ("C3 energy identity", lambda: check_energy(RES / "influence")),
        ("C4 interpolation and leave-one-out", lambda: check_interpolation(RES / "surrogate_summary.json")),
        ("C5 Sobol' estimator (Ishigami)", lambda: check_sobol_estimator()),
        ("C6 Sobol' indices of the room", lambda: check_sobol_room(RES / "uq_summary.json")),
        ("C7 solver vs step-by-step sum", lambda: check_solver()),
        ("C8 outputs, refs, Stage 5b", lambda: check_outputs(
            PROJECT_DIR, PROJECT_DIR / "paper" / "main.tex", PROJECT_DIR / "paper" / "references.bib")),
    ]


def broken_run():
    def wrong_estimator(f, d, n, rng, groups=None, n_boot=10):
        # first-order index with f(A) where f(B) belongs: a classic slip
        A, B = rng.random((n, d)), rng.random((n, d))
        fA, fB = f(A), f(B)
        var = np.var(np.concatenate([fA, fB]), ddof=1)
        out = {}
        for i in range(d):
            AB = A.copy()
            AB[:, i] = B[:, i]
            fAB = f(AB)
            out[f"x{i}"] = {"S": float(np.mean(fA * (fAB - fA)) / var),
                            "ST": float(0.5 * np.mean((fA - fAB) ** 2) / var)}
        return out

    def transposed_solver(C, F, v, rise):
        return sg.solve(C, np.swapaxes(F, -1, -2), v, rise)

    return [
        ("C1 influence tables (a tracer above 1)", lambda: check_influence(BROKEN / "influence_c1"), "outside 0-1"),
        ("C2 reproduction (CFD bands shifted by 1 K)", lambda: check_reproduction(BROKEN / "influence_c2"), "closure"),
        ("C3 energy (return fractions 10 % too small)", lambda: check_energy(BROKEN / "influence_c3"), "energy identity"),
        ("C4 leave-one-out (number in the summary changed)",
         lambda: check_interpolation(BROKEN / "surrogate_summary_bad.json"), "recomputed"),
        ("C5 Sobol' estimator (f(A) instead of f(B))", lambda: check_sobol_estimator(wrong_estimator), "Ishigami"),
        ("C6 Sobol' indices (not converged)", lambda: check_sobol_room(BROKEN / "uq_summary_bad.json"), "not converged"),
        ("C7 solver (F transposed)", lambda: check_solver(transposed_solver), "step-by-step"),
        ("C8 outputs (a figure missing)", lambda: check_outputs(
            BROKEN, PROJECT_DIR / "paper" / "main.tex", PROJECT_DIR / "paper" / "references.bib"), "missing"),
    ]


def main():
    demo = "--demo-broken" in sys.argv
    checks = broken_run() if demo else normal_run()
    print("=" * 78)
    print(" STAGE 6 CHECKS" + ("  --  DEMO WITH BROKEN INPUTS (each should FAIL)" if demo else ""))
    print("=" * 78)
    results = []
    for name, func, *expect in checks:
        expect = expect[0] if expect else None
        try:
            ok, msg = func()
        except Exception as err:
            ok, msg = False, f"crashed: {type(err).__name__}: {err}"
            if demo:
                ok = True                     # a crash does NOT count as catching the fault
        if demo and not ok and expect and expect not in msg:
            msg += f"   <-- failed, but not with the expected message ('{expect}')"
            ok = True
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
    print(f" {results.count(False)} CHECK(S) FAILED -- fix before moving to Stage 7")
    sys.exit(1)


if __name__ == "__main__":
    main()
