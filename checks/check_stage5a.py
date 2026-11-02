"""
check_stage5a.py  --  Automatic checks for Stage 5a (the design study, part 1).

Normal use (all checks must PASS):
    python checks/check_stage5a.py
Proof that every check can catch a mistake (each must FAIL):
    python checks/check_stage5a.py --demo-broken

The checks:
  C1  the cases are set up as the paper says: tiles supply phi x the baseline
      rack flow, every rack heats its air by 12 K and is mapped to its own
      front, and each case has the cell count its geometry implies (the
      containment walls and the blanking gaps remove or add exactly the
      cells they should)
  C2  all 11 runs finished (reached their end time) with OpenFOAM v26xx (on
      the development machine, v1912 with DC_DEV_MACHINE=1), saved every
      frame and the window averages of phi and nut, and OpenFOAM made the
      cells Python expects
  C3  every run had settled: for the room-mean temperature and the hottest
      inlet band, the means of the two halves of the window agree to 0.15 K, or,
      for a quantity that fluctuates more than that, to within twice the
      standard error of their difference, estimated from the scatter around a
      straight line fitted over the window (so a drift is still caught).
      (Revised in Stage 5b; the first release of Stage 5a used 0.15 K alone.)
  C4  conservation in every run: tiles = grilles (0.5 %), rack front = back
      (0.1 %), rack rise 12 K (0.05 K), heat out = rack heat - lifting work (1 %)
  C5  the tracer obeys what it must: it stays between 0 and 1, it is
      conserved (what comes in leaves), the bypass equals
      1 - (rack flow x (1 - mean recirculation)) / tile flow, and the mean
      recirculation is at least 1 - phi when phi < 1
  C6  repeatability: the repeated baseline (s5a_base) gives the same rack
      inlet temperatures as the Stage 4 3D room to 0.5 K RMS
  C7  the cell order assumed by our Python mesher equals the order of the
      meshes OpenFOAM built (hot-aisle containment and blanking-panel cases)
  C8  outputs exist (figures, tables, videos V5 and V6 whose captions state
      what we wanted, expected and got), references verified, Stage 4b
      checks C1 and C8 still pass

Run time: about 30 seconds.
"""

import json
import os
import sys
from pathlib import Path

import numpy as np

PROJECT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_DIR / "checks"))
sys.path.insert(0, str(PROJECT_DIR / "src"))
import check_stage1 as s1          # noqa: E402
import check_stage4 as s4          # noqa: E402
import check_stage4b as s4b        # noqa: E402

RES = PROJECT_DIR / "results" / "stage5a"
CASES = PROJECT_DIR / "cases"
BROKEN = PROJECT_DIR / "checks" / "broken_inputs" / "stage5a"
DEV = os.environ.get("DC_DEV_MACHINE") == "1"
ROOM = json.loads((PROJECT_DIR / "config" / "room_baseline.json").read_text())
BC = json.loads((PROJECT_DIR / "results" / "stage2" / "bc_2d_baseline.json").read_text())
RUNS = ["s5a_base", "s5a_phi0.8", "s5a_phi0.9", "s5a_phi1.0", "s5a_phi1.3", "s5a_cac", "s5a_hac",
        "s5a_cac_phi0.9", "s5a_hac_phi0.9", "s5a_blank", "s5a_hotrack"]
SETTLED_K, MASS_PCT, RACK_PCT, RISE_K, ENERGY_PCT = 0.15, 0.5, 0.1, 0.05, 1.0
REPEAT_RMS_K = 0.5
field_entry, load = s4.field_entry, s4.load


# ---------------------------------------------------------------- C1
def expected_cells(variant, h=0.1):
    """Cell count from the geometry alone (room minus racks, containment walls,
    plus blanking gaps), computed independently of the mesher."""
    n = lambda v: round(v / h)
    room = n(6.0) * n(7.2) * n(3.0)
    racks = 10 * n(1.2) * n(0.6) * n(2.0)
    cells = room - racks
    if variant.get("blank"):
        cells += 10 * n(1.2) * n(0.6) * n(0.2)               # the 0.2 m gaps through every rack
    if variant.get("containment") == "cac":
        cells -= 2 * n(1.2) * n(0.1) * n(1.9)                 # two end doors 1.9 m high
        cells -= n(1.2) * n(3.2) * n(0.1)                     # the roof over the aisle and the doors
    if variant.get("containment") == "hac":
        cells -= 2 * n(0.1) * n(3.0) * n(0.9)                 # partitions above the rack backs, 0.9 m high
        cells -= 2 * 2 * n(1.2) * n(0.1) * n(2.9)             # four end doors 2.9 m high
    return cells


def check_cases(cases_dir):
    found = sorted(p for p in Path(cases_dir).glob("s5a_*") if (p / "case_info.json").exists())
    if not found:
        return False, "no Stage 5a cases -- run: python scripts/s5a_01_make_design_cases.py"
    cp = ROOM["air"]["cp"]
    m0 = BC["values"]["rack_mass_flow_per_row_kg_s"] * ROOM["racks"]["width"]
    for case in found:
        info = load(case / "case_info.json")
        U, T = (case / "0" / "U").read_text(), (case / "0" / "T").read_text()
        for r, pp in info["racks"].items():
            m_back = float(field_entry(U, pp["back"], "massFlowRate"))
            m_front = float(field_entry(U, pp["front"], "massFlowRate"))
            q = float(field_entry(T, pp["back"], "Q"))
            if abs(m_front + m_back) > 1e-9:
                return False, f"{case.name} rack {r}: front {m_front} does not mirror back {m_back}"
            if abs(q / (m_back * cp) - 12.0) > 1e-3:
                return False, f"{case.name} rack {r}: Q/(m cp) = {q / (m_back * cp):.3f} K, not 12 K"
            if field_entry(T, pp["back"], "outletPatch") != pp["front"]:
                return False, f"{case.name} rack {r}: back is not mapped to its own front"
        m_tiles = float(field_entry(U, "tiles", "massFlowRate"))
        want = info["variant"].get("phi", 1.10) * 10 * m0
        if abs(m_tiles / want - 1) > 1e-6:
            return False, f"{case.name}: tiles supply {m_tiles / (10 * m0):.4f} x the baseline rack flow, not {want / (10 * m0):.2f}"
        cells = expected_cells(info["variant"])
        if info["n_cells"] != cells:
            return False, f"{case.name}: {info['n_cells']} cells, its geometry implies {cells}"
    return True, (f"{len(found)} cases: tiles = phi x baseline rack flow, 12 K rise per rack, each back mapped "
                  "to its front, cell counts match the geometry")


# ---------------------------------------------------------------- C2
def check_runs(summary_path, runs_dir):
    if not Path(summary_path).exists():
        return False, "no summary -- run the WSL script, then s5a_02 and s5a_03"
    summ = load(summary_path)["runs"]
    for name in RUNS:
        d = Path(runs_dir) / name
        st_path = d / "run_stats.txt"
        if name not in summ or not st_path.exists():
            return False, f"{name} has no results"
        # A run older than its case set-up (e.g. a case later made a 1000 s case) must be run again
        case_info = PROJECT_DIR / "cases" / name / "case_info.json"
        if case_info.exists() and (d / "case_info.json").exists():
            want = load(case_info)["end_time"]
            got = load(d / "case_info.json")["end_time"]
            if abs(want - got) > 1e-6:
                return False, (f"{name}: the run went to {got:g} s, but its case now runs to {want:g} s -- "
                               f"run it again (wsl ... s5a_run_design_cases.sh {name.replace('s5a_', '')})")
        st = {k.strip(): v.strip() for k, v in (l.split(":", 1) for l in st_path.read_text().splitlines() if ":" in l)}
        if st.get("status") != "ok" or st.get("reached_end_time") != "yes":
            return False, f"{name}: status {st.get('status')}, reached end time: {st.get('reached_end_time')}"
        if int(st["frames_saved"]) < int(st["expected_frames"]):
            return False, f"{name}: saved {st['frames_saved']} of {st['expected_frames']} frames"
        if not st.get("openfoam_version", "").startswith("v26") and not DEV:
            return False, f"{name} ran with OpenFOAM {st.get('openfoam_version')}, not v26xx"
        if st.get("cells_blockMesh") != str(summ[name]["cost"]["cells"]):
            return False, f"{name}: OpenFOAM made {st.get('cells_blockMesh')} cells, Python expects {summ[name]['cost']['cells']}"
        if not (d / "mean_phi.bin").exists() or not (d / "mean_nut.bin").exists():
            return False, f"{name}: the window averages of phi and nut are missing"
    return True, f"all {len(RUNS)} runs reached their end time with every frame and the window averages"


# ---------------------------------------------------------------- C3
def settled_limit(t, s, n_batch=10):
    """Half-window difference of series s, and the limit it must stay within:
    0.15 K, or twice the standard error of the difference if that is larger.
    The standard error comes from the scatter of the series around a straight
    line fitted over the window (so a drift does not make the limit bigger)."""
    t, s = np.asarray(t, float), np.asarray(s, float)
    half = len(s) // 2
    d = float(s[half:].mean() - s[:half].mean())
    slope, icpt = np.polyfit(t, s, 1)
    resid = s - (slope * t + icpt)
    bm = np.array([b.mean() for b in np.array_split(resid, n_batch)])
    se_mean = bm.std(ddof=1) / np.sqrt(n_batch)        # standard error of the window mean
    # each half-window mean has about sqrt(2) x that, their difference about 2 x that;
    # "within twice the standard error of the difference" = within 4 x se_mean
    return d, max(SETTLED_K, 4.0 * se_mean)


def check_settled(summary_path):
    summ = load(summary_path)
    worst = None
    for name in summ["runs"]:
        ser = summ["series"][name]
        for key in ("T_room", "inlet_max"):
            d, lim = settled_limit(ser["t"], ser[key])
            if worst is None or abs(d) / lim > worst[0]:
                worst = (abs(d) / lim, name, key, d, lim)
            if abs(d) > lim:
                return False, (f"{name}: {key} changes by {d:+.3f} K between the halves of the window "
                               f"(limit {lim:.3f} K)")
    return True, (f"both halves of every window agree within their limit (closest: {worst[1]} {worst[2]}, "
                  f"{worst[3]:+.3f} K of {worst[4]:.3f} K)")


# ---------------------------------------------------------------- C4
def check_conservation(summary_path):
    worst = {"mass": 0.0, "rack": 0.0, "rise": 0.0, "energy": 0.0}
    for name, r in load(summary_path)["runs"].items():
        c = r["checks"]
        for key, val, lim, unit in (("mass", c["mass_tiles_vs_vents_pct"], MASS_PCT, "%"),
                                    ("rack", c["rack_front_vs_back_pct"], RACK_PCT, "%"),
                                    ("rise", c["rack_rise_error_K"], RISE_K, "K"),
                                    ("energy", c["energy_balance_pct"], ENERGY_PCT, "%")):
            worst[key] = max(worst[key], abs(val))
            if abs(val) > lim:
                return False, f"{name}: {key} error {val:+.3f} {unit} (limit {lim} {unit})"
    return True, (f"worst errors: mass {worst['mass']:.3f} %, rack {worst['rack']:.3f} %, "
                  f"rise {worst['rise']:.3f} K, energy {worst['energy']:.2f} %")


# ---------------------------------------------------------------- C5
def check_tracer(summary_path):
    worst_id = 0.0
    for name, r in load(summary_path)["runs"].items():
        t = r["tracer"]
        if not t:
            return False, f"{name}: no tracer result -- run python scripts/s5a_02_tracer.py"
        if t["tracer_min"] < -1e-3 or t["tracer_max"] > 1 + 1e-3:
            return False, f"{name}: tracer outside 0-1 ({t['tracer_min']:.4f} to {t['tracer_max']:.4f})"
        if abs(t["tracer_balance"]) > 1e-3:
            return False, f"{name}: tracer not conserved (out - in = {100 * t['tracer_balance']:+.2f} % of what comes in)"
        info = load(RES / "runs" / name / "case_info.json")
        m = {k: v["m_kg_s"] for k, v in info["racks"].items()}
        m_r = sum(m.values())
        r_flux = sum(m[k] * t["recirc_tracer_by_rack"][k] for k in m) / m_r
        b_id = 1 - m_r * (1 - r_flux) / info["m_tiles_kg_s"]
        worst_id = max(worst_id, abs(b_id - t["bypass_tracer"]))
        if abs(b_id - t["bypass_tracer"]) > 0.005:
            return False, (f"{name}: bypass from the grilles {t['bypass_tracer']:.4f} but "
                           f"1 - m_rack (1 - r)/m_tiles = {b_id:.4f}: the tracer is inconsistent")
        phi_room = info["m_tiles_kg_s"] / m_r
        if phi_room < 1 and r_flux < 1 - phi_room - 1e-3:
            return False, f"{name}: mean recirculation {r_flux:.3f} below 1 - phi = {1 - phi_room:.3f}"
    return True, (f"tracer within 0-1 and conserved in every run; bypass identity holds to {worst_id:.4f}; "
                  "recirculation >= 1 - phi where phi < 1")


# ---------------------------------------------------------------- C6
def check_repeat(summary_path):
    rep = load(summary_path).get("repeatability_vs_stage4")
    if rep is None:
        return False, "no repeatability comparison (Stage 4 3D room or s5a_base missing)"
    if rep["rms_K"] > REPEAT_RMS_K:
        return False, (f"the repeated baseline differs from the Stage 4 3D room by {rep['rms_K']:.2f} K RMS "
                       f"(limit {REPEAT_RMS_K} K)")
    return True, (f"repeated baseline vs Stage 4 3D room: {rep['rms_K']:.2f} K RMS, {rep['max_K']:.2f} K at most "
                  f"over the 100 inlet bands (hottest {rep['inlet_max_s5a']:.2f} vs {rep['inlet_max_s4']:.2f} C)")


# ---------------------------------------------------------------- C8
OUTPUTS = ["results/stage5a/design_summary.json", "results/stage5a/run_plan.json",
           "paper/figures/fig_s5a_phi.png", "paper/figures/fig_s5a_inlets.png", "paper/figures/fig_s5a_tracer.png",
           "paper/figures/fig_s5a_containment.png", "paper/figures/fig_s5a_blank.png",
           "paper/figures/fig_s5a_hotrack.png",
           "paper/tables/tab_s5a_metrics.tex", "paper/tables/tab_s5a_tracer.tex", "paper/tables/tab_s5a_cost.tex"]
VIDEOS = ["V5_containment_phi0.9", "V6_missing_blanking_panels"]


def check_outputs(base_dir, video_dir, tex_path, bib_path):
    missing = [p for p in OUTPUTS if not (Path(base_dir) / p).exists()]
    if missing:
        return False, f"{len(missing)} output(s) missing, e.g. {missing[0]}"
    for v in VIDEOS:
        mp4, txt = Path(video_dir) / f"{v}.mp4", Path(video_dir) / f"{v}.txt"
        if not txt.exists():
            return False, f"caption {txt.name} missing"
        cap = txt.read_text(encoding="utf-8")
        for head in ("What we wanted to see", "What we expected and why", "What we got"):
            if head not in cap:
                return False, f"caption {txt.name} lacks the section '{head}'"
        if not mp4.exists() or mp4.stat().st_size < 50_000:
            return False, f"video {mp4.name} missing or empty"
    ok, ref_msg = s1.check_references(tex_path, bib_path)
    if not ok:
        return False, "references: " + ref_msg
    for name, func in [s4b.normal_run()[0], s4b.normal_run()[7]]:
        ok, msg = func()
        if not ok:
            return False, f"Stage 4b check {name} now fails: {msg}"
    return True, f"{len(OUTPUTS)} outputs and videos V5, V6 with full captions; {ref_msg}; Stage 4b C1 and C8 still pass"


# ---------------------------------------------------------------- runner
def normal_run():
    summ = RES / "design_summary.json"
    return [
        ("C1 case set-up", lambda: check_cases(CASES)),
        ("C2 runs finished", lambda: check_runs(summ, RES / "runs")),
        ("C3 runs settled", lambda: check_settled(summ)),
        ("C4 conservation", lambda: check_conservation(summ)),
        ("C5 tracer consistent", lambda: check_tracer(summ)),
        ("C6 repeatability", lambda: check_repeat(summ)),
        ("C7 cell order", lambda: s4.check_cell_orders([RES / "runs" / "s5a_hac", RES / "runs" / "s5a_blank"])),
        ("C8 outputs, videos, refs, Stage 4b", lambda: check_outputs(
            PROJECT_DIR, PROJECT_DIR / "supplementary" / "videos",
            PROJECT_DIR / "paper" / "main.tex", PROJECT_DIR / "paper" / "references.bib")),
    ]


def broken_run():
    c7 = RES / "runs" / "s5a_blank"

    def z_fastest(spec):
        from foam_case import BoxMesh

        class Swapped(BoxMesh):
            def cell_centres(self):
                pts = []
                for i, j, k in self.active:
                    ex = np.linspace(self.xs[i], self.xs[i + 1], self.nx[i] + 1)
                    ey = np.linspace(self.ys[j], self.ys[j + 1], self.ny[j] + 1)
                    ez = np.linspace(self.zs[k], self.zs[k + 1], self.nz[k] + 1)
                    xc, yc, zc = 0.5 * (ex[1:] + ex[:-1]), 0.5 * (ey[1:] + ey[:-1]), 0.5 * (ez[1:] + ez[:-1])
                    X, Y, Z = np.meshgrid(xc, yc, zc, indexing="ij")
                    pts.append(np.column_stack([X.ravel(), Y.ravel(), Z.ravel()]))
                return np.vstack(pts)
        return Swapped.from_spec(spec)

    return [
        ("C1 case set-up (containment case with tiles at phi = 1.0 instead of 1.1)",
         lambda: check_cases(BROKEN / "cases"), "x the baseline rack flow"),
        ("C2 runs finished (a run that crashed)",
         lambda: check_runs(BROKEN / "summary_crashed.json", BROKEN / "runs"), "solver_failed"),
        ("C3 runs settled (room mean still falling by 1 K)",
         lambda: check_settled(BROKEN / "summary_unsettled.json"), "between the halves"),
        ("C4 conservation (one rack's heat missing)",
         lambda: check_conservation(BROKEN / "summary_bad_energy.json"), "energy error"),
        ("C5 tracer (bypass read from the wrong grille)",
         lambda: check_tracer(BROKEN / "summary_bad_tracer.json"), "inconsistent"),
        ("C6 repeatability (baseline 1 K off)", lambda: check_repeat(BROKEN / "summary_bad_repeat.json"), "RMS"),
        ("C7 cell order (z-fastest numbering)",
         lambda: s4.check_cell_order(c7 / "polyMesh", c7 / "case_info.json", mesher=z_fastest), "ORDER"),
        ("C8 outputs (caption without 'What we got')", lambda: check_outputs(
            PROJECT_DIR, BROKEN / "videos", PROJECT_DIR / "paper" / "main.tex", PROJECT_DIR / "paper" / "references.bib"),
         "lacks the section 'What we got'"),
    ]


def main():
    demo = "--demo-broken" in sys.argv
    checks = broken_run() if demo else normal_run()
    print("=" * 78)
    print(" STAGE 5a CHECKS" + ("  --  DEMO WITH BROKEN INPUTS (each should FAIL)" if demo else ""))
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
    print(f" {results.count(False)} CHECK(S) FAILED -- fix before moving to Stage 5b")
    sys.exit(1)


if __name__ == "__main__":
    main()
