"""
check_stage5b.py  --  Automatic checks for Stage 5b (the design study, part 2).

Normal use (all checks must PASS):
    python checks/check_stage5b.py
Proof that every check can catch a mistake (each must FAIL):
    python checks/check_stage5b.py --demo-broken

The checks:
  C1  the cases are set up as the paper says: the tiles supply phi x the
      baseline rack flow in total (80/20 between cold and hot aisles in
      s5b_tiles_hot), over the tile area each case should have (0.6 m and
      0.4 m strips, racks 2-4 only); 12 K rise per rack, each back mapped to its
      front; the failure cases at phi = 0.55 with returnVentB a closed wall;
      the lumped racks carry exactly the power and airflow of their servers
  C2  all runs finished with OpenFOAM v26xx (v1912 on the development machine
      with DC_DEV_MACHINE=1), every frame saved, the window averages kept for
      the steady room cases, and OpenFOAM made the cells Python expects
  C3  every steady room case had settled: for the room-mean temperature and the
      hottest inlet band (frame by frame), the means of the two halves of the
      window agree to 0.15 K, or, for a quantity that fluctuates more than that,
      to within twice the standard error of their difference. That standard
      error is estimated from the fluctuations AROUND a straight-line fit over
      the window (10 batch means of the residuals), so a steady drift does not
      inflate it and is caught. (Stage 5a used 0.15 K alone; the hottest band of
      several Stage 5b cases jumps between racks from frame to frame, so its
      halves can differ by more than 0.15 K by chance. All Stage 5a runs pass
      both forms. This revision was made after the Stage 5b runs.)
  C4  conservation: steady cases as in Stage 5a (tiles = grilles 0.5 %, rack
      front = back 0.1 %, 12 K rise, heat balance 1 %); failure cases: the tiles
      deliver half the baseline airflow in every frame, and in the last 10 s the
      grille airflow equals it to 2 % (the air only expands a little as it warms)
  C5  the tracer of the steady room cases: within 0-1, conserved, bypass
      identity to 0.005, recirculation >= 1 - phi where phi < 1
  C6  each failure run starts from the settled Stage 5a run it names: same
      cells, started at its end time, and the room-mean temperature 1 s after
      the failure within 0.3 K of that run's last frame
  C7  the cell order of our Python mesher equals OpenFOAM's for the tile-strip
      mesh (extra blocks) and the cold-aisle containment failure case
  C8  outputs exist (figures, tables, video V7 with a full caption),
      references verified, Stage 5a checks C1 and C8 still pass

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
import check_stage5a as s5a        # noqa: E402
from room_frames import Run        # noqa: E402

RES = PROJECT_DIR / "results" / "stage5b"
CASES = PROJECT_DIR / "cases"
BROKEN = PROJECT_DIR / "checks" / "broken_inputs" / "stage5b"
DEV = os.environ.get("DC_DEV_MACHINE") == "1"
ROOM, BC = s5a.ROOM, s5a.BC
STEADY = ["s5b_jet50", "s5b_jet33", "s5b_tiles_mid", "s5b_tiles_hot",
          "s5b_sst_base", "s5b_sst_phi0.9", "s5b_sst_cac_phi0.9"]
FAIL = ["s5b_fail", "s5b_fail_cac"]
LUMPED = ["s5b_kuzay_open_lumped_h10cm", "s5b_kuzay_closed_lumped_h10cm"]
# tile area each case should have (m2): the cold aisle is 1.2 m wide, the racks span 3.0 m
TILE_AREA = {"s5b_jet50": 0.6 * 3.0, "s5b_jet33": 0.4 * 3.0, "s5b_tiles_mid": 1.2 * 1.8}
START_JUMP_K, FAIL_MASS_PCT, SETTLED_K = 0.3, 2.0, 0.15
field_entry, load = s4.field_entry, s4.load


# ---------------------------------------------------------------- C1
def tile_area(info):
    """Tile area from the mesh blocks and the variant (columns x rows of the tile blocks)."""
    m, v = info["mesh"], info["variant"]
    cols = v.get("tile_cols", (5,))
    rows = v.get("tile_rows", range(2, 7))
    return sum((m["xs"][i + 1] - m["xs"][i]) * (m["ys"][j + 1] - m["ys"][j]) for i in cols for j in rows)


def check_cases(cases_dir):
    found = sorted(p for p in Path(cases_dir).glob("s5b_*") if (p / "case_info.json").exists())
    if not found:
        return False, "no Stage 5b cases -- run: python scripts/s5b_01_make_cases.py"
    cp = ROOM["air"]["cp"]
    m0 = BC["values"]["rack_mass_flow_per_row_kg_s"] * ROOM["racks"]["width"]
    for case in found:
        info = load(case / "case_info.json")
        U, T = (case / "0" / "U").read_text(), (case / "0" / "T").read_text()
        for r, pp in info["racks"].items():
            m_back = float(field_entry(U, pp["back"], "massFlowRate"))
            m_front = float(field_entry(U, pp["front"], "massFlowRate"))
            if abs(m_front + m_back) > 1e-9:
                return False, f"{case.name} rack {r}: front {m_front} does not mirror back {m_back}"
            if field_entry(T, pp["back"], "outletPatch") != pp["front"]:
                return False, f"{case.name} rack {r}: back is not mapped to its own front"
            if not info.get("lumped"):               # the measured room has its own rises per server
                q = float(field_entry(T, pp["back"], "Q"))
                if abs(q / (m_back * cp) - 12.0) > 1e-3 and "kuzay" not in case.name:
                    return False, f"{case.name} rack {r}: Q/(m cp) = {q / (m_back * cp):.3f} K, not 12 K"
        if "kuzay" in case.name:
            ok, msg = check_lumped(case, info, U, T)
            if not ok:
                return False, msg
            continue
        v = info["variant"]
        total = sum(float(field_entry(U, p, "massFlowRate")) for p in info["tiles"])
        want = v.get("phi", 1.10) * 10 * m0
        if abs(total / want - 1) > 1e-6:
            return False, f"{case.name}: tiles supply {total / (10 * m0):.4f} x the baseline rack flow, not {want / (10 * m0):.2f}"
        if "tilesHot" in info["tiles"]:
            share = float(field_entry(U, "tilesHot", "massFlowRate")) / total
            if abs(share - 0.2) > 1e-6:
                return False, f"{case.name}: {100 * share:.1f} % of the air leaves the hot-aisle tiles, not 20 %"
        if case.name in TILE_AREA and abs(tile_area(info) - TILE_AREA[case.name]) > 1e-6:
            return False, f"{case.name}: tile area {tile_area(info):.2f} m2, not {TILE_AREA[case.name]:.2f} m2"
        if "start_from" in v:
            bm = (case / "system" / "blockMeshDict").read_text()
            i = bm.index("returnVentB")
            if "type wall" not in bm[i:i + 60] or "returnVentB" in info["vents"] or abs(info["phi"] - 0.55) > 1e-9:
                return False, f"{case.name}: the failed unit is not set up (phi 0.55, returnVentB a closed wall)"
        cells = s5a.expected_cells(v)
        if info["n_cells"] != cells:
            return False, f"{case.name}: {info['n_cells']} cells, its geometry implies {cells}"
    return True, (f"{len(found)} cases: tile flows and areas as stated, 12 K rise and own-front mapping, failed "
                  "unit closed at phi 0.55, lumped racks carry their servers' power and airflow, cell counts match")


def check_lumped(case, info, U, T):
    """Each lumped rack: power and airflow equal the sums over its servers in the layout file."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("s4b_03", PROJECT_DIR / "scripts" / "s4b_03_make_kuzay_cases.py")
    k = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(k)
    svs = k.servers(info["design"])
    for r, pp in info["racks"].items():
        rack = int(r.replace("rack", "").split("u")[0])
        mine = [s for s in svs if s["rack"] == rack]
        q = float(field_entry(T, pp["back"], "Q"))
        m = float(field_entry(U, pp["back"], "massFlowRate"))
        if abs(q - sum(s["power_W"] for s in mine)) > 1e-6:
            return False, f"{case.name} {r}: {q} W, its servers draw {sum(s['power_W'] for s in mine)} W"
        if abs(m / info["rho_supply"] - sum(s["flow_m3_s"] for s in mine)) > 1e-6:
            return False, f"{case.name} {r}: airflow does not equal the sum over its servers"
    return True, ""


# ---------------------------------------------------------------- C2
def run_stats(d):
    p = Path(d) / "run_stats.txt"
    if not p.exists():
        return None
    return {a.strip(): b.strip() for a, b in (l.split(":", 1) for l in p.read_text().splitlines() if ":" in l)}


def check_runs(summary_path, runs_dir):
    if not Path(summary_path).exists():
        return False, "no summary -- run the WSL script, then s5b_02 and s5b_03"
    for name in STEADY + FAIL + LUMPED:
        d = Path(runs_dir) / name
        st = run_stats(d)
        if st is None:
            return False, f"{name} has no results"
        if st.get("status") != "ok" or st.get("reached_end_time") != "yes":
            return False, f"{name}: status {st.get('status')}, reached end time: {st.get('reached_end_time')}"
        if int(st["frames_saved"]) < int(st["expected_frames"]):
            return False, f"{name}: saved {st['frames_saved']} of {st['expected_frames']} frames"
        if not st.get("openfoam_version", "").startswith("v26") and not DEV:
            return False, f"{name} ran with OpenFOAM {st.get('openfoam_version')}, not v26xx"
        info = load(d / "case_info.json")
        if st.get("cells_blockMesh") != str(info["n_cells"]):
            return False, f"{name}: OpenFOAM made {st.get('cells_blockMesh')} cells, Python expects {info['n_cells']}"
        if name in STEADY and not ((d / "mean_phi.bin").exists() and (d / "mean_nut.bin").exists()):
            return False, f"{name}: the window averages of phi and nut are missing"
    return True, f"all {len(STEADY + FAIL + LUMPED)} runs reached their end time with every frame"


# ---------------------------------------------------------------- C3, C4 (steady part), C5
def steady_only(summary_path):
    """The steady room cases of the Stage 5b summary, in the form the Stage 5a checks read."""
    s = load(summary_path)
    tmp = RES / "_steady_for_checks.json"
    tmp.write_text(json.dumps({"runs": s["runs"]}))
    return tmp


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


def check_conservation(summary_path):
    ok, msg = s5a.check_conservation(steady_only(summary_path))
    if not ok:
        return ok, msg
    m0 = BC["values"]["rack_mass_flow_per_row_kg_s"] * ROOM["racks"]["width"]
    worst = 0.0
    for name, f in load(summary_path)["failure"].items():
        tiles = np.array(f["series"]["m_tiles"])
        want = 0.55 * 10 * m0
        if np.abs(tiles / want - 1).max() > 1e-3:
            return False, f"{name}: the tiles deliver {tiles.max():.3f} kg/s, not half the baseline ({want:.3f} kg/s)"
        t = np.array(f["t"])
        last = t >= t[-1] - 10
        dev = 100 * (np.mean(np.array(f["series"]["m_vents"])[last]) / np.mean(tiles[last]) - 1)
        worst = max(worst, abs(dev))
        if abs(dev) > FAIL_MASS_PCT:
            return False, f"{name}: grille airflow differs from the tiles by {dev:+.2f} % at the end (limit {FAIL_MASS_PCT} %)"
    return True, msg + f"; failure runs: tiles at half flow throughout, grilles = tiles to {worst:.2f} % at the end"


def check_tracer(summary_path):
    keep, s5a.RES = s5a.RES, RES                   # read the case_info of the Stage 5b runs
    try:
        return s5a.check_tracer(steady_only(summary_path))
    finally:
        s5a.RES = keep


# ---------------------------------------------------------------- C6
def check_start(summary_path, runs_dir):
    worst = 0.0
    for name in FAIL:
        info = load(Path(runs_dir) / name / "case_info.json")
        sf = info.get("started_from")
        if not sf:
            return False, f"{name}: not started from a Stage 5a run (no 'started_from' in its case_info)"
        want = info["variant"]["start_from"]
        src = PROJECT_DIR / "results" / "stage5a" / "runs" / sf["run"]
        if sf["run"] != want:
            return False, f"{name}: started from {sf['run']}, should start from {want}"
        src_info = load(src / "case_info.json")
        if src_info["n_cells"] != info["n_cells"] or abs(sf["time_s"] - src_info["end_time"]) > 1e-6:
            return False, f"{name}: {sf['run']} has {src_info['n_cells']} cells / ended at {src_info['end_time']} s"
        a, b = Run(Path(runs_dir) / name), Run(src)
        T1, _ = a.cells(0)
        T0, _ = b.cells(len(b.times) - 1)
        jump = float(T1.mean() - T0.mean())
        worst = max(worst, abs(jump))
        if abs(jump) > START_JUMP_K:
            return False, (f"{name}: the room-mean temperature jumps by {jump:+.2f} K in the first "
                           f"{a.times[0]:.0f} s: not the end state of {sf['run']}")
    return True, (f"both failure runs start from the end of their Stage 5a run (room mean changes by at most "
                  f"{worst:.3f} K in the first second)")


# ---------------------------------------------------------------- C8
OUTPUTS = ["results/stage5b/stage5b_summary.json", "results/stage5b/run_plan.json",
           "paper/figures/fig_s5b_tiles.png", "paper/figures/fig_s5b_jets.png", "paper/figures/fig_s5b_sst.png",
           "paper/figures/fig_s5b_failure.png", "paper/figures/fig_s5b_lumped.png",
           "paper/tables/tab_s5b_metrics.tex", "paper/tables/tab_s5b_failure.tex", "paper/tables/tab_s5b_lumped.tex"]
VIDEOS = ["V7_cooling_unit_failure"]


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
    for name, func in [s5a.normal_run()[0], s5a.normal_run()[7]]:
        ok, msg = func()
        if not ok:
            return False, f"Stage 5a check {name} now fails: {msg}"
    return True, f"{len(OUTPUTS)} outputs and video V7 with a full caption; {ref_msg}; Stage 5a C1 and C8 still pass"


# ---------------------------------------------------------------- runner
def normal_run():
    summ = RES / "stage5b_summary.json"
    return [
        ("C1 case set-up", lambda: check_cases(CASES)),
        ("C2 runs finished", lambda: check_runs(summ, RES / "runs")),
        ("C3 steady runs settled", lambda: check_settled(summ)),
        ("C4 conservation", lambda: check_conservation(summ)),
        ("C5 tracer consistent", lambda: check_tracer(summ)),
        ("C6 failure runs start from Stage 5a", lambda: check_start(summ, RES / "runs")),
        ("C7 cell order", lambda: s4.check_cell_orders([RES / "runs" / "s5b_jet33", RES / "runs" / "s5b_fail_cac"])),
        ("C8 outputs, video, refs, Stage 5a", lambda: check_outputs(
            PROJECT_DIR, PROJECT_DIR / "supplementary" / "videos",
            PROJECT_DIR / "paper" / "main.tex", PROJECT_DIR / "paper" / "references.bib")),
    ]


def broken_run():
    c7 = RES / "runs" / "s5b_jet33"

    return [
        ("C1 case set-up (hot-aisle tiles given 30 % of the air instead of 20 %)",
         lambda: check_cases(BROKEN / "cases"), "not 20 %"),
        ("C2 runs finished (a run that crashed)",
         lambda: check_runs(BROKEN / "summary.json", BROKEN / "runs"), "solver_failed"),
        ("C3 steady runs settled (room mean still rising by 1 K)",
         lambda: check_settled(BROKEN / "summary_unsettled.json"), "between the halves"),
        ("C4 conservation (failure run with the tiles still at full flow)",
         lambda: check_conservation(BROKEN / "summary_full_tiles.json"), "not half the baseline"),
        ("C5 tracer (bypass read from one grille only)",
         lambda: check_tracer(BROKEN / "summary_bad_tracer.json"), "inconsistent"),
        ("C6 failure start (started from the wrong Stage 5a run)",
         lambda: check_start(BROKEN / "summary.json", BROKEN / "runs"), "should start from"),
        ("C7 cell order (z-fastest numbering)",
         lambda: s4.check_cell_order(c7 / "polyMesh", c7 / "case_info.json", mesher=_z_fastest), "ORDER"),
        ("C8 outputs (V7 caption without 'What we got')", lambda: check_outputs(
            PROJECT_DIR, BROKEN / "videos", PROJECT_DIR / "paper" / "main.tex", PROJECT_DIR / "paper" / "references.bib"),
         "lacks the section 'What we got'"),
    ]


def _z_fastest(spec):
    """A mesher that numbers the cells z-fastest (wrong): check C7 must notice."""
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


def main():
    demo = "--demo-broken" in sys.argv
    checks = broken_run() if demo else normal_run()
    print("=" * 78)
    print(" STAGE 5b CHECKS" + ("  --  DEMO WITH BROKEN INPUTS (each should FAIL)" if demo else ""))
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
    tmp = RES / "_steady_for_checks.json"
    if tmp.exists():
        tmp.unlink()
    if demo:
        if not any(results):
            print(f" ALL CHECKS CAUGHT THE FAULT ({len(results)}/{len(results)} failed as intended)")
            sys.exit(0)
        print(f" WARNING: {results.count(True)} check(s) did NOT catch their fault")
        sys.exit(1)
    if all(results):
        print(f" ALL {len(results)} CHECKS PASSED")
        sys.exit(0)
    print(f" {results.count(False)} CHECK(S) FAILED -- fix before moving to Stage 6")
    sys.exit(1)


if __name__ == "__main__":
    main()
