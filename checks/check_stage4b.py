"""
check_stage4b.py  --  Automatic checks for Stage 4b (comparison with the
measured data centre of Kuzay et al. 2022).

Normal use (all checks must PASS):
    python checks/check_stage4b.py
Proof that every check can catch a mistake (each must FAIL):
    python checks/check_stage4b.py --demo-broken

The checks:
  C1  the cases are set up as the paper says: every loaded server of the
      layout file has its own front/back pair with its listed power and air
      flow, over its own slots of its own rack, its back mapped to its own
      front; the cooler supplies 0.812 m3/s;
      the door is in the "closed" cases only; and the simplified geometry in
      config/kuzay_room.json agrees with the geometry extracted from the
      authors' mesh to within 2 cm
  C2  all Stage 4b runs finished (reached their end time) with OpenFOAM
      v26xx (on the development machine, v1912 with DC_DEV_MACHINE=1), saved
      every frame, and OpenFOAM made the cells Python expects
  C3  the runs had settled: in every run the two halves of the averaging
      window agree (mean exhaust and room-mean temperature, 0.2 K), and in
      the 800 s window run the mean exhaust over 150-300 s (the window used)
      equals that over 400-800 s to 0.2 K (so the window starts late enough)
  C4  conservation in every run: cooler supply = return (0.5 %), server
      front = back (0.1 %), server rise = power / (m cp) (0.05 K), heat
      carried away by the cooler = server heat (1 %)
  C5  the measured means are recomputed from the raw logs with separate
      code (regular expressions instead of the Python parser), and the
      comparison numbers (bias, RMS error, RMS error relative to the return)
      are recomputed from the CSV of measurements and the model profiles
  C6  the mesh is good enough for what we conclude: at the sensors the RMS
      difference between the 10 cm and 5 cm meshes is smaller than the RMS
      difference between the 5 cm model and the measurements (rule fixed
      before the runs, notes/stage4b_development_runs.md)
  C7  the cell order assumed by our Python mesher equals the order of the
      mesh OpenFOAM built (the 10 cm door-open room)
  C8  outputs exist (figures, tables, video V4 with a caption stating what we
      wanted, expected and got), references verified, Stage 4 checks C1 and
      C8 still pass

Run time: about 20 seconds.
Developer note: as before, results from a non-v26xx OpenFOAM are only
accepted when the environment variable DC_DEV_MACHINE=1 is set.
"""

import csv
import json
import os
import re
import sys
from pathlib import Path

import numpy as np

PROJECT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_DIR / "checks"))
sys.path.insert(0, str(PROJECT_DIR / "src"))
import check_stage1 as s1          # noqa: E402
import check_stage4 as s4          # noqa: E402

RES = PROJECT_DIR / "results" / "stage4b"
CASES = PROJECT_DIR / "cases"
RAW = PROJECT_DIR / "data" / "kuzay2022" / "raw"
BROKEN = PROJECT_DIR / "checks" / "broken_inputs" / "stage4b"
DEV = os.environ.get("DC_DEV_MACHINE") == "1"
GEOM = json.loads((PROJECT_DIR / "config" / "kuzay_room.json").read_text())
CP = json.loads((PROJECT_DIR / "config" / "room_baseline.json").read_text())["air"]["cp"]

RUNS = ["s4b_open_h5cm_realizableKE", "s4b_closed_h5cm_realizableKE", "s4b_open_h10cm_realizableKE",
        "s4b_closed_h10cm_realizableKE", "s4b_open_h10cm_kOmegaSST", "s4b_open_h10cm_window"]
# Limits (explained in the paper)
GEOM_M = 0.02               # config geometry vs geometry extracted from their mesh
SETTLED_K = 0.2             # halves of the window; window run 150-300 s vs 400-800 s
MASS_PCT = 0.5
SERVER_PCT = 0.1
RISE_K = 0.05
ENERGY_PCT = 1.0
field_entry = s4.field_entry
load = s4.load


def layout(design):
    with open(RAW / f"layout_{'previous' if design == 'open' else 'retrofitted'}Design.csv") as f:
        return [r for r in csv.DictReader(f) if float(r["pwrConsumption"]) > 0]


# ---------------------------------------------------------------- C1
def patch_boxes(blockmesh_dict):
    """{patch: (min corner, max corner)} of every patch in a blockMeshDict."""
    text = Path(blockmesh_dict).read_text()
    vblock = text[text.index("vertices"):text.index("blocks")]
    verts = np.array(re.findall(r"\(([-0-9.eE+]+) ([-0-9.eE+]+) ([-0-9.eE+]+)\)", vblock), float)
    out = {}
    bblock = text[text.index("boundary"):]
    for m in re.finditer(r"\n    (\w+)\n    \{.*?faces\s*\((.*?)\n        \);", bblock, re.S):
        ids = [int(i) for i in re.findall(r"\d+", m.group(2))]
        pts = verts[ids]
        out[m.group(1)] = (pts.min(0), pts.max(0))
    return out


def slot_bottom(s):
    return GEOM["rack_row"]["slot1_bottom_z"] + (s - 1) * GEOM["rack_row"]["u_height"]


def check_geometry(extracted_path):
    e = load(extracted_path)
    pairs = [("room length x", GEOM["room"]["length_x"], e["room_max"][0] - e["room_min"][0]),
             ("room width y", GEOM["room"]["width_y"], e["room_max"][1] - e["room_min"][1]),
             ("room height z", GEOM["room"]["height_z"], e["room_max"][2] - e["room_min"][2]),
             ("platform height", GEOM["platform"]["height"], e["platform_top_z"]),
             ("platform end (middle of the ramp)", GEOM["platform"]["x_end"],
              0.5 * (e["platform_last_x"] + e["low_floor_first_x"])),
             ("cooler x start", GEOM["cooler"]["x"][0], e["cooler_return"]["min"][0]),
             ("cooler x end", GEOM["cooler"]["x"][1], e["cooler_return"]["max"][0]),
             ("cooler supply bottom", GEOM["cooler"]["supply_z"][0], e["cooler_supply"]["min"][2]),
             ("cooler return bottom", GEOM["cooler"]["return_z"][0], e["cooler_return"]["min"][2]),
             ("cooler top", GEOM["cooler"]["supply_z"][1], e["cooler_supply"]["max"][2]),
             ("rack 3 x start", GEOM["racks_x"]["rack3"][0], e["rack3_x"][0]),
             ("rack 3 x end", GEOM["racks_x"]["rack3"][1], e["rack3_x"][1]),
             ("slot 27 bottom", GEOM["rack_row"]["slot1_bottom_z"] + 26 * GEOM["rack_row"]["u_height"],
              e["rack3_slot27_bottom_z"]),
             ("slot 42 bottom", GEOM["rack_row"]["slot1_bottom_z"] + 41 * GEOM["rack_row"]["u_height"],
              e["rack1_slot42_bottom_z"])]
    worst = max(abs(a - b) for _, a, b in pairs)
    for name, a, b in pairs:
        if abs(a - b) > GEOM_M:
            return False, f"geometry: {name} is {a:.3f} m in config/kuzay_room.json, {b:.3f} m in their mesh"
    door = e["door_faces"]["retrofittedDesign"]
    if door["area_m2"] < 10 * e["door_faces"]["previousDesign"]["area_m2"]:
        return False, "geometry: their meshes do not differ by a door at the end of the hot aisle"
    # Their door with its frame spans x' 2.81-3.20; our one-cell door must lie inside that span
    if not (door["x"][0] <= GEOM["door"]["x"][0] and GEOM["door"]["x"][1] <= door["x"][1]):
        return False, f"geometry: our door x' {GEOM['door']['x']} is outside theirs {door['x']}"
    return True, f"{len(pairs)} dimensions agree with their mesh to {100 * worst:.1f} cm, door inside theirs"


def check_cases(cases_dir, extracted_path):
    found = sorted(p for p in Path(cases_dir).glob("s4b_*") if (p / "case_info.json").exists())
    if not found:
        return False, "no Stage 4b cases -- run: python scripts/s4b_03_make_kuzay_cases.py"
    for case in found:
        info = load(case / "case_info.json")
        U, T = (case / "0" / "U").read_text(), (case / "0" / "T").read_text()
        rho = info["rho_supply"]
        listed = {f"rack{r['Rack']}u{r['First Row']}": (float(r["pwrConsumption"]), float(r["Q"]))
                  for r in layout(info["design"])}
        if set(listed) != set(info["racks"]):
            return False, f"{case.name}: servers {sorted(info['racks'])} differ from the layout file {sorted(listed)}"
        for s, pp in info["racks"].items():
            m_back = float(field_entry(U, pp["back"], "massFlowRate"))
            m_front = float(field_entry(U, pp["front"], "massFlowRate"))
            q = float(field_entry(T, pp["back"], "Q"))
            if abs(m_front + m_back) > 1e-9:
                return False, f"{case.name} {s}: front {m_front} does not mirror back {m_back}"
            if abs(q - listed[s][0]) > 1e-6:
                return False, f"{case.name} {s}: heat {q} W, layout file lists {listed[s][0]} W"
            if abs(m_back - rho * listed[s][1]) > 1e-6:
                return False, f"{case.name} {s}: mass flow {m_back:.5f} kg/s, layout file gives {rho * listed[s][1]:.5f}"
            if field_entry(T, pp["back"], "outletPatch") != pp["front"]:
                return False, f"{case.name} {s}: back is not mapped to its own front"
        # Where every server's patches are: its own slots, its own rack, the right faces
        boxes = patch_boxes(case / "system" / "blockMeshDict")
        for sv in info["servers"]:
            rx = GEOM["racks_x"][f"rack{sv['rack']}"]
            want_z = (slot_bottom(sv["first"]), slot_bottom(sv["first"] + sv["height"]))
            for side, y in (("Front", GEOM["rack_row"]["y_front"]), ("Back", GEOM["rack_row"]["y_back"])):
                lo, hi = boxes[sv["name"] + side]
                if (abs(lo[2] - want_z[0]) > 1e-4 or abs(hi[2] - want_z[1]) > 1e-4 or abs(lo[0] - rx[0]) > 1e-4
                        or abs(hi[0] - rx[1]) > 1e-4 or abs(lo[1] - y) > 1e-4 or abs(hi[1] - y) > 1e-4):
                    return False, (f"{case.name} {sv['name']}{side}: patch at x {lo[0]:.3f}-{hi[0]:.3f}, "
                                   f"z {lo[2]:.4f}-{hi[2]:.4f}; its slots are at z {want_z[0]:.4f}-{want_z[1]:.4f}")
        m_c = float(field_entry(U, "coolerSupply", "massFlowRate"))
        if abs(m_c / rho - GEOM["cooler"]["flow_m3_s"]) > 1e-6:
            return False, f"{case.name}: the cooler supplies {m_c / rho:.4f} m3/s, not {GEOM['cooler']['flow_m3_s']:.4f}"
        has_door = "    door\n" in (case / "system" / "blockMeshDict").read_text()
        if has_door != (info["design"] == "closed"):
            return False, f"{case.name}: door {'present' if has_door else 'absent'} in a door-{info['design']} case"
    ok, msg = check_geometry(extracted_path)
    if not ok:
        return False, msg
    return True, (f"{len(found)} cases: servers, powers, flows and slot positions as in the layout files, backs "
                  f"mapped to their fronts, cooler 0.812 m3/s, door only when closed; {msg}")


# ---------------------------------------------------------------- C2
def check_runs(summary_path, runs_dir):
    if not Path(summary_path).exists():
        return False, "no summary -- run the WSL script, then python scripts/s4b_04_analyse_kuzay.py"
    summ = load(summary_path)["runs"]
    for name in RUNS:
        st_path = Path(runs_dir) / name / "run_stats.txt"
        if name not in summ or not st_path.exists():
            return False, f"{name} has no results"
        st = {k.strip(): v.strip() for k, v in (l.split(":", 1) for l in st_path.read_text().splitlines() if ":" in l)}
        if st.get("status") != "ok" or st.get("reached_end_time") != "yes":
            return False, f"{name}: status {st.get('status')}, reached end time: {st.get('reached_end_time')}"
        if int(st["frames_saved"]) < int(st["expected_frames"]):
            return False, f"{name}: saved {st['frames_saved']} of {st['expected_frames']} frames"
        if not st.get("openfoam_version", "").startswith("v26") and not DEV:
            return False, f"{name} ran with OpenFOAM {st.get('openfoam_version')}, not v26xx"
        if st.get("cells_blockMesh") != str(summ[name]["cost"]["cells"]):
            return False, f"{name}: OpenFOAM made {st.get('cells_blockMesh')} cells, Python expects {summ[name]['cost']['cells']}"
        if summ[name]["frames_in_window"] < 50:
            return False, f"{name}: only {summ[name]['frames_in_window']} frames in the averaging window"
    return True, f"all {len(RUNS)} runs reached their end time with every frame; cell counts agree"


# ---------------------------------------------------------------- C3
def check_settled(summary_path):
    s = load(summary_path)
    worst = 0.0
    for name, r in s["runs"].items():
        if "window" in name:
            continue
        for key in ("exhaust_mean", "T_room"):
            d = r["time_stats"][key]["half_diff"]
            worst = max(worst, abs(d))
            if abs(d) > SETTLED_K:
                return False, f"{name}: {key} changes by {d:+.3f} K between the halves of the window"
    w = s["series"].get("s4b_open_h10cm_window")
    if w is None:
        return False, "the 800 s window run is missing"
    t, e = np.array(w["t"]), np.array(w["exhaust_mean"])
    early, late = e[(t >= 150) & (t <= 300)].mean(), e[t > 400].mean()
    if abs(late - early) > SETTLED_K:
        return False, (f"window run: mean exhaust {early:.2f} C over 150-300 s but {late:.2f} C over 400-800 s "
                       f"(differ by {late - early:+.2f} K, limit {SETTLED_K} K)")
    return True, (f"halves of every window agree to {worst:.3f} K; window run: 150-300 s and 400-800 s "
                  f"differ by {late - early:+.3f} K (limit {SETTLED_K} K)")


# ---------------------------------------------------------------- C4
def check_conservation(summary_path):
    summ = load(summary_path)["runs"]
    worst = {"mass": 0.0, "server": 0.0, "rise": 0.0, "energy": 0.0}
    for name, r in summ.items():
        c = r["checks"]
        if "window" in name:
            # averaged from t = 0: the room is still warming up early on, so heat is
            # stored in the air and the steady energy balance does not apply
            c = dict(c, energy_balance_pct=0.0)
        tests = (("mass", c["mass_supply_vs_return_pct"], MASS_PCT, "%"),
                 ("server", c["server_front_vs_back_pct"], SERVER_PCT, "%"),
                 ("rise", c["server_rise_error_K"], RISE_K, "K"),
                 ("energy", c["energy_balance_pct"], ENERGY_PCT, "%"))
        for key, val, lim, unit in tests:
            worst[key] = max(worst[key], abs(val))
            if abs(val) > lim:
                return False, f"{name}: {key} error {val:+.3f} {unit} (limit {lim} {unit})"
    return True, (f"worst errors: mass {worst['mass']:.3f} %, server flows {worst['server']:.3f} %, "
                  f"server rise {worst['rise']:.3f} K, energy {worst['energy']:.2f} %")


# ---------------------------------------------------------------- C5
def raw_mean(path, slot):
    """2-hour mean of one exhaust sensor, read with a regular expression
    (independent of the parser in s4b_01)."""
    pat = re.compile(r"'Temperature \(Cabin 3 - Back - ?" + str(slot) + r"U\)': ([-0-9.]+)")
    vals = [float(m.group(1)) for line in Path(path).read_text().splitlines() for m in pat.finditer(line)]
    return float(np.mean(vals)), len(vals)


def check_comparison(summary_path, measured_csv):
    with open(measured_csv) as f:
        rows = list(csv.DictReader(f))
    meas = {(r["design"], int(r["slot_U"])): float(r["mean_C"]) for r in rows}
    # (a) the measured means, from the raw logs, by different code
    for design, tag in (("open", "opened"), ("closed", "closed")):
        for slot in GEOM["sensors"]["slots_U"]:
            m, n = raw_mean(RAW / f"netbotz_sensor_values_door_{tag}_temperature.txt", slot)
            if n < 100 or abs(m - meas[(design, slot)]) > 1e-3:
                return False, f"measured {design} {slot}U: CSV {meas[(design, slot)]:.3f} C, raw log gives {m:.3f} C"
    # (b) the comparison numbers
    s = load(summary_path)
    mjson = load(RES / "measurements.json")
    for name, c in s["comparison"].items():
        r = s["runs"][name]
        d = r["design"]
        m = np.array([meas[(d, u)] for u in GEOM["sensors"]["slots_U"]])
        e = np.array(r["profile_C"]) - m
        er = (np.array(r["profile_C"]) - r["T_return_C"]) - (m - mjson["designs"][d]["cooler"]["return_C"])
        for key, mine in (("bias_K", e.mean()), ("rmse_K", np.sqrt(np.mean(e ** 2))),
                          ("rel_rmse_K", np.sqrt(np.mean(er ** 2)))):
            # 1e-3 K: the CSV holds the measured means to 0.001 K
            if abs(mine - c[key]) > 1e-3:
                return False, f"{name}: {key} saved {c[key]:.4f}, recomputed {mine:.4f}"
    return True, (f"24 measured means recomputed from the raw logs; bias, RMS and relative RMS recomputed "
                  f"for {len(s['comparison'])} runs and match")


# ---------------------------------------------------------------- C6
def check_mesh(summary_path):
    s = load(summary_path)
    msgs = []
    for d in ("open", "closed"):
        fine, coarse = f"s4b_{d}_h5cm_realizableKE", f"s4b_{d}_h10cm_realizableKE"
        if fine not in s["runs"] or coarse not in s["runs"]:
            return False, f"mesh pair for door {d} incomplete"
        dm = np.array(s["runs"][coarse]["profile_C"]) - np.array(s["runs"][fine]["profile_C"])
        mesh_rms = float(np.sqrt(np.mean(dm ** 2)))
        model_rms = s["comparison"][fine]["rmse_K"]
        if mesh_rms >= model_rms:
            return False, (f"door {d}: the meshes differ by {mesh_rms:.2f} K RMS at the sensors, as much as the "
                           f"model differs from the measurements ({model_rms:.2f} K): the comparison is not mesh-independent")
        msgs.append(f"door {d}: mesh {mesh_rms:.2f} K RMS < model-measurement {model_rms:.2f} K")
    return True, "; ".join(msgs)


# ---------------------------------------------------------------- C8
OUTPUTS = ["results/stage4b/kuzay_summary.json", "results/stage4b/measurements.json",
           "results/stage4b/run_plan.json", "results/stage4b/kuzay_geometry_extracted.json",
           "data/kuzay2022/measured_exhaust_rack3.csv", "data/kuzay2022/measured_cooler.csv",
           "paper/figures/fig_s4b_profiles.png", "paper/figures/fig_s4b_fields.png",
           "paper/figures/fig_s4b_window.png",
           "paper/tables/tab_s4b_profile.tex", "paper/tables/tab_s4b_summary.tex", "paper/tables/tab_s4b_cost.tex"]
VIDEOS = ["V4_hot_aisle_door_rack3"]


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
    for name, func in [s4.normal_run()[0], s4.normal_run()[7]]:
        ok, msg = func()
        if not ok:
            return False, f"Stage 4 check {name} now fails: {msg}"
    return True, f"{len(OUTPUTS)} outputs and video V4 with full caption; {ref_msg}; Stage 4 C1 and C8 still pass"


# ---------------------------------------------------------------- runner
def normal_run():
    summ = RES / "kuzay_summary.json"
    c7 = RES / "runs" / "s4b_open_h10cm_realizableKE"
    return [
        ("C1 case set-up and geometry", lambda: check_cases(CASES, RES / "kuzay_geometry_extracted.json")),
        ("C2 runs finished", lambda: check_runs(summ, RES / "runs")),
        ("C3 runs settled", lambda: check_settled(summ)),
        ("C4 conservation", lambda: check_conservation(summ)),
        ("C5 measurements and comparison recomputed",
         lambda: check_comparison(summ, PROJECT_DIR / "data" / "kuzay2022" / "measured_exhaust_rack3.csv")),
        ("C6 mesh good enough", lambda: check_mesh(summ)),
        ("C7 cell order", lambda: s4.check_cell_order(c7 / "polyMesh", c7 / "case_info.json")),
        ("C8 outputs, video, refs, Stage 4", lambda: check_outputs(
            PROJECT_DIR, PROJECT_DIR / "supplementary" / "videos",
            PROJECT_DIR / "paper" / "main.tex", PROJECT_DIR / "paper" / "references.bib")),
    ]


def broken_run():
    c7 = RES / "runs" / "s4b_open_h10cm_realizableKE"

    def z_fastest(spec):
        """The Python mesher with one slip: cells numbered z-fastest instead of x-fastest."""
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
        ("C1 case set-up (server heat doubled)",
         lambda: check_cases(BROKEN / "cases", RES / "kuzay_geometry_extracted.json"), "layout file lists"),
        ("C2 runs finished (a run that crashed)",
         lambda: check_runs(BROKEN / "summary_crashed.json", BROKEN / "runs"), "solver_failed"),
        ("C3 runs settled (room still warming after 400 s)",
         lambda: check_settled(BROKEN / "summary_unsettled.json"), "over 400-800 s"),
        ("C4 conservation (one server's heat missing)",
         lambda: check_conservation(BROKEN / "summary_bad_energy.json"), "energy error"),
        ("C5 comparison (measurements of the other design used)",
         lambda: check_comparison(BROKEN / "summary_swapped_designs.json",
                                  PROJECT_DIR / "data" / "kuzay2022" / "measured_exhaust_rack3.csv"), "recomputed"),
        ("C6 mesh good enough (10 cm mesh 3 K off)", lambda: check_mesh(BROKEN / "summary_bad_mesh.json"),
         "not mesh-independent"),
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
    print(" STAGE 4b CHECKS" + ("  --  DEMO WITH BROKEN INPUTS (each should FAIL)" if demo else ""))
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
    print(f" {results.count(False)} CHECK(S) FAILED -- fix before moving to Stage 5")
    sys.exit(1)


if __name__ == "__main__":
    main()
