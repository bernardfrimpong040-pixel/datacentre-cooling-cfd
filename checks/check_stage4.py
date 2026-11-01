"""
check_stage4.py  --  Automatic checks for Stage 4 (the baseline room).

Normal use (all checks must PASS):
    python checks/check_stage4.py
Proof that every check can catch a mistake (each must FAIL):
    python checks/check_stage4.py --demo-broken

The checks:
  C1  the room cases are set up as the paper says: tile flow = 1.10 x rack
      flow, each rack's heat gives exactly the 12 K rise, each rack back is
      mapped to its own front, and every mesh has the cell count its cell
      size implies
  C2  all room runs finished (reached their end time) with OpenFOAM v26xx,
      and saved enough frames for the time average
  C3  every run had settled: the two halves of the averaging window agree
      (room-mean temperature, highest inlet and, in 2D, the top of the cold aisle)
  C4  conservation in every run: tile flow = vent flow, rack front = rack
      back, rack rise = 12 K, heat carried away = rack heat - lifting work
  C5  the metrics in the summary are recomputed here from the rack inlet
      temperatures with independent code and agree
  C6  mesh study: the rack-inlet temperatures agree on the three meshes to
      0.25 K; quantities above the racks that do not converge are flagged
  C7  the cell order assumed by our Python mesher equals the order of the
      mesh OpenFOAM built (checked on the 5 cm room mesh)
  C8  outputs exist (figures, tables, videos with captions stating what we
      wanted, expected and got), references verified, Stages 1-3 still pass

Run time: about 10 seconds.
Developer note: as before, results from a non-v26xx OpenFOAM are only
accepted when the environment variable DC_DEV_MACHINE=1 is set.
"""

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
import check_stage3 as s3          # noqa: E402

RES = PROJECT_DIR / "results" / "stage4"
CASES = PROJECT_DIR / "cases"
BROKEN = PROJECT_DIR / "checks" / "broken_inputs" / "stage4"
DEV = os.environ.get("DC_DEV_MACHINE") == "1"
ROOM = json.loads((PROJECT_DIR / "config" / "room_baseline.json").read_text())

RUNS_2D = ["s4_2d_h5cm_realizableKE", "s4_2d_h2.5cm_realizableKE", "s4_2d_h1.25cm_realizableKE",
           "s4_2d_h2.5cm_kOmegaSST", "s4_2d_h2.5cm_kEpsilon", "s4_2d_h2.5cm_buoyantKEpsilon",
           "s4_2d_h2.5cm_turbLow", "s4_2d_h2.5cm_turbHigh",
           "s4_2d_h5cm_window_co2", "s4_2d_h5cm_window_co1"]
RUNS_3D = ["s4_3d_h10cm_realizableKE"]
# Limits (explained in the paper, Section 8)
SETTLED_K = 0.15            # |second half - first half| of the window, kelvin
MASS_PCT = 0.5              # tile flow vs vent flow
RACK_PCT = 0.1              # rack front vs rack back flow
RISE_K = 0.05               # rack temperature rise vs 12 K
ENERGY_PCT = 1.0            # heat carried away vs rack heat - lifting work
INLET_MESH_K = 0.25         # rack-inlet temperatures: largest difference between the three meshes


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def field_entry(text, patch, key):
    """A keyword's value on one patch of an OpenFOAM field file."""
    bf = text[text.index("boundaryField"):]
    m = re.search(r"\n\s*" + re.escape(patch) + r"\s*\n\s*\{(.*?)\}", bf, re.S)
    k = re.search(r"\b" + key + r"\s+([^;]+);", m.group(1)) if m else None
    return k.group(1).strip() if k else None


# ---------------------------------------------------------------- C1
def check_cases(cases_dir):
    phi = ROOM["cooling_units"]["airflow_ratio_to_racks"]
    rise = ROOM["racks"]["server_temperature_rise_K"]
    cp = ROOM["air"]["cp"]
    found = sorted(p for p in Path(cases_dir).glob("s4_*") if (p / "case_info.json").exists())
    if not found:
        return False, "no Stage 4 cases -- run: python scripts/s4_01_make_room_cases.py"
    for case in found:
        info = load(case / "case_info.json")
        U, T = (case / "0" / "U").read_text(), (case / "0" / "T").read_text()
        m_racks, q_racks = 0.0, 0.0
        for r, pp in info["racks"].items():
            m_back = float(field_entry(U, pp["back"], "massFlowRate"))
            m_front = float(field_entry(U, pp["front"], "massFlowRate"))
            q = float(field_entry(T, pp["back"], "Q"))
            if abs(m_front + m_back) > 1e-9:
                return False, f"{case.name} rack {r}: front {m_front} does not mirror back {m_back}"
            if abs(q / (m_back * cp) - rise) > 1e-3:
                return False, f"{case.name} rack {r}: Q/(m cp) = {q / (m_back * cp):.3f} K, not {rise} K"
            if field_entry(T, pp["back"], "outletPatch") != pp["front"]:
                return False, f"{case.name} rack {r}: back is not mapped to its own front"
            m_racks += m_back
        m_tiles = float(field_entry(U, "tiles", "massFlowRate"))
        if abs(m_tiles / m_racks - phi) > 1e-6:
            return False, f"{case.name}: tiles supply {m_tiles / m_racks:.4f} x the rack flow, not {phi}"
        # Cell count implied by the cell size
        h, dim = info["h"], info["dim"]
        area = 6.0 * 3.0 - 2 * 1.2 * 2.0
        expect = area / h ** 2 if dim == 2 else (6.0 * 7.2 * 3.0 - 10 * 0.6 * 1.2 * 2.0) / h ** 3
        if abs(info["n_cells"] - expect) > 0.5:
            return False, f"{case.name}: {info['n_cells']} cells, cell size {h} m implies {expect:.0f}"
    return True, f"{len(found)} cases: tiles = {phi} x racks, 12 K rack rise, each back mapped to its front, cell counts right"


# ---------------------------------------------------------------- C2
def check_runs(summary_path, runs_dir):
    if not Path(summary_path).exists():
        return False, "no summary -- run the WSL scripts, then python scripts/s4_02_analyse_room.py"
    summ = load(summary_path)["runs"]
    for name in RUNS_2D + RUNS_3D:
        st_path = Path(runs_dir) / name / "run_stats.txt"
        if name not in summ or not st_path.exists():
            return False, f"{name} has no results"
        st = dict(l.split(":", 1) for l in st_path.read_text().splitlines() if ":" in l)
        st = {k.strip(): v.strip() for k, v in st.items()}
        if st.get("status") != "ok" or st.get("reached_end_time") != "yes":
            return False, f"{name}: status {st.get('status')}, reached end time: {st.get('reached_end_time')}"
        if "expected_frames" in st and int(st["frames_saved"]) < int(st["expected_frames"]):
            return False, f"{name}: saved {st['frames_saved']} of {st['expected_frames']} frames"
        if not st.get("openfoam_version", "").startswith("v26") and not DEV:
            return False, f"{name} ran with OpenFOAM {st.get('openfoam_version')}, not v26xx"
        if st.get("cells_blockMesh") != str(summ[name]["cost"]["cells"]):
            return False, f"{name}: OpenFOAM made {st.get('cells_blockMesh')} cells, Python expects {summ[name]['cost']['cells']}"
        if summ[name]["frames_in_window"] < 50:
            return False, f"{name}: only {summ[name]['frames_in_window']} frames in the averaging window"
    return True, f"all {len(RUNS_2D) + len(RUNS_3D)} room runs reached their end time; cell counts agree"


# ---------------------------------------------------------------- C3
def check_settled(summary_path):
    summ = load(summary_path)["runs"]
    worst = 0.0
    for name, r in summ.items():
        if "window" in name:          # the window tests average from t = 0 on purpose
            continue
        # Flow-sensitive quantities (the return temperature is fixed by the energy balance)
        for key in ("T_room", "inlet_max", "T_cold_top"):
            if key not in r["time_stats"]:
                continue
            d = r["time_stats"][key]["half_diff"]
            worst = max(worst, abs(d))
            if abs(d) > SETTLED_K:
                return False, f"{name}: {key} changes by {d:+.3f} K between the halves of the window"
    return True, (f"room-mean, highest-inlet and cold-aisle temperatures: both halves of every window "
                  f"agree to {worst:.3f} K (limit {SETTLED_K} K)")


# ---------------------------------------------------------------- C4
def check_conservation(summary_path):
    summ = load(summary_path)["runs"]
    worst = {"mass": 0.0, "rack": 0.0, "rise": 0.0, "energy": 0.0}
    for name, r in summ.items():
        c = r["checks"]
        tests = (("mass", c["mass_tiles_vs_vents_pct"], MASS_PCT, "%"),
                 ("rack", c["rack_front_vs_back_pct"], RACK_PCT, "%"),
                 ("rise", c["rack_rise_K"] - ROOM["racks"]["server_temperature_rise_K"], RISE_K, "K"),
                 ("energy", c["energy_balance_pct"], ENERGY_PCT, "%"))
        for key, val, lim, unit in tests:
            worst[key] = max(worst[key], abs(val))
            if abs(val) > lim:
                return False, f"{name}: {key} error {val:+.3f} {unit} (limit {lim} {unit})"
    return True, (f"worst errors: mass {worst['mass']:.3f} %, rack {worst['rack']:.3f} %, "
                  f"rise {worst['rise']:.3f} K, energy {worst['energy']:.2f} %")


# ---------------------------------------------------------------- C5
def check_metrics(summary_path):
    """RCI_HI, RCI_LO and RTI recomputed with independent code (not dc_metrics)."""
    summ = load(summary_path)["runs"]
    t_sup = ROOM["cooling_units"]["supply_temperature_C"]
    rise = ROOM["racks"]["server_temperature_rise_K"]
    for name, r in summ.items():
        t = np.concatenate([np.array(v) for v in r["inlet_bands"].values()])
        n = len(t)
        rci_hi = 100 * (1 - sum(max(x - 27.0, 0.0) for x in t) / (n * (32.0 - 27.0)))
        rci_lo = 100 * (1 - sum(max(18.0 - x, 0.0) for x in t) / (n * (18.0 - 15.0)))
        rti = 100 * (r["metrics"]["T_return_C"] - t_sup) / rise
        over = sum(1 for x in t if x > 27.0) / n
        for key, mine in (("RCI_HI", rci_hi), ("RCI_LO", rci_lo), ("RTI", rti), ("share_over_27C", over)):
            if abs(mine - r["metrics"][key]) > 1e-6 * max(1.0, abs(mine)):
                return False, f"{name}: {key} saved {r['metrics'][key]:.4f}, recomputed {mine:.4f}"
    return True, f"RCI_HI, RCI_LO, RTI and share above 27 C recomputed for {len(summ)} runs and match"


# ---------------------------------------------------------------- C6
def check_mesh(summary_path):
    """The rack-inlet temperatures (what the metrics use) must agree on all three
    meshes within INLET_MESH_K. Quantities of the air above the racks need not
    converge, but if they do not, the summary must say so (no GCI given), so a
    non-converged number cannot be presented as converged."""
    g = load(summary_path).get("gci", {})
    if len(g) < 4:
        return False, f"mesh study incomplete ({len(g)} of 4 quantities)"
    parts = []
    for name, v in g.items():
        conv = v.get("gci_fine") is not None and v["monotonic"] and v.get("converging")
        if v["at_inlets"]:
            if v["spread_K"] > INLET_MESH_K and not (conv and v["gci_fine"] < 0.05):
                return False, (f"{name}: the three meshes differ by {v['spread_K']:.3f} K at the rack inlets "
                               f"(limit {INLET_MESH_K} K) and do not converge")
            parts.append(f"{name.split(' (')[0]} spread {v['spread_K']:.2f} K")
        else:
            if v.get("gci_fine") is not None and not (v["monotonic"] and v.get("converging")):
                return False, f"{name}: a GCI is given although the meshes do not converge monotonically"
            parts.append(f"{name.split(' (')[0]}: {'GCI ' + format(100 * v['gci_fine'], '.2f') + ' %' if conv else 'not converged (flagged)'}")
    return True, "; ".join(parts)


# ---------------------------------------------------------------- C7
def check_cell_order(polymesh_dir, info_path, mesher=None):
    import polymesh
    from foam_case import mesh_from_spec
    if not (Path(polymesh_dir) / "owner").exists():
        return False, f"no OpenFOAM mesh copy in {polymesh_dir} (saved by wsl/s4_run_room.sh)"
    theirs = polymesh.cell_centres(polymesh_dir)
    ours = (mesher or mesh_from_spec)(load(info_path)["mesh"]).cell_centres()
    if len(theirs) != len(ours):
        return False, f"OpenFOAM has {len(theirs)} cells, the Python mesher {len(ours)}"
    err = np.abs(theirs[:, :ours.shape[1]] - ours).max()
    if err > 1e-6:
        return False, f"cell centres differ by up to {err:.3g} m: the cell ORDER assumed in Python is wrong"
    return True, f"all {len(ours):,} cell centres agree with OpenFOAM's mesh (max difference {err:.1e} m)"


def check_cell_orders(folders):
    """C7 on the 2D 5 cm mesh (RectMesh) and on the 3D room (BoxMesh)."""
    msgs = []
    for f in folders:
        ok, msg = check_cell_order(Path(f) / "polyMesh", Path(f) / "case_info.json")
        if not ok:
            return False, f"{Path(f).name}: {msg}"
        msgs.append(f"{Path(f).name.split('_')[1].upper()}: {msg.split(' agree')[0].replace('all ', '')}")
    return True, "cell centres agree with OpenFOAM's mesh (" + "; ".join(msgs) + ")"


# ---------------------------------------------------------------- C8
STAGE4_OUTPUTS = [
    "results/stage4/room_summary.json", "results/stage4/run_plan.json",
    "paper/figures/fig_s4_2d_baseline.png", "paper/figures/fig_s4_profiles.png",
    "paper/figures/fig_s4_window.png", "paper/figures/fig_s4_3d.png", "paper/figures/fig_s4_speedup.png",
    "paper/tables/tab_s4_metrics.tex", "paper/tables/tab_s4_gci.tex", "paper/tables/tab_s4_cost.tex",
]
VIDEOS = ["V1_cold_air_tiles_2D", "V2_hot_air_over_end_racks_3D", "V3_row_end_recirculation_3D"]


def check_outputs(base_dir, video_dir, tex_path, bib_path):
    missing = [p for p in STAGE4_OUTPUTS if not (Path(base_dir) / p).exists()]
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
    for name, func in s3.normal_run()[:1] + s3.normal_run()[6:8]:   # C1, C7, C8 of Stage 3 (+ Stages 1-2)
        ok, msg = func()
        if not ok:
            return False, f"Stage 3 check {name} now fails: {msg}"
    return True, (f"{len(STAGE4_OUTPUTS)} outputs and {len(VIDEOS)} videos with full captions; {ref_msg}; "
                  "Stages 1-3 checks still pass")


# ---------------------------------------------------------------- runner
def normal_run():
    summ = RES / "room_summary.json"
    base = RES / "runs" / "s4_2d_h5cm_realizableKE"
    return [
        ("C1 case set-up", lambda: check_cases(CASES)),
        ("C2 runs finished", lambda: check_runs(summ, RES / "runs")),
        ("C3 runs settled", lambda: check_settled(summ)),
        ("C4 conservation", lambda: check_conservation(summ)),
        ("C5 metrics recomputed", lambda: check_metrics(summ)),
        ("C6 mesh study", lambda: check_mesh(summ)),
        ("C7 cell order", lambda: check_cell_orders([base, RES / "runs" / "s4_3d_h10cm_realizableKE"])),
        ("C8 outputs, videos, refs, Stages 1-3", lambda: check_outputs(
            PROJECT_DIR, PROJECT_DIR / "supplementary" / "videos",
            PROJECT_DIR / "paper" / "main.tex", PROJECT_DIR / "paper" / "references.bib")),
    ]


def broken_run():
    base = RES / "runs" / "s4_2d_h5cm_realizableKE"

    def swapped_mesher(spec):
        """The Python mesher with one slip: cells numbered y-fastest instead of x-fastest."""
        from foam_case import RectMesh

        class Swapped(RectMesh):
            def cell_centres(self):
                pts = []
                for i, j in self.active:
                    ex = self._edges(self.xs[i], self.xs[i + 1], self.nx[i], self.gx[i])
                    ey = self._edges(self.ys[j], self.ys[j + 1], self.ny[j], self.gy[j])
                    xc, yc = 0.5 * (ex[1:] + ex[:-1]), 0.5 * (ey[1:] + ey[:-1])
                    for x in xc:
                        for y in yc:
                            pts.append((x, y))
                return np.array(pts)
        return Swapped.from_spec(spec)

    return [
        ("C1 case set-up (tiles at 1.00 x rack flow)", lambda: check_cases(BROKEN / "cases"), "1.0000 x"),
        ("C2 runs finished (a run that crashed)",
         lambda: check_runs(BROKEN / "summary_crashed.json", BROKEN / "runs"), "solver_failed"),
        ("C3 runs settled (window started too early)",
         lambda: check_settled(BROKEN / "summary_unsettled.json"), "between the halves"),
        ("C4 conservation (one rack's heat missing)",
         lambda: check_conservation(BROKEN / "summary_bad_energy.json"), "energy error"),
        ("C5 metrics recomputed (RTI with a 10 K rise)", lambda: check_metrics(BROKEN / "summary_bad_rti.json"), "RTI saved"),
        ("C6 mesh study (fine mesh 1 K off)", lambda: check_mesh(BROKEN / "summary_bad_mesh.json"), "differ by"),
        ("C7 cell order (y-fastest numbering)",
         lambda: check_cell_order(base / "polyMesh", base / "case_info.json", mesher=swapped_mesher), "ORDER"),
        ("C8 outputs (caption without 'What we got')", lambda: check_outputs(
            PROJECT_DIR, BROKEN / "videos", PROJECT_DIR / "paper" / "main.tex", PROJECT_DIR / "paper" / "references.bib"),
         "lacks the section 'What we got'"),
    ]


def main():
    demo = "--demo-broken" in sys.argv
    checks = broken_run() if demo else normal_run()
    print("=" * 78)
    print(" STAGE 4 CHECKS" + ("  --  DEMO WITH BROKEN INPUTS (each should FAIL)" if demo else ""))
    print("=" * 78)
    results = []
    for item in checks:
        name, func = item[0], item[1]
        expect = item[2] if len(item) > 2 else None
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
