"""
check_stage2.py  --  Automatic checks for Stage 2 (theory and boundary conditions).

Normal use (all checks must PASS):
    python checks/check_stage2.py
Proof that every check can catch a mistake (each must FAIL):
    python checks/check_stage2.py --demo-broken

The checks:
  C1  every patch has a boundary condition for every field, and every
      condition type is one OpenFOAM knows (from our list)
  C2  mass balance of the boundary values: tiles = phi x (both rack rows);
      each rack front takes out (negative inflow) exactly what its back puts in
  C3  the rack heat Q heats the rack air by exactly the server rise (12 K)
  C4  inlet k, epsilon, omega follow their formulas; nu_t/nu is sensible
  C5  Boussinesq: the error formulas (-x^2, x) match the numbers and the
      errors are small in the room's temperature range
  C6  wall treatment suits the estimated y+ of the baseline mesh
  C7  OpenFOAM v26xx on YOUR laptop knows every name we use, and the
      rack/tile test case passed all four of its checks
  C8  Stage 2 output files exist, the paper's references are all verified,
      and the Stage 1 checks still pass (nothing broke)

Run time: about 3 seconds.
Developer note: as in Stage 1, results from a non-v26xx OpenFOAM are only
accepted when the environment variable DC_DEV_MACHINE=1 is set.
"""

import json
import os
import sys
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_DIR / "checks"))
import check_stage1 as s1          # noqa: E402  (reuse the Stage 1 checks)

RES = PROJECT_DIR / "results" / "stage2"
BROKEN = PROJECT_DIR / "checks" / "broken_inputs" / "stage2"
DEV = os.environ.get("DC_DEV_MACHINE") == "1"

FIELDS = ["U", "p_rgh", "p", "T", "k", "epsilon", "omega", "nut", "alphat"]
PATCHES = ["tiles", "rackAFront", "rackABack", "rackBFront", "rackBBack",
           "returnVentA", "returnVentB", "floor", "ceiling", "sideWalls",
           "rackTops", "frontAndBack"]
# Every condition type the paper uses (all confirmed in OpenFOAM's own lists)
KNOWN_TYPES = {
    "flowRateInletVelocity", "flowRateOutletVelocity", "pressureInletOutletVelocity",
    "noSlip", "fixedFluxPressure", "prghPressure", "calculated", "fixedValue",
    "zeroGradient", "inletOutlet", "empty", "outletMappedUniformInletHeatAddition",
    "turbulentIntensityKineticEnergyInlet", "turbulentMixingLengthDissipationRateInlet",
    "turbulentMixingLengthFrequencyInlet", "kqRWallFunction", "epsilonWallFunction",
    "omegaWallFunction", "nutUSpaldingWallFunction", "nutkWallFunction",
    "compressible::alphatJayatillekeWallFunction",
}


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


# ---------------------------------------------------------------- C1
def check_bc_complete(bc_path):
    bc = load(bc_path)["boundary_conditions"]
    problems = []
    for patch in PATCHES:
        if patch not in bc:
            problems.append(f"patch {patch} missing")
            continue
        for field in FIELDS:
            entry = bc[patch].get(field)
            if entry is None:
                problems.append(f"{patch}.{field} missing")
            elif entry.get("type") not in KNOWN_TYPES:
                problems.append(f"{patch}.{field} has unknown type '{entry.get('type')}'")
    if problems:
        return False, "; ".join(problems[:4])
    return True, f"{len(PATCHES)} patches x {len(FIELDS)} fields defined with known types"


# ---------------------------------------------------------------- C2
def check_bc_mass(bc_path, room_path):
    bc, room = load(bc_path)["boundary_conditions"], load(room_path)
    phi = room["cooling_units"]["airflow_ratio_to_racks"]
    m_tiles = bc["tiles"]["U"]["massFlowRate"]
    rows = []
    for r in ("A", "B"):
        # The front is written as a NEGATIVE inflow (air leaving the room)
        front = -bc[f"rack{r}Front"]["U"]["massFlowRate"]
        back = bc[f"rack{r}Back"]["U"]["massFlowRate"]
        if front <= 0:
            return False, f"rack {r}: front massFlowRate must be negative (air leaves the room)"
        if abs(front - back) > 1e-12:
            return False, f"rack {r}: front takes {front} but back returns {back} kg/s"
        rows.append(front)
    if abs(m_tiles - phi * sum(rows)) > 1e-9:
        return False, f"tiles {m_tiles:.5f} kg/s but phi x racks = {phi * sum(rows):.5f}"
    return True, f"tiles {m_tiles:.4f} = {phi} x {sum(rows):.4f} kg/s; racks balanced"


# ---------------------------------------------------------------- C3
def check_bc_heat(bc_path, room_path):
    bc, room = load(bc_path)["boundary_conditions"], load(room_path)
    cp, dT = room["air"]["cp"], room["racks"]["server_temperature_rise_K"]
    for r in ("A", "B"):
        q = bc[f"rack{r}Back"]["T"]["Q"]
        m = bc[f"rack{r}Back"]["U"]["massFlowRate"]
        rise = q / (m * cp)
        if abs(rise - dT) > 1e-3:
            return False, f"rack {r}: Q/(m cp) = {rise:.3f} K, should be {dT} K"
        if bc[f"rack{r}Back"]["T"]["outletPatch"] != f"rack{r}Front":
            return False, f"rack {r}: back is mapped to the wrong front patch"
    return True, f"Q/(m cp) = {dT} K for both rows; each back mapped to its own front"


# ---------------------------------------------------------------- C4
def check_turbulence(bc_path, ass_path):
    bc_all, ass = load(bc_path), load(ass_path)["inlet_turbulence"]
    v, bc = bc_all["values"], bc_all["boundary_conditions"]
    cmu = 0.09
    # OpenFOAM itself computes k, epsilon, omega from the 'intensity' and
    # 'mixingLength' entries, so those entries must equal the assumptions
    for patch, i_key, l_key in [("tiles", "tile_intensity", "tile_length_scale_m"),
                                ("rackABack", "rack_exhaust_intensity", "rack_exhaust_length_scale_m"),
                                ("rackBBack", "rack_exhaust_intensity", "rack_exhaust_length_scale_m")]:
        if bc[patch]["k"].get("intensity") != ass[i_key]:
            return False, f"{patch}: k intensity {bc[patch]['k'].get('intensity')} != assumption {ass[i_key]}"
        for f in ("epsilon", "omega"):
            if bc[patch][f].get("mixingLength") != ass[l_key]:
                return False, f"{patch}: {f} mixingLength != assumption {ass[l_key]}"
    for name, u_key, i_key, l_key in [
            ("tile", "tile_velocity_m_s", "tile_intensity", "tile_length_scale_m"),
            ("rack", "rack_exhaust_velocity_m_s", "rack_exhaust_intensity", "rack_exhaust_length_scale_m")]:
        t = v[f"{name}_turbulence"]
        u, i, l = v[u_key], ass[i_key], ass[l_key]
        k = 1.5 * (u * i) ** 2
        eps = cmu ** 0.75 * k ** 1.5 / l
        om = k ** 0.5 / (cmu ** 0.25 * l)
        for key, ref in (("k", k), ("epsilon", eps), ("omega", om)):
            if abs(t[key] - ref) > 1e-9 * max(1.0, abs(ref)):
                return False, f"{name} {key} = {t[key]:.4g}, formula gives {ref:.4g}"
        if not (1.0 <= t["nu_t_over_nu"] <= 1e4):
            return False, f"{name} nu_t/nu = {t['nu_t_over_nu']:.3g} outside 1-10000"
    return True, "k, epsilon, omega match their formulas; nu_t/nu sensible at both inlets"


# ---------------------------------------------------------------- C5
def check_boussinesq(path):
    """Recompute the errors independently and compare with the saved result."""
    import numpy as np
    b = load(path)
    t0 = b["T0_C"] + 273.15
    t = np.linspace(b["range_C"][0], b["range_C"][1], 201) + 273.15
    t = t[np.abs(t - t0) > 1e-9]
    x = (t - t0) / t0
    rho_ratio = (1 - x) * (1 + x)                 # rho_B / rho from first principles
    buoy_ratio = (-x) / (-x / (1 + x))            # (rho_B - rho0) / (rho - rho0)
    if not (np.allclose(rho_ratio - 1, -x ** 2) and np.allclose(buoy_ratio - 1, x)):
        return False, "independent recomputation does not give -x^2 and x"
    if not b["formulas_match_numerics"]:
        return False, "the error formulas -x^2 and x do not match the computed errors"
    if abs(b["max_abs_density_error"] - np.max(x ** 2)) > 1e-4 or \
       abs(b["max_abs_buoyancy_error"] - np.max(np.abs(x))) > 1e-3:
        return False, "saved maximum errors differ from the recomputed ones"
    if b["max_abs_density_error"] > 0.01 or b["max_abs_buoyancy_error"] > 0.05:
        return False, (f"errors too large: density {100*b['max_abs_density_error']:.2f} %, "
                       f"buoyancy {100*b['max_abs_buoyancy_error']:.2f} %")
    return True, (f"density error <= {100*b['max_abs_density_error']:.3f} %, "
                  f"buoyancy error <= {100*b['max_abs_buoyancy_error']:.2f} %")


# ---------------------------------------------------------------- C6
def check_wall_treatment(yplus_path, ass_path):
    yp, ass = load(yplus_path), load(ass_path)
    h = str(ass["mesh_2d"]["baseline_cell_size_m"])
    values = [vals[h] for vals in yp.values()]
    wf = ass["wall_treatment"]["nut_wall_function"]
    if max(values) > 300:
        return False, f"y+ up to {max(values):.0f} > 300: mesh too coarse for any wall function"
    if min(values) < 30 and wf != "nutUSpaldingWallFunction":
        return False, (f"y+ down to {min(values):.1f} (buffer layer) but wall function is {wf}; "
                       "use nutUSpaldingWallFunction")
    return True, f"baseline h = {h} m: y+ {min(values):.1f}-{max(values):.1f}, {wf} valid for all y+"


# ---------------------------------------------------------------- C7
def read_kv(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        if ":" in line:
            a, b = line.split(":", 1)
            out[a.strip()] = b.strip()
    return out


def check_openfoam(names_path, test_path):
    if not Path(names_path).exists() or not Path(test_path).exists():
        return False, ("results missing -- run: python scripts/s2_04_make_rack_bc_test.py, then "
                       "wsl -d Ubuntu-24.04 bash wsl/s2_run_rack_bc_test.sh, then "
                       "python scripts/s2_05_check_rack_bc_test.py")
    names = read_kv(names_path)
    version = names.get("openfoam_version", "")
    if not version.startswith("v26") and not DEV:
        return False, f"OpenFOAM {version} is not the v26xx release used in the paper"
    if names.get("missing_count") != "0":
        return False, f"OpenFOAM is missing {names.get('missing_count')} name(s): see {Path(names_path).name}"
    test_all = load(test_path)
    test = test_all["checks"]
    run_info = test_all.get("info", {}).get("run_time.txt", "")
    if "v26" not in run_info and not DEV:
        return False, f"the rack/tile test was not run with OpenFOAM v26xx ({run_info or 'no run info'})"
    failed = [k for k, c in test.items() if not c["passed"]]
    if failed:
        return False, "rack/tile test failed: " + ", ".join(failed)
    return True, f"OpenFOAM {version}: all names found; rack/tile test passed all {len(test)} checks"


# ---------------------------------------------------------------- C8
STAGE2_OUTPUTS = [
    "results/stage2/bc_2d_baseline.json", "results/stage2/boussinesq_check.json",
    "results/stage2/yplus_estimate.json", "results/stage2/fig_s2_bc_diagram.png",
    "results/stage2/fig_s2_boussinesq_error.png", "results/stage2/fig_s2_yplus.png",
    "paper/figures/fig_s2_bc_diagram.png", "paper/figures/fig_s2_boussinesq_error.png",
    "paper/figures/fig_s2_yplus.png", "paper/tables/tab_s2_bc_values.tex",
    "paper/tables/tab_s2_bc_types.tex", "paper/tables/tab_s2_boussinesq.tex",
    "paper/tables/tab_s2_yplus.tex", "paper/tables/tab_s2_rack_bc_test.tex",
]


def check_outputs_refs_regression(base_dir, tex_path, bib_path):
    missing = [p for p in STAGE2_OUTPUTS if not (Path(base_dir) / p).exists()]
    if missing:
        return False, f"{len(missing)} Stage 2 output(s) missing, e.g. {missing[0]}"
    ok, ref_msg = s1.check_references(tex_path, bib_path)
    if not ok:
        return False, "references: " + ref_msg
    # Stage 1 regression: C1-C6 must still pass (C7/C8 are laptop-specific)
    import dc_metrics
    config = PROJECT_DIR / "config" / "room_baseline.json"
    for name, func in [("C1", lambda: s1.check_config(config)),
                       ("C2", lambda: s1.check_metric_values(dc_metrics)),
                       ("C3", lambda: s1.check_guard_rails(dc_metrics)),
                       ("C4", lambda: s1.check_energy_balance(s1.RESULTS / "problem_setup.json", config)),
                       ("C5", lambda: s1.check_outputs(PROJECT_DIR))]:
        ok, msg = func()
        if not ok:
            return False, f"Stage 1 check {name} now fails: {msg}"
    return True, f"all {len(STAGE2_OUTPUTS)} outputs present; {ref_msg}; Stage 1 checks C1-C5 still pass"


# ---------------------------------------------------------------- runner
def normal_run():
    bc, room = RES / "bc_2d_baseline.json", PROJECT_DIR / "config" / "room_baseline.json"
    ass = PROJECT_DIR / "config" / "bc_assumptions.json"
    return [
        ("C1 BCs complete", lambda: check_bc_complete(bc)),
        ("C2 BC mass balance", lambda: check_bc_mass(bc, room)),
        ("C3 rack heat", lambda: check_bc_heat(bc, room)),
        ("C4 inlet turbulence", lambda: check_turbulence(bc, ass)),
        ("C5 Boussinesq", lambda: check_boussinesq(RES / "boussinesq_check.json")),
        ("C6 wall treatment", lambda: check_wall_treatment(RES / "yplus_estimate.json", ass)),
        ("C7 OpenFOAM names + rack test", lambda: check_openfoam(RES / "openfoam_names_check.txt",
                                                                 RES / "rack_bc_test_check.json")),
        ("C8 outputs, refs, Stage 1", lambda: check_outputs_refs_regression(
            PROJECT_DIR, PROJECT_DIR / "paper" / "main.tex", PROJECT_DIR / "paper" / "references.bib")),
    ]


def broken_run():
    room = PROJECT_DIR / "config" / "room_baseline.json"
    ass = PROJECT_DIR / "config" / "bc_assumptions.json"
    return [
        ("C1 BCs complete (alphat missing on tiles)", lambda: check_bc_complete(BROKEN / "bc_missing_field.json")),
        ("C2 BC mass balance (tiles 10 % short)", lambda: check_bc_mass(BROKEN / "bc_bad_mass.json", room)),
        ("C3 rack heat (Q per rack, not per metre)", lambda: check_bc_heat(BROKEN / "bc_bad_heat.json", room)),
        ("C4 inlet turbulence (k without the 1.5)", lambda: check_turbulence(BROKEN / "bc_bad_turbulence.json", ass)),
        ("C5 Boussinesq (formula mismatch)", lambda: check_boussinesq(BROKEN / "boussinesq_bad.json")),
        ("C6 wall treatment (nutkWallFunction in buffer layer)",
         lambda: check_wall_treatment(RES / "yplus_estimate.json", BROKEN / "bc_assumptions_bad_wall.json")),
        ("C7 OpenFOAM names + rack test (rack rise wrong)",
         lambda: check_openfoam(BROKEN / "openfoam_names_check_ok.txt", BROKEN / "rack_bc_test_check_bad.json")),
        ("C8 outputs, refs, Stage 1 (uncited key)",
         lambda: check_outputs_refs_regression(PROJECT_DIR, s1.BROKEN_DIR / "main_bad_cite.tex",
                                               PROJECT_DIR / "paper" / "references.bib")),
    ]


def main():
    demo = "--demo-broken" in sys.argv
    checks = broken_run() if demo else normal_run()
    print("=" * 78)
    print(" STAGE 2 CHECKS" + ("  --  DEMO WITH BROKEN INPUTS (each should FAIL)" if demo else ""))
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
    print(f" {results.count(False)} CHECK(S) FAILED -- fix before moving to Stage 3")
    sys.exit(1)


if __name__ == "__main__":
    main()
