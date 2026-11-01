"""
s4_01_make_room_cases.py  --  Stage 4, step 1: write the OpenFOAM cases of the
baseline server room, and print how long each will take on this laptop.

Cases written into cases/ (all with the transient solver buoyantPimpleFoam,
the Stage 2 boundary conditions and the Stage 3 schemes):

  2D cross-section (x across the aisles, y up; per metre of row):
    s4_2d_h5cm_realizableKE      5 cm cells    mesh study, coarse
    s4_2d_h2.5cm_realizableKE    2.5 cm cells  mesh study, medium = BASELINE
                                               (also the source of videos V1, V2)
    s4_2d_h1.25cm_realizableKE   1.25 cm cells mesh study, fine (run on 4 cores)
    s4_2d_h2.5cm_kOmegaSST       turbulence-model comparison
    s4_2d_h2.5cm_kEpsilon        turbulence-model comparison
    s4_2d_h2.5cm_buoyantKEpsilon turbulence-model comparison (adds buoyancy to k, eps)

  3D room (x across the aisles, y along the rows, z up), 10 cm cells:
    s4_3d_h10cm_realizableKE     the baseline room (source of video V3)
    s4_3d_speedup                a 10 s run of the same mesh, used only to
                                 measure how the run time falls with more cores

Why 5 / 2.5 / 1.25 cm and not the Stage 1 candidates 4 / 2 / 1 cm: the return
grilles and the strips of ceiling beside them are 0.3 m wide, and 0.3 m is not
a whole number of 4 cm cells. 5, 2.5 and 1.25 cm all divide 0.3, 1.0, 1.2 and
2.0 m exactly and refine by the constant ratio r = 2 needed for the GCI.

Time: every case starts from still air at 24 C. The room air is replaced
about every 10 s (13.2 m^2 of room per metre of row / 1.26 m^3/s per metre
of supply), and the flow settles after a few tens of seconds; we simulate
EARLY_END s and average from AVERAGE_FROM s on (the averaging window was
chosen from the convergence test in the paper, Section 8.2).

Run time: about 2 seconds. It prints the estimated run time of every case.
"""

import json
import math
import shutil
import sys
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_DIR / "src"))
from foam_case import (RectMesh, BoxMesh, write_all_fields, write_case_files,  # noqa: E402
                       _write, header)

CASES = PROJECT_DIR / "cases"
OUT = PROJECT_DIR / "results" / "stage4"
ROOM = json.loads((PROJECT_DIR / "config" / "room_baseline.json").read_text())
ASS = json.loads((PROJECT_DIR / "config" / "bc_assumptions.json").read_text())
BC = json.loads((PROJECT_DIR / "results" / "stage2" / "bc_2d_baseline.json").read_text())
KELVIN = 273.15
G = 9.81

# ---- Time settings (seconds of simulated time) ----------------------------------
END_TIME = 500.0           # every room case
AVERAGE_FROM = 250.0       # averaging window 250-500 s (see the docstring)
WRITE_EVERY = 2.0          # fields kept every 2 s for the time average ...
WRITE_EVERY_VIDEO = 0.5    # ... and every 0.5 s in the baseline case, for the videos
MAX_CO = 2.0               # largest Courant number allowed by the adaptive time step
WINDOW_END = 600.0         # the two averaging-window test cases run this long
SPEEDUP_END = 10.0         # length of the 3D speed-up test runs

# Measured cost on the development machine (s per cell per time step), used for
# the run-time estimate together with the number of steps each case needed.
US_PER_CELL_STEP = {"2d": 3.0, "3d": 5.5}
EXPECTED_STEPS = {           # time steps to reach the end time (development machine)
    "s4_2d_h5cm": 10900, "s4_2d_h2.5cm": 25000, "s4_2d_h1.25cm": 55700,
    "s4_2d_h5cm_window_co2": 13100, "s4_2d_h5cm_window_co1": 26100,
    "s4_3d_h10cm": 6050, "s4_3d_speedup": 150,
}


def fresh(name):
    case = CASES / name
    if case.exists():
        shutil.rmtree(case)
    for sub in ("0", "constant", "system"):
        (case / sub).mkdir(parents=True)
    return case


def decompose_dict(case):
    """decomposeParDict for parallel runs (the run script sets the core count).

    Method "simple" cuts the room into equal slices along one direction (along
    x in 2D, along the rows, y, in 3D). It needs no extra library, so it works
    in every OpenFOAM build (the "scotch" method is missing from some)."""
    _write(case / "system" / "decomposeParDict",
           header("dictionary", "decomposeParDict", "system") +
           "numberOfSubdomains 1;\nmethod          simple;\n"
           "simpleCoeffs\n{\n    n               (1 1 1);\n    delta           0.001;\n}\n")


def initial_values():
    v = BC["values"]
    t0 = ASS["thermo"]["boussinesq_reference_temperature_C"] + KELVIN     # 24 C
    p0 = ASS["thermo"]["operating_pressure_Pa"]
    tt = v["tile_turbulence"]
    # p_rgh = p - rho g z is what the solver works with. The return grilles hold
    # the pressure p0 at the ceiling (z = H), so in still air p_rgh is p0 + rho g H
    # everywhere. Starting from exactly that avoids a 35 Pa imbalance (enough
    # for a gust of several m/s) in the first time steps.
    rho0 = p0 / (8314.462 / ASS["thermo"]["molar_mass_kg_per_kmol"] * t0)
    p_rgh0 = round(p0 + rho0 * G * ROOM["room"]["height_above_floor_z"], 4)
    return {"U": (0, 0, 0), "p_rgh": p_rgh0, "p": p0, "T": t0, "k": round(tt["k"], 8),
            "epsilon": round(tt["epsilon"], 8), "omega": round(tt["omega"], 6), "nut": 0, "alphat": 0}


def physics_kwargs(model):
    th = ASS["thermo"]
    return dict(mu=th["dynamic_viscosity_Pa_s"], Pr=th["prandtl_laminar"], cp=ROOM["air"]["cp"],
                molar_mass=th["molar_mass_kg_per_kmol"], eos=th["equation_of_state_baseline"],
                turbulence=model)


# ---------------------------------------------------------------------------
# 2D cross-section
# ---------------------------------------------------------------------------
#   x levels: 0 | 0.3 | 0.9 | 1.2 | 2.4 | 3.6 | 4.8 | 5.1 | 5.7 | 6.0
#   columns:   0    1    2     3     4     5     6    7    8
#              hot aisle A   rack A  cold  rack B  hot aisle B
#   (the return grilles are columns 1 and 7, in the ceiling)
#   y levels: 0 | 2.0 (rack top) | 3.0 (ceiling)
def xs_2d():
    ha, rd, ca = ROOM["aisles"]["hot_aisle_width"], ROOM["racks"]["depth"], ROOM["aisles"]["cold_aisle_width"]
    vw = ROOM["return_vents"]["width"]
    a = (ha - vw) / 2                                   # ceiling strip beside each grille
    x = [0.0, a, a + vw, ha, ha + rd, ha + rd + ca, ha + 2 * rd + ca]
    w = x[-1]
    x += [w + a, w + a + vw, w + ha]
    return [round(v, 10) for v in x]


def make_2d(h, model, plan, video=False, cores=1, window_name=None, max_co=MAX_CO, turb_scale=None):
    xs = xs_2d()
    ys = [0.0, ROOM["racks"]["height"], ROOM["room"]["height_above_floor_z"]]
    nx = [round((xs[i + 1] - xs[i]) / h) for i in range(len(xs) - 1)]
    ny = [round((ys[j + 1] - ys[j]) / h) for j in range(len(ys) - 1)]
    for i in range(len(nx)):
        if abs(nx[i] * h - (xs[i + 1] - xs[i])) > 1e-9:
            raise ValueError(f"column {i} is not a whole number of {h} m cells")
    active = [(i, j) for j in range(2) for i in range(9) if not (j == 0 and i in (3, 5))]
    mesh = RectMesh(xs, ys, nx, ny, active=active, depth=ASS["mesh_2d"]["depth_m"])
    mesh.add_patch("tiles", "patch", [("y", 4, 0)])
    mesh.add_patch("floor", "wall", [("y", i, 0) for i in (0, 1, 2, 6, 7, 8)])
    mesh.add_patch("rackABack", "patch", [("x", 3, 0)])
    mesh.add_patch("rackAFront", "patch", [("x", 4, 0)])
    mesh.add_patch("rackBFront", "patch", [("x", 5, 0)])
    mesh.add_patch("rackBBack", "patch", [("x", 6, 0)])
    mesh.add_patch("rackTops", "wall", [("y", 3, 1), ("y", 5, 1)])
    mesh.add_patch("returnVentA", "patch", [("y", 1, 2)])
    mesh.add_patch("returnVentB", "patch", [("y", 7, 2)])
    mesh.add_patch("ceiling", "wall", [("y", i, 2) for i in (0, 2, 3, 4, 5, 6, 8)])
    mesh.add_patch("sideWalls", "wall", [("x", 0, 0), ("x", 0, 1), ("x", 9, 0), ("x", 9, 1)])

    tag = f"h{h * 100:g}cm"
    name = window_name or f"s4_2d_{tag}_{model}"
    if turb_scale is not None:
        name = f"s4_2d_{tag}_turb{'Low' if turb_scale < 1 else 'High'}"
    end_time = WINDOW_END if window_name else END_TIME
    average_from = 0.0 if window_name else AVERAGE_FROM
    case = fresh(name)
    _write(case / "system" / "blockMeshDict", mesh.blockmesh_text())
    bcs = json.loads(json.dumps(BC["boundary_conditions"]))           # a copy we may change
    if turb_scale is not None:
        # Inlet-turbulence sensitivity (Section 5.9): intensity AND length scale times
        # turb_scale at the tiles and the rack backs (0.5: I = 5 %, l = 2.1 cm; 2: I = 20 %, l = 8.4 cm)
        for patch in bcs.values():
            if "intensity" in patch.get("k", {}):
                patch["k"]["intensity"] = round(patch["k"]["intensity"] * turb_scale, 6)
            for f in ("epsilon", "omega"):
                if "mixingLength" in patch.get(f, {}):
                    patch[f]["mixingLength"] = round(patch[f]["mixingLength"] * turb_scale, 6)
    write_all_fields(case, initial_values(), bcs)
    tr = {"end_time": end_time, "write_interval": WRITE_EVERY_VIDEO if video else WRITE_EVERY,
          "max_co": max_co, "max_dt": 0.1, "dt0": 0.005}
    write_case_files(case, max_iter=0, gravity=(0, -G, 0), transient=tr, **physics_kwargs(model))
    decompose_dict(case)
    meta = {"stage": 4, "dim": 2, "model": model, "h": h, "n_cells": mesh.n_cells(),
            "end_time": end_time, "average_from": average_from, "write_interval": tr["write_interval"],
            "max_co": max_co, "video": video, "cores": cores, "turb_scale": turb_scale or 1.0,
            "expected_steps": EXPECTED_STEPS[window_name or f"s4_2d_{tag}"],
            "rack_height": ROOM["racks"]["height"], "supply_C": ROOM["cooling_units"]["supply_temperature_C"],
            "racks": {"A": {"front": "rackAFront", "back": "rackABack"},
                      "B": {"front": "rackBFront", "back": "rackBBack"}},
            "vents": ["returnVentA", "returnVentB"], "tiles": ["tiles"]}
    _write(case / "case_info.json", json.dumps({"mesh": mesh.spec(), **meta}, indent=2))
    plan.append({"case": name, "cells": mesh.n_cells(), "steps": meta["expected_steps"],
                 "cores": cores, "dim": "2d"})


# ---------------------------------------------------------------------------
# 3D room
# ---------------------------------------------------------------------------
#   x levels: as in 2D;  z levels: 0 | 2.0 | 3.0
#   y levels: 0 | 2.1 | 2.7 | 3.3 | 3.9 | 4.5 | 5.1 | 7.2
#             (the two rows of 5 racks, 0.6 m each, centred along the 7.2 m room;
#              rows j = 1..5 hold rack number j)
def make_3d(h, model, plan, name, end_time, average_from, write_interval, cores):
    xs = xs_2d()
    L, rw, n_r = ROOM["room"]["length_y"], ROOM["racks"]["width"], ROOM["racks"]["racks_per_row"]
    y0 = round((L - n_r * rw) / 2, 10)
    ys = [0.0] + [round(y0 + k * rw, 10) for k in range(n_r + 1)] + [L]
    zs = [0.0, ROOM["racks"]["height"], ROOM["room"]["height_above_floor_z"]]
    nx = [round((xs[i + 1] - xs[i]) / h) for i in range(len(xs) - 1)]
    ny = [round((ys[j + 1] - ys[j]) / h) for j in range(len(ys) - 1)]
    nz = [round((zs[k + 1] - zs[k]) / h) for k in range(len(zs) - 1)]
    rack_rows = range(1, n_r + 1)
    racks = {(3, j, 0) for j in rack_rows} | {(5, j, 0) for j in rack_rows}
    active = [(i, j, k) for k in range(len(nz)) for j in range(len(ny)) for i in range(len(nx))
              if (i, j, k) not in racks]
    mesh = BoxMesh(xs, ys, zs, nx, ny, nz, active)
    act = set(active)

    # Sort every boundary face into a patch
    patches = {}

    def put(name, face):
        patches.setdefault(name, []).append(face)

    for (i, j, k) in active:
        for axis, side in (("x", 0), ("x", 1), ("y", 0), ("y", 1), ("z", 0), ("z", 1)):
            d = {"x": (1, 0, 0), "y": (0, 1, 0), "z": (0, 0, 1)}[axis]
            s = 1 if side else -1
            nb = (i + s * d[0], j + s * d[1], k + s * d[2])
            if nb in act:
                continue
            lev = {"x": i + side, "y": j + side, "z": k + side}[axis]
            face = {"x": ("x", lev, j, k), "y": ("y", i, lev, k), "z": ("z", i, j, lev)}[axis]
            if nb in racks:                       # a face of a rack
                row, r = ("A" if nb[0] == 3 else "B"), nb[1]
                if axis == "x":
                    front = (row == "A" and side == 0) or (row == "B" and side == 1)
                    put(f"rack{row}{r}{'Front' if front else 'Back'}", face)
                elif axis == "z":
                    put("rackTops", face)
                else:
                    put("rackSides", face)
            elif axis == "z" and lev == 0:
                put("tiles" if (i == 4 and j in rack_rows) else "floor", face)
            elif axis == "z" and lev == len(zs) - 1:
                if i in (1, 7) and j in rack_rows:
                    put("returnVentA" if i == 1 else "returnVentB", face)
                else:
                    put("ceiling", face)
            else:
                put("sideWalls", face)
    kind = {"tiles": "patch", "returnVentA": "patch", "returnVentB": "patch"}
    for pname, faces in patches.items():
        ptype = "patch" if (pname in kind or pname.endswith(("Front", "Back"))) else "wall"
        mesh.add_patch(pname, ptype, faces)

    # Boundary conditions: the 2D ones, with flows and heat per RACK (not per metre)
    b2 = BC["boundary_conditions"]
    m_rack = BC["values"]["rack_mass_flow_per_row_kg_s"] * rw            # kg/s per rack
    q_rack = ROOM["racks"]["power_per_rack_W"]
    phi = ROOM["cooling_units"]["airflow_ratio_to_racks"]
    bcs = {}
    for pname in patches:
        if pname.startswith("rack") and pname.endswith(("Front", "Back")):
            row = pname[4]
            src = json.loads(json.dumps(b2[f"rack{row}{'Front' if pname.endswith('Front') else 'Back'}"]))
            sign = -1 if pname.endswith("Front") else 1
            src["U"]["massFlowRate"] = round(sign * m_rack, 8)
            if pname.endswith("Back"):
                src["T"]["outletPatch"] = pname.replace("Back", "Front")
                src["T"]["Q"] = q_rack
            bcs[pname] = src
        elif pname == "tiles":
            src = json.loads(json.dumps(b2["tiles"]))
            src["U"]["massFlowRate"] = round(phi * m_rack * 2 * n_r, 8)
            bcs[pname] = src
        elif pname == "rackSides":
            bcs[pname] = b2["rackTops"]
        else:
            bcs[pname] = b2[pname]
    case = fresh(name)
    _write(case / "system" / "blockMeshDict", mesh.blockmesh_text())
    write_all_fields(case, initial_values(), bcs)
    tr = {"end_time": end_time, "write_interval": write_interval, "max_co": MAX_CO, "max_dt": 0.1,
          "dt0": 0.01}
    write_case_files(case, max_iter=0, gravity=(0, 0, -G), transient=tr, **physics_kwargs(model))
    decompose_dict(case)
    racks_info = {f"{row}{r}": {"front": f"rack{row}{r}Front", "back": f"rack{row}{r}Back"}
                  for row in "AB" for r in rack_rows}
    meta = {"stage": 4, "dim": 3, "model": model, "h": h, "n_cells": mesh.n_cells(),
            "end_time": end_time, "average_from": average_from, "write_interval": write_interval,
            "video": name.endswith("realizableKE"), "cores": cores,
            "expected_steps": EXPECTED_STEPS[name.rsplit("_", 1)[0] if "speedup" not in name else name],
            "rack_height": ROOM["racks"]["height"], "supply_C": ROOM["cooling_units"]["supply_temperature_C"],
            "racks": racks_info, "vents": ["returnVentA", "returnVentB"], "tiles": ["tiles"]}
    _write(case / "case_info.json", json.dumps({"mesh": mesh.spec(), **meta}, indent=2))
    plan.append({"case": name, "cells": mesh.n_cells(), "steps": meta["expected_steps"],
                 "cores": cores, "dim": "3d"})


def main():
    CASES.mkdir(exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    plan = []
    make_2d(0.05, "realizableKE", plan)
    make_2d(0.025, "realizableKE", plan, video=True)
    make_2d(0.0125, "realizableKE", plan, cores=4)
    for model in ("kOmegaSST", "kEpsilon", "buoyantKEpsilon"):
        make_2d(0.025, model, plan)
    # Inlet-turbulence sensitivity: intensity and length scale halved and doubled
    make_2d(0.025, "realizableKE", plan, turb_scale=0.5)
    make_2d(0.025, "realizableKE", plan, turb_scale=2.0)
    # Averaging-window and time-step test: 600 s from t = 0, Courant 2 and 1
    make_2d(0.05, "realizableKE", plan, window_name="s4_2d_h5cm_window_co2", max_co=2.0)
    make_2d(0.05, "realizableKE", plan, window_name="s4_2d_h5cm_window_co1", max_co=1.0)
    make_3d(0.10, "realizableKE", plan, "s4_3d_h10cm_realizableKE", END_TIME, AVERAGE_FROM, WRITE_EVERY, 6)
    make_3d(0.10, "realizableKE", plan, "s4_3d_speedup", SPEEDUP_END, 1e9, SPEEDUP_END, 1)

    # ---- Estimated run times on this laptop ---------------------------------------
    speed_file = PROJECT_DIR / "results" / "stage1" / "openfoam_speed.txt"
    scale = 1.0
    if speed_file.exists():               # laptop icoFoam speed / development machine (3.12 us)
        for line in speed_file.read_text().splitlines():
            if line.startswith("microseconds_per_cell_step"):
                scale = float(line.split(":")[1]) / 3.12
    print(f"{'case':34s} {'cells':>9s} {'steps':>7s} {'cores':>5s} {'time (est.)':>12s}")
    for p in plan:
        # Parallel efficiency assumed 75 % (measured by the speed-up test)
        eff = 1.0 if p["cores"] == 1 else 0.75
        sec = US_PER_CELL_STEP[p["dim"]] * 1e-6 * p["cells"] * p["steps"] * scale / (p["cores"] * eff)
        p["est_minutes"] = sec / 60
        print(f"{p['case']:34s} {p['cells']:>9,d} {p['steps']:>7,d} {p['cores']:>5d} {p['est_minutes']:>9.0f} min")
    two_d = [p for p in plan if p["dim"] == "2d"]
    print(f"2D cases with wsl/s4_run_room_cases.sh (6 cores): about "
          f"{max(p['est_minutes'] for p in two_d):.0f}-{1.3 * max(p['est_minutes'] for p in two_d):.0f} min "
          f"(the fine mesh on 4 cores sets the pace).")
    (OUT / "run_plan.json").write_text(json.dumps(plan, indent=2))
    print(f"Wrote {len(plan)} cases into {CASES}")


if __name__ == "__main__":
    main()
