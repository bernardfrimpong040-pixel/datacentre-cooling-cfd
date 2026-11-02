"""
s4b_03_make_kuzay_cases.py  --  Stage 4b, step 3: write the OpenFOAM cases of our
SIMPLIFIED model of the measured data centre of Kuzay et al. (2022), and print
how long each will take.

The room (config/kuzay_room.json): 5.14 x 2.82 x 2.75 m, one row of four racks
and an in-row cooler standing on a 0.26 m platform; the row's back faces a
0.75 m hot aisle against the wall. Ten servers are switched on (their layout
files list 2.0 kW in total). In the "closed" state a full-height door closes
the open end of the hot aisle; in the "open" state it is absent.

How it is modelled (the Stage 2 boundary conditions, one level finer):
  * every LOADED SERVER is a pair of patches on the rack faces, over its own
    slots: air is drawn in at its front (mass flow rate = their listed volume
    flow x density) and blown out of its back with its own heat added
    (outletMappedUniformInletHeatAddition, Q = its listed power). So, unlike
    the black-box racks of Stage 4, the exhaust varies with height;
  * the rest of each rack face is a closed wall (unloaded equipment, blanks);
  * the cooler draws air in over its whole back face (fixed pressure, like the
    return grilles of Stage 4, but a fixed p_rgh because the face is vertical)
    and supplies 0.812 m3/s at 20.97 C from its front (their CRACConfigs);
  * walls, floor, ceiling, cabinets, the post beside the end of the row and
    the door are adiabatic walls.

Cases written into cases/ (transient buoyantPimpleFoam, as in Stage 4):
  s4b_open_h5cm_realizableKE      door open,   5 cm cells  (main result, video V4)
  s4b_closed_h5cm_realizableKE    door closed, 5 cm cells  (main result, video V4)
  s4b_open_h10cm_realizableKE     door open,   10 cm cells (mesh check)
  s4b_closed_h10cm_realizableKE   door closed, 10 cm cells (mesh check)
  s4b_open_h10cm_kOmegaSST        door open,   10 cm, the model Kuzay et al. used
                                  (on the 10 cm mesh, to keep the cost down;
                                  compare it with s4b_open_h10cm_realizableKE)
  s4b_open_h10cm_window           door open, 10 cm, run to 800 s from t = 0:
                                  shows when the room has settled

Vertical cells are one rack unit (46.45 mm, their U height) inside the racks'
height on the 5 cm mesh and mostly two units on the 10 cm mesh (single-unit
layers stay one cell), so every server's patch is a whole number of cells. The open far end of the room (x' > 2.96 m)
uses cells twice as wide.

Run time: about 3 seconds. It prints the estimated run time of every case.
"""

import csv
import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np

PROJECT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_DIR / "src"))
from foam_case import BoxMesh, write_all_fields, write_case_files, _write, header  # noqa: E402

CASES = PROJECT_DIR / "cases"
OUT = PROJECT_DIR / "results" / "stage4b"
GEOM = json.loads((PROJECT_DIR / "config" / "kuzay_room.json").read_text())
ASS = json.loads((PROJECT_DIR / "config" / "bc_assumptions.json").read_text())
BC = json.loads((PROJECT_DIR / "results" / "stage2" / "bc_2d_baseline.json").read_text())
RAW = PROJECT_DIR / "data" / "kuzay2022" / "raw"
KELVIN = 273.15
G = 9.81
R_AIR = 8314.462 / ASS["thermo"]["molar_mass_kg_per_kmol"]       # J/(kg K)
P0 = ASS["thermo"]["operating_pressure_Pa"]

# ---- Time settings (seconds of simulated time) ----------------------------------
# The room holds 5.14 x 2.82 x 2.75 = 39.9 m^3 minus solids, about 35 m^3; the
# cooler moves 0.812 m^3/s, so the air is replaced every ~43 s. Starting from
# 23 C (close to the expected mean) the room has settled after a few air changes;
# s4b_open_h10cm_window checks this over 800 s (check C3: the mean exhaust
# over 150-300 s and over 400-800 s must agree to 0.2 K), so we average over
# 150-300 s (3.5 air changes) after a spin-up of 150 s (3.5 air changes).
END_TIME = 300.0
AVERAGE_FROM = 150.0
WRITE_EVERY = 2.0
WINDOW_END = 800.0
MAX_CO = 2.0
T_START_C = 23.0

# Measured cost per cell and time step (development machine, Stage 4: 5.5 us in 3D)
US_PER_CELL_STEP = 5.5
EXPECTED_STEPS = {"h5cm": 16200, "h10cm": 4800, "window": 12500}  # from the development runs


def fresh(name):
    case = CASES / name
    if case.exists():
        shutil.rmtree(case)
    for sub in ("0", "constant", "system"):
        (case / sub).mkdir(parents=True)
    return case


def slot_z(s):
    """Height z' of the BOTTOM of rack slot s (slot 43 = the top of slot 42)."""
    rr = GEOM["rack_row"]
    return round(rr["slot1_bottom_z"] + (s - 1) * rr["u_height"], 6)


def servers(design):
    """Loaded servers of one design from their layout file:
    list of dicts rack, first slot, height (slots), power W, flow m3/s."""
    fname = "layout_previousDesign.csv" if design == "open" else "layout_retrofittedDesign.csv"
    out = []
    with open(RAW / fname) as f:
        for r in csv.DictReader(f):
            if float(r["pwrConsumption"]) > 0:
                out.append({"rack": int(r["Rack"]), "first": int(r["First Row"]), "height": int(r["Height"]),
                            "power_W": float(r["pwrConsumption"]), "flow_m3_s": float(r["Q"]),
                            "model": r["Model"]})
    return out


# ---------------------------------------------------------------------------
# Grid levels
# ---------------------------------------------------------------------------
#   x' levels: 0 | rack4 | rack3 | cooler | rack2 | rack1 | gap | door | open | cabinets | open
XS = [0.0, GEOM["racks_x"]["rack4"][1], GEOM["racks_x"]["rack3"][1], GEOM["cooler"]["x"][1],
      GEOM["racks_x"]["rack2"][1], GEOM["racks_x"]["rack1"][1], GEOM["door"]["x"][0], GEOM["door"]["x"][1],
      GEOM["cabinets"]["A"]["x"][0], GEOM["cabinets"]["A"]["x"][1], GEOM["room"]["length_x"]]
COLUMN_OF = {"rack4": 0, "rack3": 1, "cooler": 2, "rack2": 3, "rack1": 4}
DOOR_COL, CABINET_COL = 6, 8
FIRST_OPEN_COL = 7                    # from here on (x' > 2.96 m) the cells are twice as wide
#   y' levels: 0 | hot aisle | rack row (two parts) | cold side ...
YS = [0.0, GEOM["rack_row"]["y_back"], GEOM["cabinets"]["A"]["y"][1], GEOM["rack_row"]["y_front"],
      GEOM["cabinets"]["B"]["y"][0], GEOM["cabinets"]["B"]["y"][1], GEOM["room"]["width_y"]]
ROW_ROWS = (1, 2)                     # the rack row spans rows 1 and 2
#   z' levels: floor | platform top | slot bottoms where a server or the cooler
#   supply starts or ends | top of the racks | ceiling
SLOT_LEVELS = (1, 12, 25, 27, 29, 31, 33, 34, 35, 36, 37, 38, 39, 43)
ZS = [0.0, GEOM["platform"]["height"]] + [slot_z(s) for s in SLOT_LEVELS] + [GEOM["room"]["height_z"]]
RACK_LAYERS = range(1, len(ZS) - 2)   # layers 1..14 lie inside the racks' height (layer 1: the
                                      # 3.6 cm under the first slot, which holds no server)
TOP_LAYER = len(ZS) - 2               # layer 14: above the racks
assert abs(ZS[-2] - slot_z(43)) < 1e-9 and abs(slot_z(43) - GEOM["cooler"]["return_z"][1]) < 1e-3


def layer_slots():
    """For every rack layer k: the slots (first, last) it holds."""
    out = {1: None}                       # layer 1: below the first slot, no slots
    for k in RACK_LAYERS:
        if k >= 2:                        # layer k runs from slot SLOT_LEVELS[k-2] to below SLOT_LEVELS[k-1]
            out[k] = (SLOT_LEVELS[k - 2], SLOT_LEVELS[k - 1] - 1)
    return out


def server_layers(sv):
    """The rack layers that exactly cover a server's slots (error if they do not)."""
    want = set(range(sv["first"], sv["first"] + sv["height"]))
    ks = [k for k, ab in layer_slots().items() if ab and set(range(ab[0], ab[1] + 1)) <= want]
    got = set()
    for k in ks:
        a, b = layer_slots()[k]
        got |= set(range(a, b + 1))
    if got != want:
        raise ValueError(f"server in rack {sv['rack']} slot {sv['first']}: the z levels do not fit its slots")
    return ks


def cell_counts(h):
    """Cells per column, row and layer for cell size h (0.05 or 0.10 m)."""
    nx = [max(1, round((XS[i + 1] - XS[i]) / (h if i < FIRST_OPEN_COL else 2 * h))) for i in range(len(XS) - 1)]
    ny = [max(1, round((YS[j + 1] - YS[j]) / h)) for j in range(len(YS) - 1)]
    hz = GEOM["rack_row"]["u_height"] * (1 if h <= 0.05 else 2)       # 1 or 2 rack units
    nz = [max(1, round((ZS[k + 1] - ZS[k]) / (hz if k in RACK_LAYERS else h))) for k in range(len(ZS) - 1)]
    return nx, ny, nz


def solid_blocks(design):
    """The (i, j, k) boxes that are NOT air, with what they are."""
    solid = {}
    for i in range(len(XS) - 1):
        for j in range(len(YS) - 1):
            if XS[i + 1] <= GEOM["platform"]["x_end"] + 1e-9:
                solid[(i, j, 0)] = "platform"
    for i in COLUMN_OF.values():
        for j in ROW_ROWS:
            for k in RACK_LAYERS:
                solid[(i, j, k)] = "row"
    if design == "closed":
        for j in (0,) + ROW_ROWS:
            for k in range(1, len(ZS) - 1):
                solid[(DOOR_COL, j, k)] = "door"
    # A full-height post beside the end of rack 1, in front of the door position
    # (present in both of their meshes; it closes the gap between rack 1 and the door)
    for i in (5, 6):
        for k in range(1, len(ZS) - 1):
            solid.setdefault((i, 2, k), "post")
    for j in (0, 1, 4):                   # cabinet A spans rows 0-1, cabinet B row 4
        for k in range(0, TOP_LAYER):
            solid[(CABINET_COL, j, k)] = "cabinet"
    return solid


def lump(svs):
    """Stage 5b: one 'server' per rack over all 42 slots, with the rack's total
    power and airflow. Its exhaust leaves evenly over the whole rack back, as if
    the air of all its servers mixed in the space behind them before leaving."""
    out = []
    for rack in sorted({sv["rack"] for sv in svs}):
        mine = [sv for sv in svs if sv["rack"] == rack]
        out.append({"rack": rack, "first": 1, "height": 42, "model": "lumped rack",
                    "power_W": sum(sv["power_W"] for sv in mine),
                    "flow_m3_s": sum(sv["flow_m3_s"] for sv in mine)})
    return out


def make_case(design, h, model, plan, name=None, end_time=END_TIME, average_from=AVERAGE_FROM,
              cores=6, video=False, lumped=False, stage="4b"):
    nx, ny, nz = cell_counts(h)
    solid = solid_blocks(design)
    active = [(i, j, k) for k in range(len(ZS) - 1) for j in range(len(YS) - 1) for i in range(len(XS) - 1)
              if (i, j, k) not in solid]
    mesh = BoxMesh(XS, YS, ZS, nx, ny, nz, active)
    act = set(active)
    col_name = {v: k for k, v in COLUMN_OF.items()}

    # Which server (if any) owns rack column i, layer k
    svs = servers(design)
    if lumped:                                            # Stage 5b: one lumped "server" per rack
        svs = lump(svs)
    owner = {}
    for sv in svs:
        sv["name"] = f"rack{sv['rack']}u{sv['first']}"
        for k in server_layers(sv):
            owner[(COLUMN_OF[f"rack{sv['rack']}"], k)] = sv["name"]
    supply_from = ZS.index(slot_z(12))                    # the cooler supply starts at slot 12
    return_from = ZS.index(slot_z(1))                     # its return at slot 1

    # ---- Sort every boundary face into a patch --------------------------------
    patches = {}

    def put(pname, face):
        patches.setdefault(pname, []).append(face)

    for (i, j, k) in active:
        for axis, side in (("x", 0), ("x", 1), ("y", 0), ("y", 1), ("z", 0), ("z", 1)):
            d = {"x": (1, 0, 0), "y": (0, 1, 0), "z": (0, 0, 1)}[axis]
            s = 1 if side else -1
            nb = (i + s * d[0], j + s * d[1], k + s * d[2])
            if nb in act:
                continue
            lev = {"x": i + side, "y": j + side, "z": k + side}[axis]
            face = {"x": ("x", lev, j, k), "y": ("y", i, lev, k), "z": ("z", i, j, lev)}[axis]
            what = solid.get(nb)
            if what is None:                                  # the outside of the room
                put("floor" if (axis == "z" and lev == 0) else
                    "ceiling" if axis == "z" else "walls", face)
            elif what == "platform":
                put("floor", face)
            elif what == "door":
                put("door", face)
            elif what == "cabinet":
                put("cabinets", face)
            elif what == "post":
                put("rowEndPost", face)
            elif axis == "y":                                 # a face of the rack row
                ci, kk = nb[0], nb[2]
                back = (side == 1)                            # our cell is in the hot aisle
                if col_name[ci] == "cooler":
                    if back and kk >= return_from:
                        put("coolerReturn", face)
                    elif back:
                        put("rackFaces", face)
                    elif kk >= supply_from:
                        put("coolerSupply", face)
                    else:
                        put("rackFaces", face)
                elif (ci, kk) in owner:
                    put(owner[(ci, kk)] + ("Back" if back else "Front"), face)
                else:
                    put("rackFaces", face)
            elif axis == "z":
                put("rackTops", face)
            else:
                put("rackFaces", face)                        # the end of the row
    open_patches = {"coolerSupply", "coolerReturn"} | {p for p in patches if p.endswith(("Front", "Back"))}
    for pname, faces in patches.items():
        mesh.add_patch(pname, "patch" if pname in open_patches else "wall", faces)

    # ---- Boundary conditions -------------------------------------------------------
    b2 = BC["boundary_conditions"]
    t_sup = GEOM["cooler"]["supply_temperature_K"]
    rho_sup = P0 / (R_AIR * t_sup)
    m_cooler = rho_sup * GEOM["cooler"]["flow_m3_s"]
    u_h = GEOM["rack_row"]["u_height"]
    wall = b2["sideWalls"]
    bcs = {}
    for sv in svs:
        width = GEOM["racks_x"][f"rack{sv['rack']}"][1] - GEOM["racks_x"][f"rack{sv['rack']}"][0]
        height = sv["height"] * u_h
        d_h = 2 * width * height / (width + height)          # hydraulic diameter of the opening
        m = rho_sup * sv["flow_m3_s"]
        sv["m_kg_s"], sv["dT_K"] = m, sv["power_W"] / (m * BC_CP)
        front = json.loads(json.dumps(b2["rackAFront"]))
        front["U"]["massFlowRate"] = round(-m, 8)
        front["U"]["rhoInlet"] = round(rho_sup, 4)
        front["T"]["inletValue"] = t_sup
        back = json.loads(json.dumps(b2["rackABack"]))
        back["U"]["massFlowRate"] = round(m, 8)
        back["U"]["rhoInlet"] = round(rho_sup, 4)
        back["T"]["outletPatch"] = sv["name"] + "Front"
        back["T"]["Q"] = sv["power_W"]
        for f in ("epsilon", "omega"):
            back[f]["mixingLength"] = round(0.07 * d_h, 5)
        bcs[sv["name"] + "Front"], bcs[sv["name"] + "Back"] = front, back
    sup = json.loads(json.dumps(b2["tiles"]))
    sup["U"]["massFlowRate"] = round(m_cooler, 8)
    sup["U"]["rhoInlet"] = round(rho_sup, 4)
    sup["T"]["value"] = t_sup
    w_c = GEOM["cooler"]["x"][1] - GEOM["cooler"]["x"][0]
    h_c = GEOM["cooler"]["supply_z"][1] - GEOM["cooler"]["supply_z"][0]
    for f in ("epsilon", "omega"):
        sup[f]["mixingLength"] = round(0.07 * 2 * w_c * h_c / (w_c + h_c), 5)
    ret = json.loads(json.dumps(b2["returnVentA"]))
    # The return face is VERTICAL: a uniform p (prghPressure) would not be in
    # hydrostatic balance with the room and would pull air in at its bottom and
    # push it out at its top. A uniform p_rgh = p - rho g z is in balance.
    ret["p_rgh"] = {"type": "fixedValue", "value": P0}
    ret["T"]["inletValue"] = t_sup + 2.0
    bcs["coolerSupply"], bcs["coolerReturn"] = sup, ret
    for pname in patches:
        if pname not in bcs:
            bcs[pname] = b2["floor"] if pname == "floor" else b2["ceiling"] if pname == "ceiling" else \
                b2["rackTops"] if pname == "rackTops" else wall

    tag = f"h{round(h * 100)}cm"
    name = name or f"s4b_{design}_{tag}_{model}"
    case = fresh(name)
    _write(case / "system" / "blockMeshDict", mesh.blockmesh_text())
    t0 = T_START_C + KELVIN
    rho0 = P0 / (R_AIR * t0)
    tt = BC["values"]["tile_turbulence"]
    init = {"U": (0, 0, 0), "p_rgh": P0, "p": P0, "T": t0, "k": round(tt["k"], 8),
            "epsilon": round(tt["epsilon"], 8), "omega": round(tt["omega"], 6), "nut": 0, "alphat": 0}
    write_all_fields(case, init, bcs)
    write_hydrostatic_p(case, mesh, rho0)
    tr = {"end_time": end_time, "write_interval": WRITE_EVERY, "max_co": MAX_CO, "max_dt": 0.1, "dt0": 0.005}
    th = ASS["thermo"]
    write_case_files(case, max_iter=0, gravity=(0, 0, -G), transient=tr, mu=th["dynamic_viscosity_Pa_s"],
                     Pr=th["prandtl_laminar"], cp=BC_CP, molar_mass=th["molar_mass_kg_per_kmol"],
                     eos=th["equation_of_state_baseline"], turbulence=model)
    _write(case / "system" / "decomposeParDict",
           header("dictionary", "decomposeParDict", "system") +
           "numberOfSubdomains 1;\nmethod          simple;\n"
           "simpleCoeffs\n{\n    n               (1 1 1);\n    delta           0.001;\n}\n")
    key = "window" if end_time > END_TIME else tag
    meta = {"stage": stage, **({"lumped": True} if lumped else {}), "dim": 3, "design": design, "model": model, "h": h, "n_cells": mesh.n_cells(),
            "end_time": end_time, "average_from": average_from, "write_interval": WRITE_EVERY,
            "max_co": MAX_CO, "video": video, "cores": cores, "expected_steps": EXPECTED_STEPS[key],
            "rack_height": slot_z(43), "supply_C": t_sup - KELVIN, "m_cooler_kg_s": m_cooler,
            "rho_supply": rho_sup, "it_power_W": sum(sv["power_W"] for sv in svs),
            "racks": {sv["name"]: {"front": sv["name"] + "Front", "back": sv["name"] + "Back"} for sv in svs},
            "servers": svs, "vents": ["coolerReturn"], "tiles": ["coolerSupply"],
            "door": design == "closed", "split": "x"}
    _write(case / "case_info.json", json.dumps({"mesh": mesh.spec(), **meta}, indent=2))
    plan.append({"case": name, "cells": mesh.n_cells(), "steps": meta["expected_steps"], "cores": cores})
    return meta


BC_CP = json.loads((PROJECT_DIR / "config" / "room_baseline.json").read_text())["air"]["cp"]


def write_hydrostatic_p(case, mesh, rho0):
    """Start from still air in hydrostatic balance: p = p0 - rho0 g z' (so that
    p_rgh = p - rho g z' is uniform and equal to its value at the cooler
    return). buoyantPimpleFoam computes its starting p_rgh from p, so p is the
    field that must be balanced; with a uniform p the first time steps would
    see a 32 Pa imbalance between floor and ceiling."""
    z = mesh.cell_centres()[:, 2]
    vals = P0 - rho0 * G * z
    path = Path(case) / "0" / "p"
    text = path.read_text()
    body = "nonuniform List<scalar>\n" + f"{len(vals)}\n(\n" + "\n".join(f"{v:.4f}" for v in vals) + "\n)\n"
    text = text.replace(f"internalField   uniform {P0};", f"internalField   {body};", 1)
    if "nonuniform" not in text:
        raise RuntimeError("could not write the hydrostatic starting pressure")
    _write(path, text)


def main():
    CASES.mkdir(exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    plan = []
    for design in ("open", "closed"):
        meta = make_case(design, 0.05, "realizableKE", plan, video=True)
        make_case(design, 0.10, "realizableKE", plan, cores=2)
        if design == "open":
            q = meta["it_power_W"]
            print(f"Loaded servers ({design}): {len(meta['servers'])}, {q:.0f} W; cooler "
                  f"{meta['m_cooler_kg_s']:.4f} kg/s at {meta['supply_C']:.2f} C")
            for sv in meta["servers"]:
                print(f"   rack {sv['rack']} slots {sv['first']}-{sv['first'] + sv['height'] - 1}: "
                      f"{sv['power_W']:5.0f} W, {sv['flow_m3_s'] * 1000:5.1f} L/s, heats its air by {sv['dT_K']:4.1f} K")
            print(f"   ideal return temperature: {meta['supply_C'] + q / (meta['m_cooler_kg_s'] * BC_CP):.2f} C")
    make_case("open", 0.10, "kOmegaSST", plan, cores=2)
    make_case("open", 0.10, "realizableKE", plan, name="s4b_open_h10cm_window", end_time=WINDOW_END,
              average_from=0.0, cores=2)

    # ---- Estimated run times on this laptop ---------------------------------------
    speed_file = PROJECT_DIR / "results" / "stage1" / "openfoam_speed.txt"
    scale = 1.0
    if speed_file.exists():               # laptop icoFoam speed / development machine (3.12 us)
        for line in speed_file.read_text().splitlines():
            if line.startswith("microseconds_per_cell_step"):
                scale = float(line.split(":")[1]) / 3.12
    print(f"{'case':34s} {'cells':>9s} {'steps':>7s} {'cores':>5s} {'time (est.)':>12s}")
    for p in plan:
        eff = 1.0 if p["cores"] == 1 else (0.85 if p["cores"] == 2 else 0.65)   # measured in Stage 4
        sec = US_PER_CELL_STEP * 1e-6 * p["cells"] * p["steps"] * scale / (p["cores"] * eff)
        p["est_minutes"] = sec / 60
        print(f"{p['case']:34s} {p['cells']:>9,d} {p['steps']:>7,d} {p['cores']:>5d} {p['est_minutes']:>9.0f} min")
    total = sum(p["est_minutes"] for p in plan)
    print(f"With wsl/s4b_run_kuzay_cases.sh (2 cases at a time): about {total / 2:.0f}-{1.25 * total / 2:.0f} min "
          f"({total:.0f} min one after the other)")
    (OUT / "run_plan.json").write_text(json.dumps(plan, indent=2))
    print(f"Wrote {len(plan)} cases into {CASES}")


if __name__ == "__main__":
    main()
