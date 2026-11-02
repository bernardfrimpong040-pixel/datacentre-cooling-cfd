"""
s5a_01_make_design_cases.py  --  Stage 5a, step 1: write the 3D design-study
cases of the baseline room, and print how long each will take on this laptop.

Every case is the Stage 4 3D room (10 cm cells, realizable k-epsilon,
buoyantPimpleFoam, 500 s, averaged over 250-500 s; four slow-settling cases
1000 s, averaged over 750-1000 s, see LONG below) with ONE change:

  s5a_base           the baseline again, now with the exhaust tracer (below)
  s5a_phi0.8 ... 1.3 cooling airflow ratio phi = 0.8, 0.9, 1.0, 1.3 (baseline 1.10)
  s5a_cac            cold-aisle containment: a roof over the cold aisle at the
                     rack tops and doors at both ends of it
  s5a_hac            hot-aisle containment: a partition from the rack tops to
                     just below the ceiling along each hot aisle, and doors at
                     both ends of the hot aisles
  s5a_cac_phi0.9     cold-aisle containment with 10 % too little air
  s5a_hac_phi0.9     hot-aisle containment with 10 % too little air
  s5a_blank          missing blanking panels: a 0.2 m gap through every rack,
                     1.3-1.5 m above the floor, across its full width
  s5a_hotrack        one 15 kW rack (A3, the middle of row A) among 5 kW racks,
                     with the cooling airflow unchanged (the room's phi falls
                     from 1.10 to 0.92)

The containment is never airtight: the doors stop 0.1 m short of the roof
(cold aisle) and the partitions 0.1 m short of the ceiling (hot aisle). With
fixed server flows a perfectly sealed aisle would leave the surplus (or the
shortfall) of cooling air nowhere to go; real containment leaks in the same
places, through door gaps and around panels.

For the EXHAUST TRACER (scripts/s5a_02_tracer.py) every case also keeps the
time averages, over the averaging window, of the mass flux through every
cell face (phi) and of the turbulent viscosity (nut): the collector adds them
up frame by frame (case_info "mean_fields"). The tracer is a passive scalar
that is 1 in the air leaving every rack back and 0 in the air leaving the
tiles, carried by that mean flow and spread by the turbulence; at a rack
inlet it is the recirculation fraction r, and at the return grilles 1 - (its
value) is the bypass fraction b (Stage 1, Section 3). (OpenFOAM can solve such
a tracer during the run with its scalarTransport function object, but the
OpenFOAM build on the development machine cannot run function objects, so the
tracer could not be tested there; it is solved afterwards in Python instead.)

Run time: about 3 seconds. It prints the estimated run time of every case.
"""

import importlib.util
import json
import sys
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_DIR / "src"))
from foam_case import BoxMesh, write_all_fields, write_case_files, _write  # noqa: E402

_spec = importlib.util.spec_from_file_location("s4_01", PROJECT_DIR / "scripts" / "s4_01_make_room_cases.py")
s4 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s4)          # the Stage 4 helpers: initial values, physics, decomposition

CASES = PROJECT_DIR / "cases"
OUT = PROJECT_DIR / "results" / "stage5a"
ROOM, BC = s4.ROOM, s4.BC
H = 0.10                    # cell size (m), as the Stage 4 3D room
END_TIME = s4.END_TIME      # 500 s
AVERAGE_FROM = s4.AVERAGE_FROM   # 250 s
WRITE_EVERY = s4.WRITE_EVERY     # 2 s
EXPECTED_STEPS = 6050       # the Stage 4 3D room (development machine)
US_PER_CELL_STEP = 5.5

# ---------------------------------------------------------------------------
# Grid levels (all multiples of 0.1 m, so every block is whole 10 cm cells)
# ---------------------------------------------------------------------------
#   x: wall | hot aisle A (vent at 0.3-0.9) | partition | rack A | cold aisle | rack B | partition | hot aisle B | wall
XS = [0.0, 0.3, 0.9, 1.1, 1.2, 2.4, 3.6, 4.8, 4.9, 5.1, 5.7, 6.0]
VENT_COLS, PART_COLS, RACK_COLS, COLD_COL = (1, 9), (3, 7), (4, 6), 5
HOT_COLS = {"A": (0, 1, 2, 3), "B": (7, 8, 9, 10)}
#   y: end space | door | racks 1..5 (rows 2..6) | door | end space
YS = [0.0, 2.0, 2.1, 2.7, 3.3, 3.9, 4.5, 5.1, 5.2, 7.2]
RACK_ROWS, DOOR_ROWS = range(2, 7), (1, 7)
#   z: floor | 1.3-1.5 blanking gap | 1.9-2.0 door gap | 2.0 rack top | 2.1 roof | 2.9 | ceiling 3.0
ZS = [0.0, 1.3, 1.5, 1.9, 2.0, 2.1, 2.9, 3.0]
RACK_LAYERS, GAP_LAYER, ROOF_LAYER = range(0, 4), 1, 4


def rack_name(i, j):
    return f"{'A' if i == RACK_COLS[0] else 'B'}{j - 1}"


def solid_blocks(variant):
    """{(i, j, k): what} for every box that is not air."""
    solid = {}
    for i in RACK_COLS:
        for j in RACK_ROWS:
            for k in RACK_LAYERS:
                if variant.get("blank") and k == GAP_LAYER:
                    continue                                  # the missing blanking panels
                solid[(i, j, k)] = "rack"
    if variant.get("containment") == "cac":
        for j in DOOR_ROWS:
            for k in range(0, 3):                             # doors 0-1.9 m (gap 1.9-2.0 m)
                solid[(COLD_COL, j, k)] = "containment"
        for j in range(DOOR_ROWS[0], DOOR_ROWS[1] + 1):
            solid[(COLD_COL, j, ROOF_LAYER)] = "containment"  # roof 2.0-2.1 m
    if variant.get("containment") == "hac":
        for row in "AB":
            p = PART_COLS[0] if row == "A" else PART_COLS[1]
            for j in RACK_ROWS:
                for k in (4, 5):                              # partition 2.0-2.9 m (gap 2.9-3.0 m)
                    solid[(p, j, k)] = "containment"
            for j in DOOR_ROWS:
                for i in HOT_COLS[row]:
                    for k in range(0, 6):                     # end doors 0-2.9 m
                        solid[(i, j, k)] = "containment"
    return solid


def make_case(name, plan, variant, cores=6):
    nx = [round((XS[i + 1] - XS[i]) / H) for i in range(len(XS) - 1)]
    ny = [round((YS[j + 1] - YS[j]) / H) for j in range(len(YS) - 1)]
    nz = [round((ZS[k + 1] - ZS[k]) / H) for k in range(len(ZS) - 1)]
    solid = solid_blocks(variant)
    active = [(i, j, k) for k in range(len(nz)) for j in range(len(ny)) for i in range(len(nx))
              if (i, j, k) not in solid]
    mesh = BoxMesh(XS, YS, ZS, nx, ny, nz, active)
    act = set(active)

    patches = {}

    def put(pname, face):
        patches.setdefault(pname, []).append(face)

    for (i, j, k) in active:
        in_rack = i in RACK_COLS and j in RACK_ROWS and k in RACK_LAYERS   # a cell of the blanking gap
        for axis, side in (("x", 0), ("x", 1), ("y", 0), ("y", 1), ("z", 0), ("z", 1)):
            d = {"x": (1, 0, 0), "y": (0, 1, 0), "z": (0, 0, 1)}[axis]
            s = 1 if side else -1
            nb = (i + s * d[0], j + s * d[1], k + s * d[2])
            if nb in act:
                continue
            lev = {"x": i + side, "y": j + side, "z": k + side}[axis]
            face = {"x": ("x", lev, j, k), "y": ("y", i, lev, k), "z": ("z", i, j, lev)}[axis]
            what = solid.get(nb)
            if what == "containment":
                put("containment", face)
            elif what == "rack" and in_rack:
                put("rackInternal", face)                     # walls of the blanking gap
            elif what == "rack":
                row, r = ("A" if nb[0] == RACK_COLS[0] else "B"), nb[1] - 1
                if axis == "x":
                    front = (row == "A" and side == 0) or (row == "B" and side == 1)
                    put(f"rack{row}{r}{'Front' if front else 'Back'}", face)
                elif axis == "z":
                    put("rackTops" if side == 0 else "floor", face)
                else:
                    put("rackSides", face)
            elif axis == "z" and lev == 0:
                # Perforated tiles: by default the whole cold aisle in front of the racks.
                # Stage 5b moves them with the optional variant entries "tile_cols" and
                # "tile_rows", and puts some in the hot aisles with "hot_tiles".
                if i in variant.get("tile_cols", (COLD_COL,)) and j in variant.get("tile_rows", RACK_ROWS):
                    put("tiles", face)
                elif (i, j) in variant.get("hot_tiles", ()):
                    put("tilesHot", face)                     # tiles put in a hot aisle by mistake
                else:
                    put("floor", face)
            elif axis == "z" and lev == len(ZS) - 1:
                if i in VENT_COLS and j in RACK_ROWS:
                    put("returnVentA" if i == VENT_COLS[0] else "returnVentB", face)
                else:
                    put("ceiling", face)
            else:
                put("sideWalls", face)
    open_types = {"tiles", "tilesHot", "returnVentA", "returnVentB"} - {variant.get("failed_vent")}
    for pname, faces in patches.items():
        ptype = "patch" if (pname in open_types or pname.endswith(("Front", "Back"))) else "wall"
        mesh.add_patch(pname, ptype, faces)

    # ---- Boundary conditions (Stage 4 3D, per rack) --------------------------------
    b2 = BC["boundary_conditions"]
    rw = ROOM["racks"]["width"]
    m_rack0 = BC["values"]["rack_mass_flow_per_row_kg_s"] * rw        # kg/s per 5 kW rack (12 K rise)
    q_rack0 = ROOM["racks"]["power_per_rack_W"]
    phi = variant.get("phi", ROOM["cooling_units"]["airflow_ratio_to_racks"])
    power = {f"{row}{r}": q_rack0 for row in "AB" for r in range(1, 6)}
    power.update(variant.get("power", {}))
    m_rack = {k: m_rack0 * q / q_rack0 for k, q in power.items()}       # same 12 K rise for every rack
    # Tiles: phi x the BASELINE rack flow (the cooling plant is unchanged by a hot rack).
    # With "hot_tiles" (Stage 5b) the share "hot_tile_share" of it leaves the tiles in the hot aisles.
    m_tiles = phi * m_rack0 * 10
    hot_share = variant.get("hot_tile_share", 0.0)
    wall = {**b2["rackTops"]}
    bcs = {}
    for pname in patches:
        if pname.startswith("rack") and pname.endswith(("Front", "Back")):
            row, r = pname[4], pname[5]
            src = json.loads(json.dumps(b2[f"rack{row}{'Front' if pname.endswith('Front') else 'Back'}"]))
            sign = -1 if pname.endswith("Front") else 1
            src["U"]["massFlowRate"] = round(sign * m_rack[row + r], 8)
            if pname.endswith("Back"):
                src["T"]["outletPatch"] = pname.replace("Back", "Front")
                src["T"]["Q"] = power[row + r]
            bcs[pname] = src
        elif pname in ("tiles", "tilesHot"):
            src = json.loads(json.dumps(b2["tiles"]))
            share = hot_share if pname == "tilesHot" else 1.0 - hot_share
            src["U"]["massFlowRate"] = round(m_tiles * share, 8)
            bcs[pname] = src
        elif pname == variant.get("failed_vent"):              # a failed cooling unit (Stage 5b):
            bcs[pname] = wall                                   # its return grille passes no air
        elif pname in b2:
            bcs[pname] = b2[pname]
        else:                                                   # rackInternal, containment
            bcs[pname] = wall

    case = s4.fresh(name)
    _write(case / "system" / "blockMeshDict", mesh.blockmesh_text())
    write_all_fields(case, s4.initial_values(), bcs)
    end_time = variant.get("end_time", END_TIME)
    average_from = variant.get("average_from", AVERAGE_FROM)
    write_every = variant.get("write_interval", WRITE_EVERY)
    tr = {"end_time": end_time, "write_interval": write_every, "max_co": s4.MAX_CO, "max_dt": 0.1, "dt0": 0.01}
    write_case_files(case, max_iter=0, gravity=(0, 0, -s4.G), transient=tr,
                     **s4.physics_kwargs(variant.get("model", "realizableKE")))
    s4.decompose_dict(case)
    racks_info = {}
    for row in "AB":
        for r in range(1, 6):
            racks_info[f"{row}{r}"] = {"front": f"rack{row}{r}Front", "back": f"rack{row}{r}Back",
                                       "y": [YS[r + 1], YS[r + 2]], "power_W": power[f"{row}{r}"],
                                       "m_kg_s": m_rack[f"{row}{r}"]}
    meta = {"stage": variant.get("stage", "5a"), "dim": 3, "model": variant.get("model", "realizableKE"), "h": H,
            "n_cells": mesh.n_cells(), "end_time": end_time, "average_from": average_from,
            "write_interval": write_every, "video": variant.get("video", False), "cores": cores,
            "expected_steps": round(EXPECTED_STEPS * end_time / END_TIME), "rack_height": ROOM["racks"]["height"],
            "supply_C": ROOM["cooling_units"]["supply_temperature_C"], "phi": phi,
            "m_tiles_kg_s": m_tiles, "q_total_W": sum(power.values()), "variant": variant,
            "racks": racks_info,
            "vents": [v for v in ("returnVentA", "returnVentB") if v != variant.get("failed_vent")],
            "tiles": ["tiles"] + (["tilesHot"] if "tilesHot" in patches else []),
            "mean_fields": variant.get("mean_fields", ["phi", "nut"]), "split": "y"}
    _write(case / "case_info.json", json.dumps({"mesh": mesh.spec(), **meta}, indent=2))
    plan.append({"case": name, "cells": mesh.n_cells(), "steps": meta["expected_steps"], "cores": cores})
    return meta


# Four cases had not settled by 500 s on the development machine (check C3: the
# two halves of the 250-500 s window differed by more than 0.15 K, by up to 0.85 K):
# with phi = 1.0 the hottest inlets were still falling; with hot-aisle containment
# the room outside the hot aisles fills and empties only through the 0.1 m leaks,
# so it changes slowly; and with the blanking gaps the hottest inlet band (behind
# the gaps) swings by about 1 K from one frame to the next. By the rule fixed before
# running them again, such cases run to 1000 s and are averaged over 750-1000 s.
# On the author's laptop (OpenFOAM v2606) the baseline also failed C3 at 500 s
# (room mean still falling by 0.17 K between the halves), so it is a 1000 s case too.
LONG = {"end_time": 1000.0, "average_from": 750.0}

VARIANTS = {
    "s5a_base": {"video": True, **LONG},
    "s5a_phi0.8": {"phi": 0.8},
    "s5a_phi0.9": {"phi": 0.9},
    "s5a_phi1.0": {"phi": 1.0, **LONG},
    "s5a_phi1.3": {"phi": 1.3},
    "s5a_cac": {"containment": "cac", "video": True},
    "s5a_hac": {"containment": "hac", "video": True, **LONG},
    "s5a_cac_phi0.9": {"containment": "cac", "phi": 0.9, "video": True},
    "s5a_hac_phi0.9": {"containment": "hac", "phi": 0.9, "video": True, **LONG},
    "s5a_blank": {"blank": True, "video": True, **LONG},
    "s5a_hotrack": {"power": {"A3": 15000.0}},
}


def main():
    CASES.mkdir(exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    plan = []
    for name, variant in VARIANTS.items():
        meta = make_case(name, plan, variant)
        print(f"{name:16s} phi {meta['phi']:.2f}  heat {meta['q_total_W'] / 1000:5.1f} kW  "
              f"tiles {meta['m_tiles_kg_s']:.3f} kg/s  cells {meta['n_cells']:,}")
    speed_file = PROJECT_DIR / "results" / "stage1" / "openfoam_speed.txt"
    scale = 1.0
    if speed_file.exists():               # laptop icoFoam speed / development machine (3.12 us)
        for line in speed_file.read_text().splitlines():
            if line.startswith("microseconds_per_cell_step"):
                scale = float(line.split(":")[1]) / 3.12
    print(f"{'case':18s} {'cells':>9s} {'steps':>7s} {'cores':>5s} {'time (est.)':>12s}")
    for p in plan:
        sec = US_PER_CELL_STEP * 1e-6 * p["cells"] * p["steps"] * scale / (p["cores"] * 0.65)
        p["est_minutes"] = sec / 60
        print(f"{p['case']:18s} {p['cells']:>9,d} {p['steps']:>7,d} {p['cores']:>5d} {p['est_minutes']:>9.0f} min")
    total = sum(p["est_minutes"] for p in plan)
    print(f"With wsl/s5a_run_design_cases.sh (2 cases at a time): about {total / 2:.0f}-{1.25 * total / 2:.0f} min")
    (OUT / "run_plan.json").write_text(json.dumps(plan, indent=2))
    print(f"Wrote {len(plan)} cases into {CASES}")


if __name__ == "__main__":
    main()
