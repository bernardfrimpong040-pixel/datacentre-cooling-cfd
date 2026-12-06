"""
s5b_01_make_cases.py  --  Stage 5b, step 1: write the cases of the second part
of the design study, and print how long each will take on this laptop.

All room cases are the Stage 5a room (scripts/s5a_01_make_design_cases.py,
whose make_case() writes them) with ONE change:

  Tile layouts and tile jets (500 s, averaged over 250-500 s, as Stage 5a)
    s5b_jet50        the same tile airflow through a 0.6 m strip down the middle
                     of the cold aisle: half the tile area, jets twice as fast
    s5b_jet33        the same through a 0.4 m strip: a third of the area
    s5b_tiles_mid    tiles only in front of racks 2-4 (none at the row ends)
    s5b_tiles_hot    20 % of the airflow leaves two tile-sized openings in the
                     hot aisles beside the middle racks (misplaced tiles)
  A second turbulence model (k-omega SST)
    s5b_sst_base, s5b_sst_phi0.9, s5b_sst_cac_phi0.9
  A cooling-unit failure (transient, 300 s, one frame per second, no average)
    s5b_fail         starts from the END of the Stage 5a baseline run: at t = 0
                     one of the two cooling units stops, so the tiles deliver
                     half the air (phi 1.10 -> 0.55) and its return grille
                     (returnVentB) passes no air
    s5b_fail_cac     the same, starting from the end of the cold-aisle
                     containment run s5a_cac
  The measured room of Stage 4b with LUMPED racks (scripts/s4b_03_...)
    s5b_kuzay_open_lumped_h10cm, s5b_kuzay_closed_lumped_h10cm
                     each rack's servers become one: their total airflow and
                     heat, drawn in and blown out evenly over the rack height

The failure cases need the final fields of s5a_base and s5a_cac: the WSL run
script (wsl/s5b_run_cases.sh) copies them in just before the run, with
wsl/s5b_start_from_run.py, so run Stage 5a first.

The tile strips are a stand-in for perforated tiles with a smaller open area
(same mass flow, smaller area, faster jets); a 10 cm mesh cannot resolve the
many small jets of a real tile.

Run time: about 5 seconds. It prints the estimated run time of every case.
"""

import importlib.util
import json
import sys
from contextlib import contextmanager
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


s5a = load("s5a_01", PROJECT_DIR / "scripts" / "s5a_01_make_design_cases.py")   # the room cases
s4b = load("s4b_03", PROJECT_DIR / "scripts" / "s4b_03_make_kuzay_cases.py")    # the measured room

CASES = PROJECT_DIR / "cases"
OUT = PROJECT_DIR / "results" / "stage5b"
STAGE = {"stage": "5b"}
# Settling (check C3). A case whose window has not settled at 500 s runs to 1000 s and
# is averaged over 750-1000 s (the Stage 5a rule); one that has still not settled at
# 1000 s runs to 1500 s and is averaged over 1250-1500 s. "Settled" means that the two
# halves of the window agree to 0.15 K, or, for a quantity that fluctuates more than
# that, to within twice the uncertainty of their difference (see checks/check_stage5b.py,
# C3). On the development machine this put the cases marked **LONG and **XLONG below
# on the longer runs. On the laptop the SST case at phi = 0.9 had not settled at 500 s
# (hottest band +0.548 K between the halves, limit 0.300 K), so by the same rule it
# runs to 1000 s as well.
LONG = {"end_time": 1000.0, "average_from": 750.0}
XLONG = {"end_time": 1500.0, "average_from": 1250.0}
FAIL = {"stage": "5b", "phi": 0.55, "failed_vent": "returnVentB", "end_time": 300.0, "average_from": 0.0,
        "write_interval": 1.0, "mean_fields": [], "video": True}

# Tile strips. The cold aisle runs from x = 2.4 to 3.6 m; a strip down its middle needs
# two more x levels. With them, the column numbers of everything to the right shift by
# two, so the column numbers that s5a_01 uses are changed to match (see strip_levels).
STRIPS = {"s5b_jet50": (2.7, 3.3), "s5b_jet33": (2.8, 3.2)}

# Time steps each case needed on the development machine (for the run-time estimate):
# faster air (tile jets, the door gaps of the containment failure case) means smaller steps.
DEV_STEPS = {"s5b_jet50": 16748, "s5b_jet33": 30372, "s5b_tiles_mid": 22665, "s5b_tiles_hot": 17503,
             "s5b_sst_base": 13084, "s5b_sst_phi0.9": 5977, "s5b_sst_cac_phi0.9": 25918,
             "s5b_fail": 3502, "s5b_fail_cac": 16113,
             "s5b_kuzay_open_lumped_h10cm": 4273, "s5b_kuzay_closed_lumped_h10cm": 4360}

VARIANTS = {
    "s5b_jet50": {**STAGE, "tile_cols": (6,), **LONG},
    "s5b_jet33": {**STAGE, "tile_cols": (6,), **XLONG},
    "s5b_tiles_mid": {**STAGE, "tile_rows": (3, 4, 5), **LONG},
    # columns 2 (x 0.9-1.1) and 8 (x 4.9-5.1) beside the rack backs, row 4 (the middle rack, rack 3)
    "s5b_tiles_hot": {**STAGE, "hot_tiles": ((2, 4), (8, 4)), "hot_tile_share": 0.2, **XLONG},
    "s5b_sst_base": {**STAGE, "model": "kOmegaSST", **LONG},
    "s5b_sst_phi0.9": {**STAGE, "model": "kOmegaSST", "phi": 0.9, **LONG},
    "s5b_sst_cac_phi0.9": {**STAGE, "model": "kOmegaSST", "phi": 0.9, "containment": "cac", **XLONG},
    "s5b_fail": {**FAIL, "start_from": "s5a_base"},
    "s5b_fail_cac": {**FAIL, "containment": "cac", "start_from": "s5a_cac"},
}


@contextmanager
def strip_levels(x0, x1):
    """Temporarily add the x levels x0 and x1 inside the cold aisle, and shift
    the column numbers of s5a_01 to match. The cells stay 10 cm cubes; only the
    blocks they are grouped in change."""
    keep = {k: getattr(s5a, k) for k in ("XS", "VENT_COLS", "PART_COLS", "RACK_COLS", "COLD_COL", "HOT_COLS")}
    xs = keep["XS"]
    i = xs.index(2.4) + 1
    s5a.XS = xs[:i] + [x0, x1] + xs[i:]           # ... 2.4 | x0 | x1 | 3.6 ...
    s5a.VENT_COLS, s5a.PART_COLS, s5a.RACK_COLS = (1, 11), (3, 9), (4, 8)
    s5a.COLD_COL = 6                              # the strip (only used for the tiles here)
    s5a.HOT_COLS = {"A": (0, 1, 2, 3), "B": (9, 10, 11, 12)}
    try:
        yield
    finally:
        for k, v in keep.items():
            setattr(s5a, k, v)


def main():
    CASES.mkdir(exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    plan = []
    for name, variant in VARIANTS.items():
        if name in STRIPS:
            with strip_levels(*STRIPS[name]):
                meta = s5a.make_case(name, plan, variant)
        else:
            meta = s5a.make_case(name, plan, variant)
        if name in DEV_STEPS:                    # time steps the development machine needed
            plan[-1]["steps"] = DEV_STEPS[name]
        print(f"{name:20s} phi {meta['phi']:.2f}  model {meta['model']:12s} tiles {meta['m_tiles_kg_s']:.3f} kg/s  "
              f"cells {meta['n_cells']:,}")
    for design in ("open", "closed"):
        s4b.make_case(design, 0.10, "realizableKE", plan, name=f"s5b_kuzay_{design}_lumped_h10cm", cores=2,
                      lumped=True, stage="5b")
    speed_file = PROJECT_DIR / "results" / "stage1" / "openfoam_speed.txt"
    scale = 1.0
    if speed_file.exists():               # laptop icoFoam speed / development machine (3.12 us)
        for line in speed_file.read_text().splitlines():
            if line.startswith("microseconds_per_cell_step"):
                scale = float(line.split(":")[1]) / 3.12
    print(f"{'case':32s} {'cells':>9s} {'steps':>7s} {'cores':>5s} {'time (est.)':>12s}")
    for p in plan:
        eff = 1.0 if p["cores"] == 1 else (0.85 if p["cores"] == 2 else 0.65)   # measured in Stage 4
        sec = 5.5e-6 * p["cells"] * p["steps"] * scale / (p["cores"] * eff)
        p["est_minutes"] = sec / 60
        print(f"{p['case']:32s} {p['cells']:>9,d} {p['steps']:>7,d} {p['cores']:>5d} {p['est_minutes']:>9.0f} min")
    total = sum(p["est_minutes"] for p in plan)
    print(f"With wsl/s5b_run_cases.sh (2 cases at a time): about {total / 2:.0f}-{1.25 * total / 2:.0f} min")
    (OUT / "run_plan.json").write_text(json.dumps(plan, indent=2))
    print(f"Wrote {len(plan)} cases into {CASES}")


if __name__ == "__main__":
    main()
