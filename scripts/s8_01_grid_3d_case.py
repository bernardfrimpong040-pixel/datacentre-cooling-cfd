"""
s8_01_grid_3d_case.py  --  3D grid-independence study, step 1: write the 3D baseline
room on a 5 cm mesh (the 10 cm baseline halved in every direction).

Why 5 cm: the room's dimensions (0.3 m grilles and ceiling strips, 0.6 m racks,
1.0/1.2/2.0 m aisles and heights) are whole numbers of 10 cm and of 5 cm cells, but
not of any size in between, so 5 cm is the only finer mesh that keeps the geometry
exactly the same. 10 cm -> 5 cm is a refinement ratio r = 2.

The case is written by the SAME function as the 10 cm baseline (make_3d in
scripts/s4_01_make_room_cases.py): same boundary conditions, schemes, Courant limit
(2), run length (500 s) and averaging window (250-500 s). Only the cell size differs.
Its results go to results/stage8/runs/ so that the Stage 4 checks are not affected.

How to run (from the project folder, Windows PowerShell):
    python scripts\\s8_01_grid_3d_case.py 12        # 12 = cores to use (default 12)
    wsl -d Ubuntu-24.04 bash wsl/s4_run_room.sh cases/s8_3d_h5cm_realizableKE
    python scripts\\s8_03_grid_3d_analyse.py

Run time of this script: about 2 seconds. The CFD run itself: about 3 hours on 12
cores (921,600 cells, about 12,000 time steps); peak memory about 6 GB; frames on
disk about 2 GB.
"""

import importlib.util
import json
import sys
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent

# Load the Stage 4 case writer as a module, so the 5 cm case is built by exactly
# the same code as the 10 cm baseline (nothing is copied)
_spec = importlib.util.spec_from_file_location("s4_01", PROJECT_DIR / "scripts" / "s4_01_make_room_cases.py")
s4 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s4)

NAME = "s8_3d_h5cm_realizableKE"
H = 0.05                                    # cell size (m)


def main():
    cores = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    # Expected time steps: the 10 cm baseline took about 6,070 steps for 500 s; with
    # cells half as big the Courant limit halves the time step, so about twice as many
    s4.EXPECTED_STEPS[NAME.rsplit("_", 1)[0]] = 2 * s4.EXPECTED_STEPS["s4_3d_h10cm"]
    s4.CASES.mkdir(exist_ok=True)
    plan = []
    s4.make_3d(H, "realizableKE", plan, NAME, s4.END_TIME, s4.AVERAGE_FROM, s4.WRITE_EVERY, cores)

    # Send the results to results/stage8/runs/<name> (the run script reads "stage")
    info_file = s4.CASES / NAME / "case_info.json"
    info = json.loads(info_file.read_text())
    info["stage"] = 8
    info_file.write_text(json.dumps(info, indent=2))

    p = plan[0]
    # Estimated run time from the laptop's own 10 cm baseline (results/stage4)
    base = json.loads((PROJECT_DIR / "results" / "stage4" / "room_summary.json").read_text())
    c10 = base["runs"]["s4_3d_h10cm_realizableKE"]["cost"]
    us = c10["wall_s"] * c10["cores"] / (c10["cells"] * c10["steps"])       # core-seconds per cell-step
    est_h = us * p["cells"] * p["steps"] / cores / 3600
    print(f"Wrote {s4.CASES / NAME}")
    print(f"  {p['cells']:,} cells (10 cm baseline: {c10['cells']:,}), about {p['steps']:,} time steps, {cores} cores")
    print(f"  estimated run time {est_h:.1f} h if the speed per core stays as in the 10 cm run "
          f"(more cores scale less than perfectly, so allow up to {1.5 * est_h:.1f} h)")
    print(f"  peak memory about {c10['peak_MB'] * p['cells'] / c10['cells'] / 1024:.1f} GB")
    print("Next (from Windows, in the project folder):")
    print(f"  wsl -d Ubuntu-24.04 bash wsl/s4_run_room.sh cases/{NAME}")


if __name__ == "__main__":
    main()
