#!/usr/bin/env bash
# =============================================================================
# s4_speedup.sh  --  Stage 4: how much faster does the 3D room run on more cores?
#
# From Windows, in the project folder:
#     wsl -d Ubuntu-24.04 bash wsl/s4_speedup.sh            (1, 2, 4, 6 and 8 cores)
#     wsl -d Ubuntu-24.04 bash wsl/s4_speedup.sh "1 2 4"    (choose the core counts)
#
# Runs the same 10-second 3D case (cases/s4_3d_speedup, 115,200 cells) once for
# each core count, ONE AFTER THE OTHER (so the runs do not compete for cores),
# and saves results/stage4/runs/s4_3d_speedup_np<cores>/run_stats.txt.
# s4_02_analyse_room.py turns the wall times into a speed-up curve.
# Close other heavy programs first: they distort the timing.
# Run time: printed by scripts/s4_01_make_room_cases.py (a few minutes in total).
# =============================================================================

PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
CORES="${1:-1 2 4 6 8}"
for np in $CORES; do
    bash "$PROJECT_DIR/wsl/s4_run_room.sh" "$PROJECT_DIR/cases/s4_3d_speedup" "$np" "s4_3d_speedup_np$np"
done
