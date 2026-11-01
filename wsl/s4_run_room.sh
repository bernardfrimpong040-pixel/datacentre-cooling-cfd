#!/usr/bin/env bash
# =============================================================================
# s4_run_room.sh  --  run ONE room case (Stage 4 2D or 3D, Stage 4b, Stage 5).
#
#   bash wsl/s4_run_room.sh <case folder in the project> [number of cores] [run name]
#
# Usually called by wsl/s4_run_room_cases.sh (2D cases) or directly for the
# 3D room, for example (from Windows, in the project folder):
#   wsl -d Ubuntu-24.04 bash wsl/s4_run_room.sh cases/s4_3d_h10cm_realizableKE 6
#
# What it does:
#   1. copies the case to the Linux disk (~/dc_cfd_runs/<name>) and meshes it;
#      with more than one core, splits it with decomposePar;
#   2. runs buoyantPimpleFoam (in parallel with mpirun if cores > 1) and,
#      alongside it, wsl/s4_collect_frames.py, which saves T, U and the
#      boundary values of every written time inside the averaging window to
#      results/stage4/runs/<name>/frames/ and deletes the big OpenFOAM folders;
#   3. records wall time, time steps, peak memory (sum over all cores) and
#      copies the log tail and case_info.json to results/stage4/runs/<name>/.
# =============================================================================

SRC="$1"
# Refuse to start without a valid case folder: with an empty name the clean-up
# below would delete ALL earlier runs
if [ -z "$SRC" ] || [ ! -f "$SRC/case_info.json" ]; then
    echo "usage: bash wsl/s4_run_room.sh <case folder, e.g. cases/s4_3d_h10cm_realizableKE> [cores] [run name]"
    exit 1
fi
# Number of cores: the second argument, or else the "cores" entry of case_info.json
NP="${2:-$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['cores'])" "$1/case_info.json")}"
# Optional third argument: a different name for the run (the speed-up test runs
# the same case several times, e.g. s4_3d_speedup_np4)
NAME="${3:-$(basename "$SRC")}"
PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
RUN="$HOME/dc_cfd_runs/$NAME"
# Results go to results/stage<N>/runs, N from case_info "stage" (4, "4b", "5a", ...)
STAGE_DIR=$(python3 -c "import json,sys; print('stage' + str(json.load(open(sys.argv[1])).get('stage', 4)))" "$SRC/case_info.json")
OUT="$PROJECT_DIR/results/$STAGE_DIR/runs/$NAME"

if [ -z "${WM_PROJECT_DIR:-}" ]; then
    for rc in /usr/lib/openfoam/openfoam*/etc/bashrc /opt/openfoam*/etc/bashrc \
              /usr/share/openfoam/etc/bashrc; do
        if [ -f "$rc" ]; then
            # shellcheck disable=SC1090
            source "$rc" > /dev/null 2>&1
            break
        fi
    done
fi
if ! command -v python3 > /dev/null 2>&1; then
    echo "ERROR: python3 not found in Ubuntu. Run: wsl -d Ubuntu-24.04 sudo apt install -y python3"
    exit 1
fi

rm -rf "$RUN" "$OUT"
mkdir -p "$(dirname "$RUN")" "$OUT"
cp -r "$SRC" "$RUN"
cp "$SRC/case_info.json" "$OUT/"                  # so partial results can be read during the run
cd "$RUN" || exit 1
touch case.foam                                   # for ParaView on Windows

if ! blockMesh > log.blockMesh 2>&1; then
    echo "status : blockMesh failed" > "$OUT/run_stats.txt"
    tail -20 log.blockMesh > "$OUT/log_tail.txt"
    echo "FAILED (mesh)  $NAME"
    exit 1
fi
cells=$(grep -m1 "nCells:" log.blockMesh | awk '{print $NF}')
T_FROM=$(python3 -c "import json; print(json.load(open('case_info.json'))['average_from'])")

# ---- Start the solver (serial or parallel) -----------------------------------
start=$(date +%s.%N)
if [ "$NP" -gt 1 ]; then
    # Cut into NP slices: along x for the 2D cross-section, along y (the rows) in 3D
    # (or along the direction named by "split" in case_info.json: the Stage 4b room is long in x)
    SPLIT_DIR=$(python3 -c "import json; d=json.load(open('case_info.json')); print(d.get('split', 'y' if d['dim'] == 3 else 'x'))")
    if [ "$SPLIT_DIR" = "y" ]; then SPLIT="(1 $NP 1)"; else SPLIT="($NP 1 1)"; fi
    sed -i "s/^numberOfSubdomains .*/numberOfSubdomains $NP;/; s/^\( *n  *\)(.*);/\1$SPLIT;/" system/decomposeParDict
    decomposePar > log.decomposePar 2>&1 || { echo "FAILED (decomposePar)  $NAME"; exit 1; }
    mpirun --oversubscribe -np "$NP" buoyantPimpleFoam -parallel -case "$RUN" > log.solver 2>&1 &
    PAR="--parallel"
else
    buoyantPimpleFoam -case "$RUN" > log.solver 2>&1 &
    PAR=""
fi
pid=$!
# If this script is stopped (Ctrl-C), stop the solver and the collector too
trap 'kill "$pid" "$cpid" 2> /dev/null; echo "stopped: $NAME"; exit 1' INT TERM
python3 "$PROJECT_DIR/wsl/s4_collect_frames.py" "$RUN" "$OUT" --from "$T_FROM" --watch "$pid" $PAR \
    > log.collector 2>&1 &
cpid=$!

# ---- Peak memory: VmHWM (the peak so far) summed over all solver processes --
peak_kb=0
while kill -0 "$pid" 2> /dev/null; do
    total=0
    for p in $(pgrep -f "buoyantPimpleFoam.*-case $RUN"); do
        v=$(awk '/VmHWM/ {print $2}' "/proc/$p/status" 2> /dev/null)
        total=$(( total + ${v:-0} ))
    done
    if [ "$total" -gt "$peak_kb" ]; then peak_kb=$total; fi
    sleep 2
done
wait "$pid"
status=$?
end=$(date +%s.%N)
wait "$cpid"                                     # let the collector finish the last frames
cstat=$?

wall=$(awk -v a="$start" -v b="$end" 'BEGIN { printf "%.1f", b - a }')
steps=$(grep -c "^Time = " log.solver || true)
last_time=$(grep "^Time = " log.solver | tail -1 | awk '{print $3}')
end_time=$(python3 -c "import json; print(json.load(open('case_info.json'))['end_time'])")
# count the time frames only, not the extra-field files t_<time>_<field>.bin
frames=$(ls "$OUT/frames"/t_*.bin 2> /dev/null | grep -vc "_[A-Za-z][A-Za-z0-9]*\.bin$")
reached=$(python3 -c "print('yes' if float('${last_time:-0}') >= $end_time - 1e-6 else 'no')")
{
    if [ "$status" -ne 0 ] || [ "$reached" != yes ]; then st=solver_failed
    elif [ "$cstat" -ne 0 ]; then st=collector_failed
    else st=ok; fi
    echo "status : $st"
    echo "expected_frames : $(python3 -c "import json; d=json.load(open('case_info.json')); w=d['write_interval']; \
print(sum(1 for k in range(1, int(round(d['end_time'] / w)) + 1) if k * w >= d['average_from'] - 1e-9))")"
    echo "openfoam_version : ${WM_PROJECT_VERSION:-unknown}"
    echo "cores : $NP"
    echo "wall_time_s : $wall"
    echo "time_steps : $steps"
    echo "simulated_time_s : ${last_time:-0}"
    echo "reached_end_time : $reached"
    echo "frames_saved : $frames"
    echo "peak_memory_MB : $(awk -v k="$peak_kb" 'BEGIN { printf "%.1f", k / 1024 }')"
    echo "cells_blockMesh : ${cells:-unknown}"
} > "$OUT/run_stats.txt"
tail -40 log.solver > "$OUT/log_tail.txt"
cp case_info.json "$OUT/"
# Keep OpenFOAM's own mesh of the smallest case, so check C7 can confirm that
# the cell order assumed by the Python mesher is the order OpenFOAM uses
DIMS=$(python3 -c "import json; print(json.load(open('case_info.json'))['dim'])")
# (and of the 3D room, so the 3D mesher is checked too; the speed-up runs are skipped)
if [ "${cells:-0}" -le 10000 ] || { [ "$DIMS" = "3" ] && [ "${NAME#*speedup}" = "$NAME" ]; }; then
    mkdir -p "$OUT/polyMesh"
    cp constant/polyMesh/points constant/polyMesh/faces constant/polyMesh/owner constant/polyMesh/boundary \
       constant/polyMesh/neighbour "$OUT/polyMesh/"
fi
if [ "$st" = ok ]; then
    echo "done ($wall s, $steps steps, $frames frames, ${NP} core(s))  $NAME"
else
    echo "FAILED (solver)  $NAME -- see $OUT/log_tail.txt"
    exit 1
fi
