#!/usr/bin/env bash
# =============================================================================
# s3_run_one_case.sh  --  run ONE Stage 3 benchmark case (called by
# s3_run_benchmarks.sh; you normally do not run it yourself).
#
#   bash wsl/s3_run_one_case.sh <path to case folder in the project>
#
# 1. Copies the case to the Linux disk (~/dc_cfd_runs/<name>) and meshes it.
# 2. Runs buoyantSimpleFoam and, while it runs, records the peak memory the
#    solver uses (from /proc/<pid>/status, line VmHWM).
# 3. Writes run_stats.txt (wall time, iterations, converged?, peak memory) and
#    copies the last U and T fields, the log tail and case_info.json back to
#    results/stage3/runs/<name>/ for the Python analysis.
# =============================================================================

SRC="$1"
NAME="$(basename "$SRC")"
PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
RUN="$HOME/dc_cfd_runs/$NAME"
OUT="$PROJECT_DIR/results/stage3/runs/$NAME"

# Load OpenFOAM if needed (same search as the earlier stages)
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

rm -rf "$RUN" "$OUT"
mkdir -p "$(dirname "$RUN")" "$OUT"
cp -r "$SRC" "$RUN"
cd "$RUN" || exit 1
touch case.foam                                   # for ParaView on Windows

if ! blockMesh > log.blockMesh 2>&1; then
    echo "status : blockMesh failed" > "$OUT/run_stats.txt"
    tail -20 log.blockMesh > "$OUT/log_tail.txt"
    echo "FAILED (mesh)  $NAME"
    exit 1
fi

# ---- Run the solver in the background and watch its peak memory -----------
start=$(date +%s.%N)
buoyantSimpleFoam > log.solver 2>&1 &
pid=$!
peak_kb=0
while kill -0 "$pid" 2> /dev/null; do
    v=$(awk '/VmHWM/ {print $2}' "/proc/$pid/status" 2> /dev/null)
    if [ -n "$v" ]; then peak_kb=$v; fi       # VmHWM is already the peak so far
    sleep 1
done
wait "$pid"
status=$?
end=$(date +%s.%N)

wall=$(awk -v a="$start" -v b="$end" 'BEGIN { printf "%.1f", b - a }')
iters=$(grep -c "^Time = " log.solver || true)
if grep -q "SIMPLE solution converged" log.solver; then conv="yes"; else conv="no"; fi
cells=$(grep -m1 "nCells:" log.blockMesh | awk '{print $NF}')

{
    echo "status : $([ "$status" -eq 0 ] && echo ok || echo solver_failed)"
    echo "openfoam_version : ${WM_PROJECT_VERSION:-unknown}"
    echo "wall_time_s : $wall"
    echo "iterations : $iters"
    echo "converged : $conv"
    echo "peak_memory_MB : $(awk -v k="$peak_kb" 'BEGIN { printf "%.1f", k / 1024 }')"
    echo "cells_blockMesh : ${cells:-unknown}"
} > "$OUT/run_stats.txt"

tail -40 log.solver > "$OUT/log_tail.txt"
cp case_info.json "$OUT/" 2> /dev/null || true
latest=$(ls -d [0-9]* 2> /dev/null | sort -g | tail -1)
if [ "$status" -eq 0 ] && [ -n "$latest" ] && [ "$latest" != "0" ]; then
    cp "$latest/U" "$latest/T" "$OUT/"
    for f in k nut; do [ -f "$latest/$f" ] && cp "$latest/$f" "$OUT/"; done
    echo "last_iteration : $latest" >> "$OUT/run_stats.txt"
    echo "done ($wall s, $iters its, converged: $conv)  $NAME"
else
    echo "FAILED (solver)  $NAME -- see $OUT/log_tail.txt"
    exit 1
fi
