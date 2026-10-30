#!/usr/bin/env bash
# =============================================================================
# s2_run_rack_bc_test.sh  --  Stage 2: run the small rack/tile boundary-condition
# test case written by scripts/s2_04_make_rack_bc_test.py.
#
# Run INSIDE Ubuntu (WSL), from the project folder. From Windows:
#     wsl -d Ubuntu-24.04 bash wsl/s2_run_rack_bc_test.sh
#
# What it does:
#   1. Loads OpenFOAM and lists every boundary condition, turbulence model and
#      function object THIS installation knows, then checks that every name our
#      paper uses is among them (saved to results/stage2/openfoam_names_check.txt).
#   2. Copies the case to the Linux disk (~/dc_cfd_runs), meshes it, runs the
#      transient solver buoyantPimpleFoam for 120 s of simulated time
#      (5,250 cells) and times it.
#   3. Copies T and phi written every 2 s from 60 s to 120 s, the list of
#      patch sizes and the log tail back to results/stage2/rack_bc_test/.
#
# Old results are deleted FIRST, so a failed run can never leave an earlier
# (passing) result behind for the checks to find.
#
# Run time: about 1-2 minutes.
# =============================================================================

PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
SRC_CASE="$PROJECT_DIR/cases/s2_rack_bc_test"
RUN_DIR="$HOME/dc_cfd_runs/s2_rack_bc_test"
OUT="$PROJECT_DIR/results/stage2"
# Remove any earlier results before doing anything else
rm -rf "$OUT/rack_bc_test" "$OUT/rack_bc_test_check.json" "$OUT/openfoam_names_check.txt"
mkdir -p "$OUT/rack_bc_test"

# ---- Load OpenFOAM if needed (same logic as the Stage 1 smoke test) ---------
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
set -euo pipefail

if ! command -v buoyantPimpleFoam > /dev/null 2>&1; then
    echo "ERROR: OpenFOAM is not loaded or not installed. Run: wsl -d Ubuntu-24.04 bash wsl/install_openfoam.sh"
    exit 1
fi
if [ ! -d "$SRC_CASE" ]; then
    echo "ERROR: $SRC_CASE not found. Run first (Windows): python scripts/s2_04_make_rack_bc_test.py"
    exit 1
fi

# ---- 1. Which names does this OpenFOAM know? -----------------------------------
echo "=== Step 1: checking that OpenFOAM knows every name we use ==="
cd /tmp
# "|| true" keeps the script going (with a clear MISSING list) if one listing fails
known=$( { buoyantSimpleFoam -listScalarBCs || true; buoyantSimpleFoam -listVectorBCs || true; \
           buoyantSimpleFoam -listTurbulenceModels || true; \
           buoyantSimpleFoam -lib fieldFunctionObjects -lib solverFunctionObjects -listFunctionObjects || true; } 2>/dev/null )
needed="flowRateInletVelocity flowRateOutletVelocity pressureInletOutletVelocity noSlip
fixedFluxPressure prghPressure inletOutlet zeroGradient fixedValue calculated
outletMappedUniformInletHeatAddition turbulentIntensityKineticEnergyInlet
turbulentMixingLengthDissipationRateInlet turbulentMixingLengthFrequencyInlet
kqRWallFunction epsilonWallFunction omegaWallFunction nutUSpaldingWallFunction
compressible::alphatJayatillekeWallFunction kEpsilon realizableKE kOmegaSST
buoyantKEpsilon surfaceFieldValue scalarTransport yPlus"
{
    echo "openfoam_version : ${WM_PROJECT_VERSION:-unknown}"
    missing=0
    for name in $needed; do
        if echo "$known" | grep -qw -- "$name"; then
            echo "found   : $name"
        else
            echo "MISSING : $name"; missing=$((missing + 1))
        fi
    done
    echo "missing_count : $missing"
} > "$OUT/openfoam_names_check.txt"
grep -E "MISSING|missing_count" "$OUT/openfoam_names_check.txt" || true

# ---- 2. Copy, mesh and run -------------------------------------------------------
echo "=== Step 2: meshing and running buoyantPimpleFoam, 120 s of simulated time (please wait 1-2 min) ==="
rm -rf "$RUN_DIR"
mkdir -p "$(dirname "$RUN_DIR")"
cp -r "$SRC_CASE" "$RUN_DIR"
cd "$RUN_DIR"
touch case.foam                       # lets ParaView on Windows open the case
blockMesh > log.blockMesh 2>&1 || { echo "ERROR: blockMesh failed"; tail -20 log.blockMesh; exit 1; }
checkMesh > log.checkMesh 2>&1 || true
start=$(date +%s.%N)
if ! buoyantPimpleFoam > log.buoyantPimpleFoam 2>&1; then
    echo "ERROR: buoyantPimpleFoam stopped. Last lines of the log:"
    tail -30 log.buoyantPimpleFoam
    cp log.buoyantPimpleFoam "$OUT/rack_bc_test/"
    exit 1
fi
end=$(date +%s.%N)
wall=$(awk -v a="$start" -v b="$end" 'BEGIN { printf "%.1f", b - a }')

# ---- 3. Copy the small result files back ------------------------------------------
echo "=== Step 3: copying results back to the project folder ==="
# Every written time from 60 s on (the averaging window)
for t in $(ls -d [0-9]* | sort -g | awk '$1 >= 60'); do
    mkdir -p "$OUT/rack_bc_test/time_$t"
    cp "$t/T" "$t/phi" "$OUT/rack_bc_test/time_$t/"
done
# Number of faces in each patch (needed when OpenFOAM writes "uniform" values)
cp constant/polyMesh/boundary "$OUT/rack_bc_test/boundary"
tail -60 log.buoyantPimpleFoam > "$OUT/rack_bc_test/log_tail.txt"
grep -c "^Time = " log.buoyantPimpleFoam > "$OUT/rack_bc_test/iterations.txt" || true
grep -q "^End" log.buoyantPimpleFoam && echo "finished : yes (reached 120 s)" > "$OUT/rack_bc_test/converged.txt" \
    || echo "finished : no" > "$OUT/rack_bc_test/converged.txt"
echo "wall_time_s : $wall" > "$OUT/rack_bc_test/run_time.txt"
echo "openfoam_version : ${WM_PROJECT_VERSION:-unknown}" >> "$OUT/rack_bc_test/run_time.txt"
echo "time_steps : $(cat "$OUT/rack_bc_test/iterations.txt")" >> "$OUT/rack_bc_test/run_time.txt"
cat "$OUT/rack_bc_test/converged.txt" "$OUT/rack_bc_test/run_time.txt"
echo "RACK BC TEST RUN FINISHED. Now run (Windows): python scripts/s2_05_check_rack_bc_test.py"
