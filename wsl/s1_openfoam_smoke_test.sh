#!/usr/bin/env bash
# =============================================================================
# s1_openfoam_smoke_test.sh  --  Stage 1: prove OpenFOAM works and time it.
#
# Run INSIDE Ubuntu (WSL), from the project folder:
#     bash wsl/s1_openfoam_smoke_test.sh
#
# What it does:
#   1. Finds OpenFOAM (loads its environment if needed).
#   2. Checks that the solvers we will use exist:
#        blockMesh (mesher), icoFoam (laminar, used for the cavity benchmark),
#        buoyantSimpleFoam / buoyantPimpleFoam (steady / transient flow with
#        buoyancy and heat, used for the server room).
#   3. Builds a lid-driven cavity case FROM SCRATCH (we write every input file
#      ourselves, so the test does not depend on the tutorial folders),
#      meshes it with 100 x 100 = 10,000 cells and runs 200 time steps.
#   4. Measures the wall-clock time and works out the SPEED of this laptop in
#      microseconds per cell per time step. Stage 3 uses this number to predict
#      the run time of every case BEFORE you start it.
#   5. Saves the result to results/stage1/openfoam_speed.txt
#
# Run time: about 10-30 seconds on a typical laptop.
# =============================================================================

# ---- 0. Where are we? -------------------------------------------------------
PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"   # folder above wsl/
CASE_DIR="$HOME/dc_cfd_runs/s1_smoke_cavity"      # run on the LINUX disk (much faster than /mnt/c)
OUT_FILE="$PROJECT_DIR/results/stage1/openfoam_speed.txt"
mkdir -p "$PROJECT_DIR/results/stage1"

# ---- 1. Load OpenFOAM if its commands are not already available ------------
# OpenFOAM sets the variable WM_PROJECT_DIR when its environment is loaded.
if [ -z "${WM_PROJECT_DIR:-}" ]; then
    # Try the usual install folders: ESI (openfoam.com) apt packages, then
    # Foundation (openfoam.org) apt packages, then the Ubuntu/Debian package.
    # The first one found is used.
    for rc in /usr/lib/openfoam/openfoam*/etc/bashrc /opt/openfoam*/etc/bashrc \
              /usr/share/openfoam/etc/bashrc; do
        if [ -f "$rc" ]; then
            echo "Loading OpenFOAM environment from $rc"
            # shellcheck disable=SC1090
            source "$rc"
            break
        fi
    done
fi

# From here on, stop at the first error so a failure is never hidden
set -euo pipefail

# ---- 2. Check the programs we need ------------------------------------------
echo "=== Step 2: checking OpenFOAM programs ==="
missing=0
for prog in blockMesh icoFoam buoyantSimpleFoam buoyantPimpleFoam; do
    if command -v "$prog" > /dev/null 2>&1; then
        echo "  found   $prog"
    else
        echo "  MISSING $prog"
        missing=1
    fi
done
if [ "$missing" -ne 0 ]; then
    echo "ERROR: some OpenFOAM programs are missing. Re-run wsl/install_openfoam.sh"
    exit 1
fi
echo "  OpenFOAM version: ${WM_PROJECT_VERSION:-unknown (Debian package)}"

# ---- 3. Write the cavity case ------------------------------------------------
echo "=== Step 3: writing a 100 x 100 lid-driven cavity case ==="
rm -rf "$CASE_DIR"
mkdir -p "$CASE_DIR/system" "$CASE_DIR/constant" "$CASE_DIR/0"

# Every OpenFOAM input file starts with this header; $1 = class, $2 = object name
header () {
cat <<EOF
FoamFile
{
    version     2.0;
    format      ascii;
    class       $1;
    object      $2;
}
EOF
}

# -- Mesh: a 0.1 m x 0.1 m square, 100 x 100 cells, 1 cell thick (2D) --
{ header dictionary blockMeshDict; cat <<'EOF'
scale 0.1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (100 100 1) simpleGrading (1 1 1) );
boundary
(
    movingWall { type wall; faces ( (3 7 6 2) ); }
    fixedWalls { type wall; faces ( (0 4 7 3) (2 6 5 1) (1 5 4 0) ); }
    frontAndBack { type empty; faces ( (0 3 2 1) (4 5 6 7) ); }
);
EOF
} > "$CASE_DIR/system/blockMeshDict"

# -- Time control: dt = 0.0005 s, 200 steps (end at 0.1 s) --
#    Courant number = U dt / dx = 1 * 0.0005 / 0.001 = 0.5  (stable, below 1)
{ header dictionary controlDict; cat <<'EOF'
application     icoFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.1;
deltaT          0.0005;
writeControl    timeStep;
writeInterval   200;
purgeWrite      0;
writeFormat     ascii;
writePrecision  6;
timeFormat      general;
timePrecision   6;
runTimeModifiable true;
EOF
} > "$CASE_DIR/system/controlDict"

# -- Numerical schemes (same as the standard OpenFOAM cavity tutorial) --
{ header dictionary fvSchemes; cat <<'EOF'
ddtSchemes      { default Euler; }
gradSchemes     { default Gauss linear; }
divSchemes      { default none; div(phi,U) Gauss linear; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes   { default orthogonal; }
EOF
} > "$CASE_DIR/system/fvSchemes"

# -- Linear solvers and the PISO pressure-velocity algorithm --
{ header dictionary fvSolution; cat <<'EOF'
solvers
{
    p     { solver PCG; preconditioner DIC; tolerance 1e-06; relTol 0.05; }
    pFinal { $p; relTol 0; }
    U     { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-05; relTol 0; }
}
PISO { nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF
} > "$CASE_DIR/system/fvSolution"

# -- Viscosity: nu = U L / Re = 1 * 0.1 / 100 = 0.001 m^2/s  (Re = 100) --
{ header dictionary transportProperties; cat <<'EOF'
transportModel Newtonian;
nu              0.001;
EOF
} > "$CASE_DIR/constant/transportProperties"

# -- Initial and boundary conditions: lid moves at 1 m/s, other walls still --
{ header volVectorField U; cat <<'EOF'
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0 0 0);
boundaryField
{
    movingWall   { type fixedValue; value uniform (1 0 0); }
    fixedWalls   { type noSlip; }
    frontAndBack { type empty; }
}
EOF
} > "$CASE_DIR/0/U"

{ header volScalarField p; cat <<'EOF'
dimensions      [0 2 -2 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    movingWall   { type zeroGradient; }
    fixedWalls   { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
} > "$CASE_DIR/0/p"

# ---- 4. Mesh and run, timing the solver ------------------------------------
echo "=== Step 4: meshing and running (please wait) ==="
cd "$CASE_DIR"
blockMesh > log.blockMesh 2>&1
grep -q "End" log.blockMesh || { echo "ERROR: blockMesh failed, see $CASE_DIR/log.blockMesh"; exit 1; }

start=$(date +%s.%N)
icoFoam > log.icoFoam 2>&1
end=$(date +%s.%N)
grep -q "^End" log.icoFoam || { echo "ERROR: icoFoam failed, see $CASE_DIR/log.icoFoam"; exit 1; }

# ---- 5. Work out the speed and save it ---------------------------------------
cells=10000
steps=200
# awk does the decimal arithmetic (bash only does whole numbers)
wall=$(awk -v a="$start" -v b="$end" 'BEGIN { printf "%.3f", b - a }')
us_per_cell_step=$(awk -v w="$wall" -v c="$cells" -v s="$steps" 'BEGIN { printf "%.3f", w * 1e6 / (c * s) }')
max_co=$(grep "Courant Number" log.icoFoam | tail -1 | awk '{print $NF}')

{
    echo "OpenFOAM smoke test (lid-driven cavity, icoFoam, 1 core)"
    echo "date                     : $(date -Iseconds)"
    echo "openfoam_version         : ${WM_PROJECT_VERSION:-unknown}"
    echo "cells                    : $cells"
    echo "time_steps               : $steps"
    echo "wall_time_s              : $wall"
    echo "microseconds_per_cell_step : $us_per_cell_step"
    echo "final_max_courant_number : $max_co"
} > "$OUT_FILE"

echo "=== Result ==="
cat "$OUT_FILE"
echo "SMOKE TEST PASSED. Saved $OUT_FILE"
