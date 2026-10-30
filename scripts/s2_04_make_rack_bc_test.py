"""
s2_04_make_rack_bc_test.py  --  Stage 2, step 4: build a SMALL OpenFOAM case
that tests the rack and tile boundary conditions before we trust them in the
full room (Stage 4).

The test case (transient solver buoyantPimpleFoam, 120 s of real time) is
half of the 2D cross-section: one hot aisle, one rack and
one cold aisle (3.6 m wide, 3.0 m high, 4 cm cells, 5,250 cells; sizes are
read from config/room_baseline.json):

       y=3 +--returnVent--+-----ceiling-----+-----ceiling-----+
           |   (block c)  |    (block d)    |    (block e)    |
       y=2 |              +----rackTop------+                 |
           |   hot aisle  |                 |   cold aisle    |
           |   (block a)  |      RACK       |   (block b)     |
           |       rackBack  (not meshed)  rackFront          |
       y=0 +----floor-----+-----------------+------tiles------+
          x=0           x=1.2             x=2.4             x=3.6

What the test must show, averaged over 60-120 s (checked by s2_05_check_rack_bc_test.py):
  * air leaving through rackFront = air re-entering through rackBack
  * T(rackBack) - flux-averaged T(rackFront) = Q/(m_dot cp) = 12 K
  * tile inflow = vent outflow (mass conserved)
  * heat leaving with the return air = rack heat Q minus the work of lifting
    the air against gravity (energy conserved)

This script only WRITES the case files (into cases/s2_rack_bc_test; close
ParaView or File Explorer windows showing that folder first, or Windows may
refuse to replace it). The
WSL script wsl/s2_run_rack_bc_test.sh copies them into Ubuntu and runs
OpenFOAM. The boundary-condition settings come from
results/stage2/bc_2d_baseline.json, so the test uses exactly the
conditions the paper describes.

Run time: about 1 second.
Run from the project folder:   python scripts/s2_04_make_rack_bc_test.py
"""

import json
import shutil
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent
BC_FILE = PROJECT_DIR / "results" / "stage2" / "bc_2d_baseline.json"
ROOM_FILE = PROJECT_DIR / "config" / "room_baseline.json"
ASSUMPTIONS_FILE = PROJECT_DIR / "config" / "bc_assumptions.json"
CASE = PROJECT_DIR / "cases" / "s2_rack_bc_test"

CELL = 0.04            # cell size (m): coarse on purpose, this is a quick test
END_TIME = 120.0       # simulated seconds (about 9 times the time the room air takes to be replaced)
AVERAGE_FROM = 60.0    # the check script averages the results over 60-120 s
WRITE_EVERY = 2.0      # write the fields every 2 simulated seconds
KELVIN = 273.15


def header(cls, obj, location=None):
    """Every OpenFOAM input file starts with a FoamFile header."""
    loc = f'    location    "{location}";\n' if location else ""
    return ("FoamFile\n{\n    version     2.0;\n    format      ascii;\n"
            f"    class       {cls};\n{loc}    object      {obj};\n}}\n\n")


def foam_entry(settings):
    """Turn {'type': 'fixedValue', 'value': 291.15} into OpenFOAM text.

    Keys starting with '_' are our own comments and are skipped.
    Numbers that should be fields (value, inletValue) get 'uniform' in front.
    """
    lines = []
    for key, val in settings.items():
        if key.startswith("_"):
            continue
        # Field-valued keywords need "uniform" in front of the number
        if key in ("value", "inletValue", "p"):
            if isinstance(val, (list, tuple)):
                val = "uniform (" + " ".join(str(c) for c in val) + ")"
            else:
                val = f"uniform {val}"
        lines.append(f"        {key:14s} {val};")
    return "\n".join(lines)


def write_field(name, cls, dims, internal, patch_bcs):
    """Write one field file 0/<name> with its boundary conditions."""
    body = header(cls, name, "0")
    body += f"dimensions      {dims};\n\ninternalField   {internal};\n\nboundaryField\n{{\n"
    for patch, settings in patch_bcs.items():
        body += f"    {patch}\n    {{\n{foam_entry(settings)}\n    }}\n"
    body += "}\n"
    (CASE / "0" / name).write_text(body)


def main():
    bc_all = json.loads(BC_FILE.read_text())
    room = json.loads(ROOM_FILE.read_text())
    ass = json.loads(ASSUMPTIONS_FILE.read_text())
    bc, vals = bc_all["boundary_conditions"], bc_all["values"]
    th = ass["thermo"]

    # ---- Fresh, empty case folder ---------------------------------------------
    if CASE.exists():
        shutil.rmtree(CASE)
    for sub in ("0", "constant", "system"):
        (CASE / sub).mkdir(parents=True)

    # ---- Map the test patches onto the paper's boundary conditions ------------
    # Half model: ONE rack row, so the tiles supply phi x ONE row of rack air.
    phi = room["cooling_units"]["airflow_ratio_to_racks"]
    m_row = vals["rack_mass_flow_per_row_kg_s"]
    tiles = json.loads(json.dumps(bc["tiles"]))              # deep copy
    tiles["U"]["massFlowRate"] = round(phi * m_row, 6)
    rack_back = json.loads(json.dumps(bc["rackABack"]))
    rack_back["T"]["outletPatch"] = "rackFront"              # name used in THIS mesh
    patches = {
        "tiles": tiles,
        "rackFront": bc["rackAFront"],
        "rackBack": rack_back,
        "returnVent": bc["returnVentA"],
        "floor": bc["floor"], "ceiling": bc["ceiling"],
        "sideWalls": bc["sideWalls"], "rackTop": bc["rackTops"],
        "frontAndBack": bc["frontAndBack"],
    }

    # ---- Initial values inside the room --------------------------------------
    t_init = th["boussinesq_reference_temperature_C"] + KELVIN       # 24 C
    k0 = vals["tile_turbulence"]["k"]
    eps0 = vals["tile_turbulence"]["epsilon"]
    om0 = vals["tile_turbulence"]["omega"]
    p0 = th["operating_pressure_Pa"]

    # Fill in the "value" entries OpenFOAM needs for some condition types
    def with_value(field, settings, default):
        s = dict(settings)
        needs = s["type"] not in ("empty", "zeroGradient", "noSlip", "fixedFluxPressure")
        if needs and "value" not in s:
            s["value"] = default
        return s

    fields = {
        "U": ("volVectorField", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)", (0, 0, 0)),
        "p_rgh": ("volScalarField", "[1 -1 -2 0 0 0 0]", f"uniform {p0}", p0),
        "p": ("volScalarField", "[1 -1 -2 0 0 0 0]", f"uniform {p0}", p0),
        "T": ("volScalarField", "[0 0 0 1 0 0 0]", f"uniform {t_init}", t_init),
        "k": ("volScalarField", "[0 2 -2 0 0 0 0]", f"uniform {k0:.6g}", float(f"{k0:.6g}")),
        "epsilon": ("volScalarField", "[0 2 -3 0 0 0 0]", f"uniform {eps0:.6g}", float(f"{eps0:.6g}")),
        "omega": ("volScalarField", "[0 0 -1 0 0 0 0]", f"uniform {om0:.6g}", float(f"{om0:.6g}")),
        "nut": ("volScalarField", "[0 2 -1 0 0 0 0]", "uniform 0", 0),
        "alphat": ("volScalarField", "[1 -1 -1 0 0 0 0]", "uniform 0", 0),
    }
    for name, (cls, dims, internal, default) in fields.items():
        write_field(name, cls, dims, internal,
                    {p: with_value(name, patches[p][name], default) for p in patches})

    # ---- Mesh: 5 blocks around the (un-meshed) rack ---------------------------
    # x levels: wall | hot aisle | rack | cold aisle;  y levels: floor | rack top | ceiling
    ha = room["aisles"]["hot_aisle_width"]
    rd = room["racks"]["depth"]
    ca = room["aisles"]["cold_aisle_width"]
    rh = room["racks"]["height"]
    H = room["room"]["height_above_floor_z"]
    depth = ass["mesh_2d"]["depth_m"]
    xs, ys = [0.0, ha, ha + rd, ha + rd + ca], [0.0, rh, H]
    ncols = [round(ha / CELL), round(rd / CELL), round(ca / CELL)]   # cells across each column
    ny = [round(rh / CELL), round((H - rh) / CELL)]
    verts = [(x, y, 0.0) for y in ys for x in xs] + [(x, y, depth) for y in ys for x in xs]

    def vid(i, j, back=0):           # vertex number of x-level i, y-level j
        return j * 4 + i + 12 * back

    def hexblock(i, j):
        v = [vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1)]
        v += [a + 12 for a in v]
        return f"    hex ({' '.join(map(str, v))}) ({ncols[i]} {ny[j]} 1) simpleGrading (1 1 1)"

    def xface(i, j):                 # face at x-level i spanning y-level j..j+1
        return f"({vid(i, j)} {vid(i, j + 1)} {vid(i, j + 1, 1)} {vid(i, j, 1)})"

    def yface(i, j):                 # face at y-level j spanning x-level i..i+1
        return f"({vid(i, j)} {vid(i, j, 1)} {vid(i + 1, j, 1)} {vid(i + 1, j)})"

    blocks = [hexblock(0, 0), hexblock(2, 0), hexblock(0, 1), hexblock(1, 1), hexblock(2, 1)]
    boundary = {
        "tiles": ("patch", [yface(2, 0)]),
        "floor": ("wall", [yface(0, 0)]),
        "rackBack": ("patch", [xface(1, 0)]),
        "rackFront": ("patch", [xface(2, 0)]),
        "rackTop": ("wall", [yface(1, 1)]),
        "returnVent": ("patch", [yface(0, 2)]),
        "ceiling": ("wall", [yface(1, 2), yface(2, 2)]),
        "sideWalls": ("wall", [xface(0, 0), xface(0, 1), xface(3, 0), xface(3, 1)]),
    }
    front_back = []
    for (i, j) in [(0, 0), (2, 0), (0, 1), (1, 1), (2, 1)]:
        for b in (0, 1):
            front_back.append(f"({vid(i, j, b)} {vid(i + 1, j, b)} {vid(i + 1, j + 1, b)} {vid(i, j + 1, b)})")
    boundary["frontAndBack"] = ("empty", front_back)

    text = header("dictionary", "blockMeshDict", "system") + "scale 1;\n\nvertices\n(\n"
    text += "\n".join(f"    ({x} {y} {z})" for x, y, z in verts) + "\n);\n\nblocks\n(\n"
    text += "\n".join(blocks) + "\n);\n\nedges ();\n\nboundary\n(\n"
    for name, (ptype, faces) in boundary.items():
        text += f"    {name}\n    {{\n        type {ptype};\n        faces\n        (\n"
        text += "\n".join(f"            {f}" for f in faces) + "\n        );\n    }\n"
    text += ");\n"
    (CASE / "system" / "blockMeshDict").write_text(text)

    # ---- Physical properties ---------------------------------------------------
    (CASE / "constant" / "g").write_text(
        header("uniformDimensionedVectorField", "g", "constant") +
        "dimensions      [0 1 -2 0 0 0 0];\nvalue           (0 -9.81 0);\n")
    cp = room["air"]["cp"]
    (CASE / "constant" / "thermophysicalProperties").write_text(
        header("dictionary", "thermophysicalProperties", "constant") +
        "thermoType\n{\n    type            heRhoThermo;\n    mixture         pureMixture;\n"
        "    transport       const;\n    thermo          hConst;\n"
        f"    equationOfState {th['equation_of_state_baseline']};\n    specie          specie;\n"
        "    energy          sensibleEnthalpy;\n}\n\n"
        "mixture\n{\n    specie\n    {\n"
        f"        molWeight       {th['molar_mass_kg_per_kmol']};\n    }}\n"
        f"    thermodynamics\n    {{\n        Cp              {cp};\n        Hf              0;\n    }}\n"
        f"    transport\n    {{\n        mu              {th['dynamic_viscosity_Pa_s']};\n"
        f"        Pr              {th['prandtl_laminar']};\n    }}\n}}\n")
    (CASE / "constant" / "turbulenceProperties").write_text(
        header("dictionary", "turbulenceProperties", "constant") +
        f"simulationType  RAS;\n\nRAS\n{{\n    RASModel        {ass['baseline_turbulence_model']};\n"
        "    turbulence      on;\n    printCoeffs     on;\n}\n")

    # ---- Solver controls ---------------------------------------------------------
    # Transient solver: the buoyant plume above the rack never settles to a
    # steady state (the steady solver oscillates), so we simulate 120 s of
    # real time and AVERAGE the last 60 s, like a measurement would.
    (CASE / "system" / "controlDict").write_text(
        header("dictionary", "controlDict", "system") +
        f"application     buoyantPimpleFoam;\nstartFrom       startTime;\nstartTime       0;\n"
        f"stopAt          endTime;\nendTime         {END_TIME};\ndeltaT          0.005;\n"
        # Write every 2 s and keep the last 30 writes (= 60-120 s)
        f"writeControl    adjustableRunTime;\nwriteInterval   {WRITE_EVERY};\n"
        f"purgeWrite      {int((END_TIME - AVERAGE_FROM) / WRITE_EVERY)};\n"
        "writeFormat     ascii;\nwritePrecision  8;\ntimeFormat      general;\n"
        "timePrecision   6;\nrunTimeModifiable true;\n"
        # Let OpenFOAM choose the time step so the Courant number stays below 2
        "adjustTimeStep  yes;\nmaxCo           2;\nmaxDeltaT       0.1;\n")
    # No function objects: the check script reads the written fields T and
    # phi at the last iteration directly, which works in every OpenFOAM
    # version (function-object keywords differ between versions).
    (CASE / "system" / "fvSchemes").write_text(
        header("dictionary", "fvSchemes", "system") +
        "ddtSchemes      { default Euler; }\n"
        "gradSchemes     { default Gauss linear; }\n"
        "divSchemes\n{\n    default         none;\n"
        "    div(phi,U)      Gauss linearUpwind grad(U);\n"
        "    div(phi,h)      Gauss upwind;\n"
        "    div(phi,K)      Gauss upwind;\n"
        "    div(phi,k)      Gauss upwind;\n"
        "    div(phi,epsilon) Gauss upwind;\n"
        "    div(phi,omega)  Gauss upwind;\n"
        "    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;\n}\n"
        "laplacianSchemes { default Gauss linear corrected; }\n"
        "interpolationSchemes { default linear; }\n"
        "snGradSchemes   { default corrected; }\n"
        "// Distance to the nearest wall: needed by kOmegaSST\n"
        "wallDist        { method meshWave; }\n")
    (CASE / "system" / "fvSolution").write_text(
        header("dictionary", "fvSolution", "system") +
        "solvers\n{\n"
        '    "rho.*"\n    {\n        solver          diagonal;\n    }\n'
        "    p_rgh\n    {\n        solver          GAMG;\n        smoother        DIC;\n"
        "        tolerance       1e-8;\n        relTol          0.01;\n    }\n"
        "    p_rghFinal\n    {\n        $p_rgh;\n        relTol          0;\n    }\n"
        '    "(U|h|k|epsilon|omega)"\n    {\n        solver          PBiCGStab;\n'
        "        preconditioner  DILU;\n        tolerance       1e-8;\n        relTol          0.1;\n    }\n"
        '    "(U|h|k|epsilon|omega)Final"\n    {\n        $U;\n        relTol          0;\n    }\n}\n\n'
        "PIMPLE\n{\n    momentumPredictor yes;\n    nOuterCorrectors 1;\n"
        "    nCorrectors     2;\n    nNonOrthogonalCorrectors 0;\n}\n")
    print(f"Wrote OpenFOAM case to {CASE}")
    n_cells = (ncols[0] + ncols[2]) * ny[0] + sum(ncols) * ny[1]
    print(f"  cells: {n_cells:,}   simulated time: {END_TIME:.0f} s (averaged over {AVERAGE_FROM:.0f}-{END_TIME:.0f} s)")
    print(f"  tile mass flow (one row, phi = {phi}): {phi * m_row:.4f} kg/s")
    print(f"  rack mass flow: {m_row:.4f} kg/s, rack heat Q: {vals['rack_heat_per_row_W']:.1f} W")


if __name__ == "__main__":
    main()
