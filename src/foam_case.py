"""
foam_case.py  --  small helpers to WRITE and READ simple 2D OpenFOAM cases.

Used from Stage 3 on. Every benchmark case (cavity, heated cavity, jet) is
built from the same pieces here, so all cases use the SAME solver
(buoyantSimpleFoam), schemes and solver settings -- which is what makes the
benchmarks a valid test of the settings we later use for the server room.

What is in here (each function explains itself):
  header(...)              the FoamFile header every OpenFOAM file starts with
  RectMesh                 a tiny 2D "rectangular blocks" mesher -> blockMeshDict,
                           and the (x, y) centre of every cell in OpenFOAM's order
  write_field(...)         a field file such as 0/U with its boundary conditions
  write_case_files(...)    controlDict, fvSchemes, fvSolution, thermo, turbulence, g
  read_internal_field(...) read the cell values of a field OpenFOAM wrote
  latest_time_dir(...)     the folder of the last time/iteration written
"""

import json
import re
from pathlib import Path

import numpy as np


# ---------------------------------------------------------------------------
# File header
# ---------------------------------------------------------------------------
def _write(path, text):
    """Write a text file with Linux line endings (\\n), also on Windows.
    OpenFOAM runs inside Ubuntu, and Windows line endings (\\r\\n) can confuse it."""
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)


def header(cls, obj, location=None):
    """Every OpenFOAM input file starts with this FoamFile block."""
    loc = f'    location    "{location}";\n' if location else ""
    return ("FoamFile\n{\n    version     2.0;\n    format      ascii;\n"
            f"    class       {cls};\n{loc}    object      {obj};\n}}\n\n")


# ---------------------------------------------------------------------------
# A tiny 2D mesher made of axis-aligned rectangular blocks
# ---------------------------------------------------------------------------
class RectMesh:
    """A 2D mesh of rectangles on a grid of x levels and y levels.

    Example: x_levels = [0, 1], y_levels = [0, 0.5, 1] gives 2 possible
    rectangles stacked on top of each other. `cells_x[i]` is the number of
    cells across column i, `grade_x[i]` the size ratio (last cell / first
    cell) across that column; likewise for rows. `active` lists which
    (i, j) rectangles are meshed (all of them if not given).
    """

    def __init__(self, x_levels, y_levels, cells_x, cells_y,
                 grade_x=None, grade_y=None, active=None, depth=1.0):
        self.xs, self.ys = list(x_levels), list(y_levels)
        self.nx, self.ny = list(cells_x), list(cells_y)
        self.gx = list(grade_x or [1.0] * len(self.nx))
        self.gy = list(grade_y or [1.0] * len(self.ny))
        self.depth = depth
        self.active = active or [(i, j) for j in range(len(self.ny)) for i in range(len(self.nx))]
        self.patches = {}          # name -> (type, list of faces)

    # -- vertex numbering: x level i, y level j, front (0) or back (1) --------
    def vid(self, i, j, back=0):
        n = len(self.xs)
        return j * n + i + back * n * len(self.ys)

    def add_patch(self, name, ptype, edges):
        """edges: list of ('x', i, j) = vertical edge at x level i over row j,
                          ('y', i, j) = horizontal edge at y level j over column i."""
        faces = []
        for kind, i, j in edges:
            if kind == "x":
                faces.append((self.vid(i, j), self.vid(i, j + 1), self.vid(i, j + 1, 1), self.vid(i, j, 1)))
            else:
                faces.append((self.vid(i, j), self.vid(i, j, 1), self.vid(i + 1, j, 1), self.vid(i + 1, j)))
        self.patches[name] = (ptype, faces)

    def n_cells(self):
        return sum(self.nx[i] * self.ny[j] for i, j in self.active)

    def blockmesh_text(self):
        verts = ([(x, y, 0.0) for y in self.ys for x in self.xs] +
                 [(x, y, self.depth) for y in self.ys for x in self.xs])
        text = header("dictionary", "blockMeshDict", "system") + "scale 1;\n\nvertices\n(\n"
        text += "\n".join(f"    ({x:.10g} {y:.10g} {z:.10g})" for x, y, z in verts) + "\n);\n\nblocks\n(\n"
        for i, j in self.active:
            v = [self.vid(i, j), self.vid(i + 1, j), self.vid(i + 1, j + 1), self.vid(i, j + 1)]
            v += [self.vid(i, j, 1), self.vid(i + 1, j, 1), self.vid(i + 1, j + 1, 1), self.vid(i, j + 1, 1)]
            text += (f"    hex ({' '.join(map(str, v))}) ({self.nx[i]} {self.ny[j]} 1) "
                     f"simpleGrading ({self.gx[i]:.10g} {self.gy[j]:.10g} 1)\n")
        text += ");\n\nedges ();\n\nboundary\n(\n"
        # The two flat faces of the 2D slice
        front_back = []
        for i, j in self.active:
            for b in (0, 1):
                front_back.append((self.vid(i, j, b), self.vid(i + 1, j, b),
                                   self.vid(i + 1, j + 1, b), self.vid(i, j + 1, b)))
        for name, (ptype, faces) in list(self.patches.items()) + [("frontAndBack", ("empty", front_back))]:
            text += f"    {name}\n    {{\n        type {ptype};\n        faces\n        (\n"
            text += "\n".join(f"            ({' '.join(map(str, f))})" for f in faces)
            text += "\n        );\n    }\n"
        return text + ");\n"

    @staticmethod
    def _edges(a, b, n, grading):
        """Cell edges from a to b with n cells whose sizes grow by 'grading' overall.

        blockMesh's simpleGrading r means (last cell)/(first cell) = r, with the
        sizes in geometric progression: size_k = size_0 * q^k, q = r^(1/(n-1)).
        """
        if n == 1 or abs(grading - 1.0) < 1e-12:
            return np.linspace(a, b, n + 1)
        q = grading ** (1.0 / (n - 1))
        sizes = q ** np.arange(n)
        sizes = sizes / sizes.sum() * (b - a)
        return a + np.concatenate([[0.0], np.cumsum(sizes)])

    def cell_centres(self):
        """(x, y) of every cell, in the order blockMesh numbers them:
        block by block in the order of `active`, inside a block x fastest."""
        pts = []
        for i, j in self.active:
            ex = self._edges(self.xs[i], self.xs[i + 1], self.nx[i], self.gx[i])
            ey = self._edges(self.ys[j], self.ys[j + 1], self.ny[j], self.gy[j])
            xc, yc = 0.5 * (ex[1:] + ex[:-1]), 0.5 * (ey[1:] + ey[:-1])
            for y in yc:
                for x in xc:
                    pts.append((x, y))
        return np.array(pts)

    def spec(self):
        """Everything needed to rebuild the cell centres later (saved as JSON)."""
        return {"xs": self.xs, "ys": self.ys, "nx": self.nx, "ny": self.ny,
                "gx": self.gx, "gy": self.gy, "active": self.active, "depth": self.depth}

    @classmethod
    def from_spec(cls, s):
        return cls(s["xs"], s["ys"], s["nx"], s["ny"], s["gx"], s["gy"],
                   [tuple(a) for a in s["active"]], s["depth"])


# ---------------------------------------------------------------------------
# A tiny 3D mesher made of axis-aligned boxes (Stage 4: the 3D room)
# ---------------------------------------------------------------------------
class BoxMesh:
    """A 3D mesh of boxes on a grid of x, y and z levels (uniform cells).

    The same idea as RectMesh, one dimension up: `cells_x[i]` cells across
    column i, `cells_y[j]` across row j, `cells_z[k]` across layer k; `active`
    lists which (i, j, k) boxes are meshed (a rack is simply a box left out).
    """

    # Vertex order of one hex block, as blockMesh expects:
    #   0 (x0,y0,z0) 1 (x1,y0,z0) 2 (x1,y1,z0) 3 (x0,y1,z0)
    #   4 (x0,y0,z1) 5 (x1,y0,z1) 6 (x1,y1,z1) 7 (x0,y1,z1)
    # and its six faces, each listed so that it points OUT of the block:
    FACES = {("x", 0): (0, 4, 7, 3), ("x", 1): (1, 2, 6, 5),
             ("y", 0): (0, 1, 5, 4), ("y", 1): (3, 7, 6, 2),
             ("z", 0): (0, 3, 2, 1), ("z", 1): (4, 5, 6, 7)}

    def __init__(self, x_levels, y_levels, z_levels, cells_x, cells_y, cells_z, active=None):
        self.xs, self.ys, self.zs = list(x_levels), list(y_levels), list(z_levels)
        self.nx, self.ny, self.nz = list(cells_x), list(cells_y), list(cells_z)
        self.active = [tuple(b) for b in (active or [(i, j, k) for k in range(len(self.nz))
                                                     for j in range(len(self.ny))
                                                     for i in range(len(self.nx))])]
        self.patches = {}

    def vid(self, i, j, k):
        """Vertex number of the grid point (x level i, y level j, z level k)."""
        return (k * len(self.ys) + j) * len(self.xs) + i

    def block_vertices(self, i, j, k):
        return [self.vid(i, j, k), self.vid(i + 1, j, k), self.vid(i + 1, j + 1, k), self.vid(i, j + 1, k),
                self.vid(i, j, k + 1), self.vid(i + 1, j, k + 1), self.vid(i + 1, j + 1, k + 1),
                self.vid(i, j + 1, k + 1)]

    def add_patch(self, name, ptype, faces):
        """faces: list of (axis, a, b, c): a face lying on a constant-`axis` level.
            ('x', i, j, k): the plane x = xs[i], over the box row j, layer k
            ('y', i, j, k): the plane y = ys[j], over column i, layer k
            ('z', i, j, k): the plane z = zs[k], over column i, row j
        Each face is taken from the active box next to it, so it points outwards."""
        act = set(self.active)
        out = []
        for axis, i, j, k in faces:
            if axis == "x":
                below, above = (i - 1, j, k), (i, j, k)
            elif axis == "y":
                below, above = (i, j - 1, k), (i, j, k)
            else:
                below, above = (i, j, k - 1), (i, j, k)
            if (below in act) == (above in act):
                raise ValueError(f"patch {name}: face {axis, i, j, k} is not on the boundary of the mesh")
            blk, side = (below, 1) if below in act else (above, 0)
            v = self.block_vertices(*blk)
            out.append(tuple(v[n] for n in self.FACES[(axis, side)]))
        self.patches[name] = (ptype, out)

    def n_cells(self):
        return sum(self.nx[i] * self.ny[j] * self.nz[k] for i, j, k in self.active)

    def blockmesh_text(self):
        verts = [(x, y, z) for z in self.zs for y in self.ys for x in self.xs]
        text = header("dictionary", "blockMeshDict", "system") + "scale 1;\n\nvertices\n(\n"
        text += "\n".join(f"    ({x:.10g} {y:.10g} {z:.10g})" for x, y, z in verts) + "\n);\n\nblocks\n(\n"
        for i, j, k in self.active:
            text += (f"    hex ({' '.join(map(str, self.block_vertices(i, j, k)))}) "
                     f"({self.nx[i]} {self.ny[j]} {self.nz[k]}) simpleGrading (1 1 1)\n")
        text += ");\n\nedges ();\n\nboundary\n(\n"
        for name, (ptype, faces) in self.patches.items():
            text += f"    {name}\n    {{\n        type {ptype};\n        faces\n        (\n"
            text += "\n".join(f"            ({' '.join(map(str, f))})" for f in faces)
            text += "\n        );\n    }\n"
        return text + ");\n"

    def cell_centres(self):
        """(x, y, z) of every cell in blockMesh order: block by block in the
        order of `active`; inside a block x fastest, then y, then z."""
        pts = []
        for i, j, k in self.active:
            ex = np.linspace(self.xs[i], self.xs[i + 1], self.nx[i] + 1)
            ey = np.linspace(self.ys[j], self.ys[j + 1], self.ny[j] + 1)
            ez = np.linspace(self.zs[k], self.zs[k + 1], self.nz[k] + 1)
            xc, yc, zc = 0.5 * (ex[1:] + ex[:-1]), 0.5 * (ey[1:] + ey[:-1]), 0.5 * (ez[1:] + ez[:-1])
            Z, Y, X = np.meshgrid(zc, yc, xc, indexing="ij")
            pts.append(np.column_stack([X.ravel(), Y.ravel(), Z.ravel()]))
        return np.vstack(pts)

    def spec(self):
        return {"kind": "box", "xs": self.xs, "ys": self.ys, "zs": self.zs, "nx": self.nx,
                "ny": self.ny, "nz": self.nz, "active": self.active}

    @classmethod
    def from_spec(cls, s):
        return cls(s["xs"], s["ys"], s["zs"], s["nx"], s["ny"], s["nz"], [tuple(a) for a in s["active"]])


def mesh_from_spec(s):
    """Rebuild a RectMesh (2D) or BoxMesh (3D) from its saved description."""
    return BoxMesh.from_spec(s) if s.get("kind") == "box" else RectMesh.from_spec(s)


# ---------------------------------------------------------------------------
# Field files
# ---------------------------------------------------------------------------
def _entry(settings):
    lines = []
    for key, val in settings.items():
        if key.startswith("_"):
            continue
        if key in ("value", "inletValue", "p", "p0"):
            if isinstance(val, (list, tuple)):
                val = "uniform (" + " ".join(str(c) for c in val) + ")"
            elif not str(val).startswith(("uniform", "nonuniform")):
                val = f"uniform {val}"
        elif isinstance(val, (list, tuple)):
            val = "(" + " ".join(str(c) for c in val) + ")"
        lines.append(f"        {key:14s} {val};")
    return "\n".join(lines)


def write_field(case, name, cls, dims, internal, patch_bcs):
    body = header(cls, name, "0")
    body += f"dimensions      {dims};\n\ninternalField   {internal};\n\nboundaryField\n{{\n"
    for patch, settings in patch_bcs.items():
        body += f"    {patch}\n    {{\n{_entry(settings)}\n    }}\n"
    _write(Path(case) / "0" / name, body + "}\n")


DIMS = {"U": "[0 1 -1 0 0 0 0]", "p_rgh": "[1 -1 -2 0 0 0 0]", "p": "[1 -1 -2 0 0 0 0]",
        "T": "[0 0 0 1 0 0 0]", "k": "[0 2 -2 0 0 0 0]", "epsilon": "[0 2 -3 0 0 0 0]",
        "omega": "[0 0 -1 0 0 0 0]", "nut": "[0 2 -1 0 0 0 0]", "alphat": "[1 -1 -1 0 0 0 0]"}


def write_all_fields(case, initial, bcs):
    """initial: field -> internal value; bcs: patch -> field -> settings.

    A 'value' entry is added automatically where OpenFOAM needs one.
    """
    no_value = {"empty", "zeroGradient", "noSlip", "fixedFluxPressure", "symmetryPlane", "slip"}
    for field, init in initial.items():
        cls = "volVectorField" if field == "U" else "volScalarField"
        internal = (f"uniform ({init[0]} {init[1]} {init[2]})" if field == "U" else f"uniform {init}")
        per_patch = {}
        for patch, fields in bcs.items():
            s = dict(fields[field])
            if s["type"] not in no_value and "value" not in s:
                s["value"] = init
            per_patch[patch] = s
        write_field(case, field, cls, DIMS[field], internal, per_patch)


# ---------------------------------------------------------------------------
# System and constant files (identical settings for every benchmark)
# ---------------------------------------------------------------------------
def write_case_files(case, *, max_iter, mu, Pr=0.71, cp=1005.0, molar_mass=28.96,
                     eos="perfectGas", rho0=None, T0=None, beta=None,
                     gravity=(0, 0, 0), turbulence="laminar", residual=1e-6,
                     closed=False, extra_div=None, residual_h=None, residual_p=None,
                     transient=None):
    # transient: None for the steady solver (Stage 3 benchmarks), or a dict for
    # the transient solver buoyantPimpleFoam used for the room (Stage 4):
    #   {"end_time": s, "write_interval": s, "write_from": s, "max_co": Courant,
    #    "max_dt": s, "dt0": s}
    # Fields are written every write_interval seconds; the WSL collector keeps
    # those from write_from on (for averaging and videos) and deletes the rest.
    # residual_h, residual_p: convergence targets for the energy and pressure
    # equations; None = same as `residual`. Closed boxes pass residual_p = 1e-5
    # (their p_rgh residual has a round-off floor near 1e-6, see fvSolution
    # below), and isothermal cases a loose residual_h (see s3_01, cavity).
    residual_h = residual if residual_h is None else residual_h
    residual_p = residual if residual_p is None else residual_p
    case = Path(case)
    for sub in ("0", "constant", "system"):
        (case / sub).mkdir(parents=True, exist_ok=True)
    # Gravity
    _write(case / "constant" / "g",
        header("uniformDimensionedVectorField", "g", "constant") +
        f"dimensions      [0 1 -2 0 0 0 0];\nvalue           ({gravity[0]} {gravity[1]} {gravity[2]});\n")
    # Thermophysical properties: ideal gas (baseline) or Boussinesq
    eos_coeffs = ""
    if eos == "Boussinesq":
        eos_coeffs = (f"    equationOfState\n    {{\n        rho0            {rho0};\n"
                      f"        T0              {T0};\n        beta            {beta};\n    }}\n")
    _write(case / "constant" / "thermophysicalProperties",
        header("dictionary", "thermophysicalProperties", "constant") +
        "thermoType\n{\n    type            heRhoThermo;\n    mixture         pureMixture;\n"
        "    transport       const;\n    thermo          hConst;\n"
        f"    equationOfState {eos};\n    specie          specie;\n"
        "    energy          sensibleEnthalpy;\n}\n\nmixture\n{\n"
        f"    specie\n    {{\n        molWeight       {molar_mass};\n    }}\n{eos_coeffs}"
        f"    thermodynamics\n    {{\n        Cp              {cp};\n        Hf              0;\n    }}\n"
        f"    transport\n    {{\n        mu              {mu:.8g};\n        Pr              {Pr};\n    }}\n}}\n")
    # Turbulence
    if turbulence == "laminar":
        turb = "simulationType  laminar;\n"
    else:
        turb = (f"simulationType  RAS;\n\nRAS\n{{\n    RASModel        {turbulence};\n"
                "    turbulence      on;\n    printCoeffs     on;\n}\n")
    _write(case / "constant" / "turbulenceProperties",
        header("dictionary", "turbulenceProperties", "constant") + turb)
    if transient is not None:
        _write_transient_controls(case, transient)
        _write_schemes(case, "Euler", extra_div)
        return
    # Run control: steady, stops early when the residuals are below `residual`
    _write(case / "system" / "controlDict",
        header("dictionary", "controlDict", "system") +
        "application     buoyantSimpleFoam;\nstartFrom       startTime;\nstartTime       0;\n"
        f"stopAt          endTime;\nendTime         {max_iter};\ndeltaT          1;\n"
        f"writeControl    timeStep;\nwriteInterval   {max_iter};\npurgeWrite      1;\n"
        "writeFormat     ascii;\nwritePrecision  10;\ntimeFormat      general;\n"
        "timePrecision   6;\nrunTimeModifiable true;\n")
    _write_schemes(case, "steadyState", extra_div)
    ref = "    pRefCell        0;\n    pRefValue       100000;\n" if closed else ""
    _write(case / "system" / "fvSolution",
        header("dictionary", "fvSolution", "system") +
        # p_rgh: stop at 1e-8, at 1 % of the starting residual, or after 30
        # sweeps. In closed boxes (the cavities) GAMG reaches a round-off floor
        # near 5e-7 late in the run and cannot get further; without the 30-sweep
        # cap it then spends 200 sweeps per iteration for nothing (4x slower).
        # Open cases (step, room) need at most 16 sweeps, so the cap never acts.
        "solvers\n{\n    p_rgh\n    {\n        solver          GAMG;\n        smoother        DIC;\n"
        "        tolerance       1e-8;\n        relTol          0.01;\n        maxIter         30;\n    }\n"
        '    "(U|h|k|epsilon|omega)"\n    {\n        solver          PBiCGStab;\n'
        "        preconditioner  DILU;\n        tolerance       1e-9;\n        relTol          0.1;\n    }\n}\n\n"
        # pMinFactor / pMaxFactor keep the pressure within 90-110 % of its starting
        # value during the first violent iterations (stops a negative density)
        "SIMPLE\n{\n    momentumPredictor yes;\n    nNonOrthogonalCorrectors 0;\n"
        "    pMinFactor      0.9;\n    pMaxFactor      1.1;\n" + ref +
        f"    residualControl\n    {{\n        p_rgh           {residual_p};\n        U               {residual};\n"
        f"        h               {residual_h};\n        \"(k|epsilon|omega)\" {residual};\n    }}\n}}\n\n"
        "relaxationFactors\n{\n    fields\n    {\n        rho             1.0;\n        p_rgh           0.7;\n    }\n"
        "    equations\n    {\n        U               0.3;\n        h               0.3;\n"
        '        "(k|epsilon|omega)" 0.5;\n    }\n}\n')


def _write_schemes(case, ddt, extra_div=None):
    """fvSchemes: the SAME spatial schemes for the steady benchmarks (Stage 3)
    and the transient room (Stage 4): second-order linearUpwind for velocity
    and energy, first-order upwind for the turbulence quantities."""
    # Schemes: second-order (linearUpwind) for velocity, as in the room model
    div = ["    div(phi,U)      bounded Gauss linearUpwind grad(U);",
           "    div(phi,h)      bounded Gauss linearUpwind grad(h);",
           "    div(phi,K)      bounded Gauss linear;",
           "    div(phi,k)      bounded Gauss upwind;",
           "    div(phi,epsilon) bounded Gauss upwind;",
           "    div(phi,omega)  bounded Gauss upwind;",
           "    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;"]
    if ddt != "steadyState":
        # "bounded" removes the continuity error of an unconverged STEADY
        # iteration; in a transient run it is wrong (it made the first room test
        # produce temperatures of -22 C and 146 C at rack corners), so it goes.
        div = [d.replace("bounded Gauss", "Gauss") for d in div]
    _write(case / "system" / "fvSchemes",
        header("dictionary", "fvSchemes", "system") +
        f"ddtSchemes      {{ default {ddt}; }}\ngradSchemes     {{ default Gauss linear; }}\n"
        "divSchemes\n{\n    default         none;\n" + "\n".join(div + (extra_div or [])) + "\n}\n"
        "laplacianSchemes { default Gauss linear corrected; }\n"
        "interpolationSchemes { default linear; }\nsnGradSchemes   { default corrected; }\n"
        "wallDist        { method meshWave; }\n")


def _write_transient_controls(case, tr):
    """controlDict and fvSolution for the transient solver buoyantPimpleFoam.

    The time step adapts so the Courant number (cells crossed per step) stays
    below max_co. PIMPLE with one outer corrector and two pressure correctors
    is the standard PISO-like setting, as in the Stage 2 rack test.
    """
    _write(case / "system" / "controlDict",
        header("dictionary", "controlDict", "system") +
        "application     buoyantPimpleFoam;\nstartFrom       latestTime;\nstartTime       0;\n"
        f"stopAt          endTime;\nendTime         {tr['end_time']};\ndeltaT          {tr.get('dt0', 0.005)};\n"
        f"writeControl    adjustableRunTime;\nwriteInterval   {tr['write_interval']};\npurgeWrite      0;\n"
        "writeFormat     ascii;\nwritePrecision  8;\ntimeFormat      general;\n"
        "timePrecision   6;\nrunTimeModifiable true;\n"
        f"adjustTimeStep  yes;\nmaxCo           {tr.get('max_co', 2)};\nmaxDeltaT       {tr.get('max_dt', 0.1)};\n")
    _write(case / "system" / "fvSolution",
        header("dictionary", "fvSolution", "system") +
        "solvers\n{\n"
        '    "rho.*"\n    {\n        solver          diagonal;\n    }\n'
        "    p_rgh\n    {\n        solver          GAMG;\n        smoother        DIC;\n"
        "        tolerance       1e-7;\n        relTol          0.01;\n        maxIter         30;\n    }\n"
        "    p_rghFinal\n    {\n        $p_rgh;\n        relTol          0;\n    }\n"
        '    "(U|h|k|epsilon|omega)"\n    {\n        solver          PBiCGStab;\n'
        "        preconditioner  DILU;\n        tolerance       1e-8;\n        relTol          0.1;\n    }\n"
        '    "(U|h|k|epsilon|omega)Final"\n    {\n        $U;\n        relTol          0;\n    }\n}\n\n'
        "PIMPLE\n{\n    momentumPredictor yes;\n    nOuterCorrectors 1;\n"
        "    nCorrectors     2;\n    nNonOrthogonalCorrectors 0;\n}\n")


# ---------------------------------------------------------------------------
# Reading results
# ---------------------------------------------------------------------------
def latest_time_dir(case):
    """The highest-numbered time folder (the last iteration written)."""
    times = [p for p in Path(case).iterdir() if p.is_dir() and re.fullmatch(r"[0-9.eE+-]+", p.name)]
    times = [p for p in times if float(p.name) > 0]
    if not times:
        raise FileNotFoundError(f"no results written in {case}")
    return max(times, key=lambda p: float(p.name))


def read_internal_field(path):
    """Cell values of a field file: (N,) for scalars, (N, 3) for vectors."""
    text = Path(path).read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<(scalar|vector)>\s*(\d+)\s*\(", text)
    if m is None:
        u = re.search(r"internalField\s+uniform\s+(.*?);", text)
        raise ValueError(f"{path}: internalField is uniform ({u.group(1) if u else '?'})")
    kind, n = m.group(1), int(m.group(2))
    start = m.end()
    if kind == "scalar":
        end = text.index(")", start)
        vals = np.array(text[start:end].split(), dtype=float)
    else:
        block = text[start:]
        vals = np.array(re.findall(r"\(([-+0-9.eE]+) ([-+0-9.eE]+) ([-+0-9.eE]+)\)", block)[:n], dtype=float)
    if len(vals) != n:
        raise ValueError(f"{path}: expected {n} values, read {len(vals)}")
    return vals


def save_spec(case, mesh, meta):
    """Save the mesh description and case information next to the case."""
    _write(Path(case) / "case_info.json", json.dumps({"mesh": mesh.spec(), **meta}, indent=2))
