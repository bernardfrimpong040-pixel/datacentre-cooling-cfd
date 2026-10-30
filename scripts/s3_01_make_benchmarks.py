"""
s3_01_make_benchmarks.py  --  Stage 3, step 1: write every validation case.

All cases use the SAME solver (buoyantSimpleFoam), discretisation schemes and
linear-solver settings (src/foam_case.py), so passing them tells us the
settings we use for the server room are trustworthy.

Benchmarks written into cases/s3_<name>/ :
  1. Lid-driven cavity (Ghia et al. 1982), laminar, no gravity:
       Re = 100 on a 64x64 mesh; Re = 1000 on 32x32, 64x64, 128x128 (mesh study)
  2. Differentially heated square cavity (de Vahl Davis 1983), laminar, air:
       Ra = 1e4 (64x64); Ra = 1e5 on 32, 64, 128 (mesh study);
       Ra = 1e6 (128x128); Ra = 1e5 (64x64) with the Boussinesq equation of state
  3. Turbulent backward-facing step (Driver & Seegmiller 1985), RANS:
       realizable k-epsilon on 3 meshes (mesh study); standard k-epsilon and
       k-omega SST on the medium mesh (turbulence-model sensitivity)

It also predicts each case's run time on THIS laptop from the Stage 1
speed measurement, so you know how long Stage 3 takes before you start.

Run time: about 2 seconds.
Run from the project folder:   python scripts/s3_01_make_benchmarks.py
"""

import json
import math
import shutil
import sys
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_DIR / "src"))
from foam_case import RectMesh, write_all_fields, write_case_files, save_spec, _write  # noqa: E402

CASES = PROJECT_DIR / "cases"
OUT = PROJECT_DIR / "results" / "stage3"
R_SPECIFIC = 8314.462 / 28.96     # J/(kg K) for air
P0 = 1.0e5                        # operating pressure, Pa
G = 9.81
KELVIN = 273.15

# Cost of one buoyantSimpleFoam iteration relative to one icoFoam step (the
# factor F of the Stage 1 run-time model). Stage 1 assumed F = 4; the Stage 3
# runs on the development machine measured F = 0.5-0.85 (1.6-2.6 us per cell
# per iteration against about 3.1 us per step for the icoFoam smoke test). We
# use 0.8, near the slow end, so the estimates are not optimistic.
F_ASSUMED = 0.8

# Iteration cap for the laminar cavities (they stop earlier when converged)
MAX_ITER_CAVITY = 60000
# Convergence target for velocity and temperature in the closed cavities
CLOSED_RESIDUAL = 1e-7
# Iterations each case needed on the development machine (OpenFOAM v1912), used
# only for the run-time estimate printed below and to start the longest runs first.
EXPECTED_ITER = {
    "s3_cavity_Re100_n64": 6600, "s3_cavity_Re1000_n32": 3200, "s3_cavity_Re1000_n64": 7500,
    "s3_cavity_Re1000_n128": 17800,
    "s3_heated_Ra1e4_n64": 9100, "s3_heated_Ra1e5_n32": 2500, "s3_heated_Ra1e5_n64": 8100,
    "s3_heated_Ra1e5_n128": 25900, "s3_heated_Ra1e6_n128": 20000,
    "s3_heated_Ra1e5_n64_boussinesq": 8100,
    "s3_bfs_realizableKE_coarse": 2500, "s3_bfs_realizableKE_medium": 4300,
    "s3_bfs_realizableKE_fine": 7800, "s3_bfs_kEpsilon_medium": 4900, "s3_bfs_kOmegaSST_medium": 5200,
}


def fresh(name):
    case = CASES / f"s3_{name}"
    if case.exists():
        shutil.rmtree(case)
    for sub in ("0", "constant", "system"):
        (case / sub).mkdir(parents=True)
    return case


def finish(case, mesh, meta, plan):
    _write(case / "system" / "blockMeshDict", mesh.blockmesh_text())
    save_spec(case, mesh, meta)
    plan.append({"case": case.name, "cells": mesh.n_cells(), "max_iter": meta["max_iter"],
                 "expected_iter": meta["expected_iter"]})


# ---------------------------------------------------------------------------
# 1. Lid-driven cavity
# ---------------------------------------------------------------------------
def make_cavity(re, n, plan):
    L, U, T = 0.1, 1.0, 300.0                      # box size (m), lid speed (m/s), temperature (K)
    rho = P0 / (R_SPECIFIC * T)                    # ideal-gas density, about 1.161 kg/m^3
    mu = rho * U * L / re                          # viscosity that gives the wanted Re = rho U L / mu
    case = fresh(f"cavity_Re{re}_n{n}")
    mesh = RectMesh([0, L], [0, L], [n], [n])
    mesh.add_patch("lid", "wall", [("y", 0, 1)])
    mesh.add_patch("fixedWalls", "wall", [("x", 0, 0), ("x", 1, 0), ("y", 0, 0)])
    wall = {"U": {"type": "noSlip"}, "p_rgh": {"type": "fixedFluxPressure"},
            "p": {"type": "calculated"}, "T": {"type": "zeroGradient"}}
    lid = dict(wall, U={"type": "fixedValue", "value": (U, 0, 0)})
    empty = {f: {"type": "empty"} for f in ("U", "p_rgh", "p", "T")}
    write_all_fields(case, {"U": (0, 0, 0), "p_rgh": P0, "p": P0, "T": T},
                     {"lid": lid, "fixedWalls": wall, "frontAndBack": empty})
    # The cavity is isothermal (T = 300 K everywhere). The energy equation still
    # runs, but h only changes by tiny viscous-heating amounts, so its normalised
    # residual is noise and creeps down for 10,000+ extra iterations after U and
    # p_rgh have converged. It is therefore not used to judge convergence here.
    # In a closed box the pressure residual has a round-off floor just below 1e-6
    # (the solver cannot reduce it further), so stopping when it reaches 1e-6
    # would depend on noise. Pressure is therefore judged at 1e-5 and velocity
    # (and temperature in the heated cavity) at the stricter 1e-7, whose residual
    # falls smoothly; this also keeps the slow final drift of the solution, which
    # was 0.7 % in u_max at Ra 1e5 when stopping at 1e-6, out of the results.
    write_case_files(case, max_iter=MAX_ITER_CAVITY, mu=mu, closed=True, residual=CLOSED_RESIDUAL,
                     residual_h=1e-3, residual_p=1e-5)
    meta = {"benchmark": "cavity", "Re": re, "n": n, "L": L, "U_lid": U, "max_iter": MAX_ITER_CAVITY,
            "expected_iter": EXPECTED_ITER[case.name]}
    finish(case, mesh, meta, plan)


# ---------------------------------------------------------------------------
# 2. Differentially heated square cavity
# ---------------------------------------------------------------------------
def make_heated(ra, n, plan, eos="perfectGas"):
    L, dT, T0, Pr = 0.1, 10.0, 300.0, 0.71         # size (m), hot-cold difference (K), mean T (K)
    beta = 1.0 / T0                                # ideal gas: beta = 1/T
    rho0 = P0 / (R_SPECIFIC * T0)
    # Ra = g beta dT L^3 / (nu alpha), alpha = nu / Pr  =>  nu = sqrt(g beta dT L^3 Pr / Ra)
    nu = math.sqrt(G * beta * dT * L ** 3 * Pr / ra)
    mu = rho0 * nu
    tag = "" if eos == "perfectGas" else "_boussinesq"
    case = fresh(f"heated_Ra{ra:.0e}_n{n}{tag}".replace("+0", ""))
    mesh = RectMesh([0, L], [0, L], [n], [n])
    mesh.add_patch("hot", "wall", [("x", 0, 0)])
    mesh.add_patch("cold", "wall", [("x", 1, 0)])
    mesh.add_patch("adiabatic", "wall", [("y", 0, 0), ("y", 0, 1)])
    base = {"U": {"type": "noSlip"}, "p_rgh": {"type": "fixedFluxPressure"}, "p": {"type": "calculated"}}
    bcs = {"hot": dict(base, T={"type": "fixedValue", "value": T0 + dT / 2}),
           "cold": dict(base, T={"type": "fixedValue", "value": T0 - dT / 2}),
           "adiabatic": dict(base, T={"type": "zeroGradient"}),
           "frontAndBack": {f: {"type": "empty"} for f in ("U", "p_rgh", "p", "T")}}
    write_all_fields(case, {"U": (0, 0, 0), "p_rgh": P0, "p": P0, "T": T0}, bcs)
    write_case_files(case, max_iter=MAX_ITER_CAVITY, mu=mu, Pr=Pr, gravity=(0, -G, 0), closed=True,
                     residual=CLOSED_RESIDUAL, residual_p=1e-5,      # closed box: see make_cavity
                     eos=eos, rho0=round(rho0, 6), T0=T0, beta=beta)
    meta = {"benchmark": "heated", "Ra": ra, "n": n, "L": L, "dT": dT, "T0": T0, "Pr": Pr,
            "nu": nu, "alpha": nu / Pr, "eos": eos, "max_iter": MAX_ITER_CAVITY,
            "expected_iter": EXPECTED_ITER[case.name]}
    finish(case, mesh, meta, plan)


# ---------------------------------------------------------------------------
# 3. Turbulent backward-facing step (Driver & Seegmiller 1985)
# ---------------------------------------------------------------------------
# Step height H = 1.27 cm, reference speed 44.2 m/s, Re_H = 36,000; the channel is
# 8H high upstream and 9H downstream. As in the NASA reference set-up, the inflow
# length is chosen so that the boundary layer that grows naturally along the step
# top is about 1.5H thick just before the step (measured at x = -4H by
# s3_02_analyse_benchmarks.py). With the inflow at -80H it was only 1.07H; a
# turbulent boundary layer grows like x^0.8, so (1.5/1.07)^(1/0.8) = 1.53 times
# the length is needed: the inflow is at -120H.
L_UP = 120
BFS_MESHES = {"coarse": (100, 100, 17, 20, 20), "medium": (150, 150, 25, 30, 30),
              "fine": (225, 225, 38, 45, 45)}


def make_bfs(model, level, plan):
    H, U0, T = 0.0127, 44.2, 300.0
    rho = P0 / (R_SPECIFIC * T)
    mu = rho * U0 * H / 36000.0                     # gives Re_H = 36,000 (mu is about 1.8e-5, i.e. air)
    nx_up, nx_down, ny_step, ny_low, ny_high = BFS_MESHES[level]
    case = fresh(f"bfs_{model}_{level}")
    # x levels: inlet (-120H) | step (0) | outlet (30H)
    # y levels: lower floor (0) | step top (H) | middle (5H) | top wall (9H)
    # Grading (last cell / first cell): fine near the step in x; in y fine near the
    # step top and the upper wall, uniform in the bottom block (0 to H) behind the step
    mesh = RectMesh([-L_UP * H, 0.0, 30 * H], [0.0, H, 5 * H, 9 * H],
                    [nx_up, nx_down], [ny_step, ny_low, ny_high],
                    grade_x=[0.1, 5.0], grade_y=[1.0, 8.0, 0.125],
                    active=[(0, 1), (0, 2), (1, 0), (1, 1), (1, 2)])
    mesh.add_patch("inlet", "patch", [("x", 0, 1), ("x", 0, 2)])
    mesh.add_patch("outlet", "patch", [("x", 2, 0), ("x", 2, 1), ("x", 2, 2)])
    mesh.add_patch("lowerWall", "wall", [("y", 0, 1), ("x", 1, 0), ("y", 1, 0)])
    mesh.add_patch("upperWall", "wall", [("y", 0, 3), ("y", 1, 3)])
    # Inlet turbulence: I = 1 %, mixing length 0.07 x 8H (the upstream channel height)
    k_in = 1.5 * (0.01 * U0) ** 2
    l_in = 0.07 * 8 * H
    eps_in = 0.09 ** 0.75 * k_in ** 1.5 / l_in
    om_in = k_in ** 0.5 / (0.09 ** 0.25 * l_in)
    wall = {"U": {"type": "noSlip"}, "p_rgh": {"type": "fixedFluxPressure"}, "p": {"type": "calculated"},
            "T": {"type": "zeroGradient"}, "k": {"type": "kqRWallFunction"},
            "epsilon": {"type": "epsilonWallFunction"}, "omega": {"type": "omegaWallFunction"},
            "nut": {"type": "nutUSpaldingWallFunction"},
            "alphat": {"type": "compressible::alphatJayatillekeWallFunction", "Prt": 0.85}}
    bcs = {
        "inlet": {"U": {"type": "fixedValue", "value": (U0, 0, 0)}, "p_rgh": {"type": "fixedFluxPressure"},
                  "p": {"type": "calculated"}, "T": {"type": "fixedValue", "value": T},
                  "k": {"type": "fixedValue", "value": k_in}, "epsilon": {"type": "fixedValue", "value": eps_in},
                  "omega": {"type": "fixedValue", "value": om_in},
                  "nut": {"type": "calculated"}, "alphat": {"type": "calculated"}},
        "outlet": {"U": {"type": "inletOutlet", "inletValue": (0, 0, 0)},
                   "p_rgh": {"type": "prghPressure", "p": P0}, "p": {"type": "calculated"},
                   "T": {"type": "inletOutlet", "inletValue": T},
                   "k": {"type": "inletOutlet", "inletValue": k_in},
                   "epsilon": {"type": "inletOutlet", "inletValue": eps_in},
                   "omega": {"type": "inletOutlet", "inletValue": om_in},
                   "nut": {"type": "calculated"}, "alphat": {"type": "calculated"}},
        "lowerWall": wall, "upperWall": wall,
        "frontAndBack": {f: {"type": "empty"} for f in
                         ("U", "p_rgh", "p", "T", "k", "epsilon", "omega", "nut", "alphat")},
    }
    write_all_fields(case, {"U": (0, 0, 0), "p_rgh": P0, "p": P0, "T": T, "k": k_in,
                            "epsilon": eps_in, "omega": om_in, "nut": 0, "alphat": 0}, bcs)
    # The step flow is isothermal (T = 300 K everywhere). With the Boussinesq equation
    # of state the density is then exactly constant, as in the low-speed experiment
    # (Mach 0.13); the ideal-gas law makes the pressure-density coupling blow up in
    # the first iterations of this fast (44 m/s) flow.
    write_case_files(case, max_iter=10000, mu=mu, turbulence=model, residual=1e-6,
                     eos="Boussinesq", rho0=round(rho, 6), T0=T, beta=1.0 / T)
    meta = {"benchmark": "bfs", "eos": "Boussinesq (constant density, isothermal)", "model": model, "level": level, "H": H, "U0": U0,
            "Re_H": rho * U0 * H / mu, "max_iter": 10000,
            "expected_iter": EXPECTED_ITER[case.name]}
    finish(case, mesh, meta, plan)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for old in CASES.glob("s3_*"):          # remove cases from an earlier run
        shutil.rmtree(old)
    plan = []
    make_cavity(100, 64, plan)
    for n in (32, 64, 128):
        make_cavity(1000, n, plan)
    make_heated(1e4, 64, plan)
    for n in (32, 64, 128):
        make_heated(1e5, n, plan)
    make_heated(1e6, 128, plan)
    make_heated(1e5, 64, plan, eos="Boussinesq")
    for level in ("coarse", "medium", "fine"):
        make_bfs("realizableKE", level, plan)
    for model in ("kEpsilon", "kOmegaSST"):
        make_bfs(model, "medium", plan)

    # ---- Predicted run times on this laptop (from the Stage 1 smoke test) -------
    speed_file = PROJECT_DIR / "results" / "stage1" / "openfoam_speed.txt"
    us = None
    if speed_file.exists():
        for line in speed_file.read_text().splitlines():
            if line.startswith("microseconds_per_cell_step"):
                us = float(line.split(":")[1])
    total = 0.0
    print(f"{'case':42s} {'cells':>8s} {'iters (est.)':>12s} {'time (est.)':>12s}")
    for p in plan:
        if us is not None:
            p["est_minutes"] = us * 1e-6 * p["cells"] * p["expected_iter"] * F_ASSUMED / 60
            total += p["est_minutes"]
        t = f"{p['est_minutes']:.1f} min" if us is not None else "run s1 first"
        print(f"{p['case']:42s} {p['cells']:>8,d} {p['expected_iter']:>12,d} {t:>12s}")
    if us is not None:
        longest = max(p["est_minutes"] for p in plan)
        wall = max(longest, total / 6)
        print(f"Total, one case at a time: {total:.0f} min. Running 6 at once (the run script does "
              f"this) takes about {wall:.0f}-{1.5 * wall:.0f} min: never less than the longest case "
              f"({longest:.0f} min), and cores slow down a little when all are busy.")
    (OUT / "run_plan.json").write_text(json.dumps({"F_assumed": F_ASSUMED, "speed_us": us,
                                                   "cases": plan}, indent=2))
    print(f"Wrote {len(plan)} cases into {CASES}")


if __name__ == "__main__":
    main()
