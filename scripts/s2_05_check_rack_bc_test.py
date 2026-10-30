"""
s2_05_check_rack_bc_test.py  --  Stage 2, step 5: read the OpenFOAM result of
the rack/tile test case and check that the boundary conditions do what the
paper says.

Run it AFTER (from Windows):
    python scripts/s2_04_make_rack_bc_test.py
    wsl -d Ubuntu-24.04 bash wsl/s2_run_rack_bc_test.sh

The test case is transient. For every time written between 60 s and 120 s
(folders time_62 ... time_120, every 2 s) it reads two files OpenFOAM wrote:
    T    temperature on every boundary face (K)
    phi  mass flux through every boundary face (kg/s; + = out of the room)
and computes four checks on the TIME AVERAGE over those snapshots (the flow
above the rack is unsteady, so single snapshots differ; the spread between
them is reported too). Tolerances in brackets:
    1. rack front outflow = rack back inflow = the set rack mass flow   (0.1 %)
    2. tile inflow = return-vent outflow                                (0.5 %)
    3. T(rackBack) - flux-averaged T(rackFront) = Q/(m cp) = 12 K        (0.01 K)
    4. heat carried out by the return air = rack heat Q minus the work
       done lifting the air against gravity                             (0.5 %)
       m_vent cp (T_vent - T_tile) = Q - m_tile g H   (walls are adiabatic)
Results go to results/stage2/rack_bc_test_check.json and a LaTeX table.

Run time: about 1 second.
"""

import json
import re
import sys
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent
RES = PROJECT_DIR / "results" / "stage2" / "rack_bc_test"
BC_FILE = PROJECT_DIR / "results" / "stage2" / "bc_2d_baseline.json"
ROOM_FILE = PROJECT_DIR / "config" / "room_baseline.json"
OUT_JSON = PROJECT_DIR / "results" / "stage2" / "rack_bc_test_check.json"
TABLE = PROJECT_DIR / "paper" / "tables" / "tab_s2_rack_bc_test.tex"
G = 9.81


def n_faces(boundary_text, patch):
    """Number of faces of `patch`, read from OpenFOAM's constant/polyMesh/boundary."""
    m = re.search(r"\n\s*" + re.escape(patch) + r"\s*\n\s*\{(.*?)\}", boundary_text, re.S)
    if m is None:
        raise ValueError(f"patch {patch} not in the boundary file")
    return int(re.search(r"nFaces\s+(\d+)\s*;", m.group(1)).group(1))


def patch_values(field_text, patch, nfaces):
    """Return one value per face of `patch` from an OpenFOAM field file.

    OpenFOAM writes either
        value uniform 303.14;                     (same value on every face)
        value nonuniform List<scalar> 3 (1 2 3);  (one value per face)
    A 'uniform' value is repeated nfaces times so sums are always correct.
    """
    bf = field_text[field_text.index("boundaryField"):]
    m = re.search(r"\n\s*" + re.escape(patch) + r"\s*\n\s*\{(.*?)\n\s*\}", bf, re.S)
    if m is None:
        raise ValueError(f"patch {patch} not found")
    block = m.group(1)
    uni = re.search(r"\bvalue\s+uniform\s+([-+0-9.eE]+)\s*;", block)
    if uni:
        return [float(uni.group(1))] * nfaces
    non = re.search(r"\bvalue\s+nonuniform\s+List<scalar>\s*(\d+)\s*\((.*?)\)", block, re.S)
    if non:
        vals = [float(x) for x in non.group(2).split()]
        if len(vals) != nfaces:
            raise ValueError(f"patch {patch}: expected {nfaces} values, read {len(vals)}")
        return vals
    raise ValueError(f"patch {patch} has no 'value' entry (zeroGradient patches do not write one)")


def one_iteration(folder, boundary_text, cp, height):
    """All quantities for one written iteration."""
    T_text = (folder / "T").read_text()
    phi_text = (folder / "phi").read_text()
    out = {}
    for patch in ("rackFront", "rackBack", "tiles", "returnVent"):
        nf = n_faces(boundary_text, patch)
        phis = patch_values(phi_text, patch, nf)
        temps = patch_values(T_text, patch, nf)
        out[f"m_{patch}"] = abs(sum(phis))
        out[f"T_{patch}"] = sum(p * t for p, t in zip(phis, temps)) / sum(phis)   # flux-weighted
        out[f"suction_spread_{patch}"] = (max(phis) - min(phis)) / abs(sum(phis) / nf)
    # Heat leaving with the return air, and the work spent lifting the tile air
    # from the floor (y = 0) to the ceiling vent (y = H): m g H.
    out["heat_out_W"] = out["m_returnVent"] * cp * (out["T_returnVent"] - out["T_tiles"])
    out["lift_work_W"] = out["m_tiles"] * G * height
    return out


def main():
    iters = sorted(RES.glob("time_*"), key=lambda p: float(p.name[5:]))
    if not iters or not (RES / "boundary").exists():
        sys.exit("No test results. Run first:  wsl -d Ubuntu-24.04 bash wsl/s2_run_rack_bc_test.sh")
    boundary_text = (RES / "boundary").read_text()
    vals = json.loads(BC_FILE.read_text())["values"]
    room = json.loads(ROOM_FILE.read_text())
    cp = room["air"]["cp"]
    H = room["room"]["height_above_floor_z"]
    phi_ratio = room["cooling_units"]["airflow_ratio_to_racks"]
    m_set = vals["rack_mass_flow_per_row_kg_s"]
    q = vals["rack_heat_per_row_W"]

    per_iter = {p.name[5:]: one_iteration(p, boundary_text, cp, H) for p in iters}
    keys = next(iter(per_iter.values())).keys()
    mean = {k: sum(d[k] for d in per_iter.values()) / len(per_iter) for k in keys}
    spread = {k: max(d[k] for d in per_iter.values()) - min(d[k] for d in per_iter.values()) for k in keys}

    dt = mean["T_rackBack"] - mean["T_rackFront"]
    dt_expected = q / (mean["m_rackFront"] * cp)
    target = q - mean["lift_work_W"]
    checks = {
        "rack_mass_balance": {
            "value": max(abs(mean["m_rackFront"] - m_set), abs(mean["m_rackBack"] - m_set)) / m_set,
            "limit": 1e-3,
            "text": f"front {mean['m_rackFront']:.5f}, back {mean['m_rackBack']:.5f}, set {m_set:.5f} kg/s"},
        "room_mass_balance": {
            "value": abs(mean["m_returnVent"] - mean["m_tiles"]) / mean["m_tiles"],
            "limit": 5e-3,
            "text": f"tiles {mean['m_tiles']:.5f}, vent {mean['m_returnVent']:.5f} kg/s "
                    f"(set {phi_ratio * m_set:.5f})"},
        "rack_temperature_rise": {
            "value": abs(dt - dt_expected), "limit": 0.01,
            "text": f"T_back - T_front = {dt:.4f} K, Q/(m cp) = {dt_expected:.4f} K"},
        "room_energy_balance": {
            "value": abs(mean["heat_out_W"] - target) / q, "limit": 5e-3,
            "text": f"heat out with return air {mean['heat_out_W']:.1f} W; "
                    f"Q - m g H = {q:.1f} - {mean['lift_work_W']:.1f} = {target:.1f} W "
                    f"(snapshots range over {spread['heat_out_W']:.0f} W)"},
    }
    for c in checks.values():
        c["passed"] = bool(c["value"] <= c["limit"])
    info = {"iterations_used": list(per_iter), "mean": mean, "spread_over_iterations": spread}
    for name in ("converged.txt", "run_time.txt", "iterations.txt"):
        if (RES / name).exists():
            info[name] = (RES / name).read_text().strip()
    OUT_JSON.write_text(json.dumps({"checks": checks, "info": info}, indent=2))

    # ---- LaTeX table ------------------------------------------------------------
    labels = {"rack_mass_balance": "Rack outflow = inflow = set flow",
              "room_mass_balance": "Tile inflow = vent outflow",
              "rack_temperature_rise": "$T_{\\text{back}}-\\bar T_{\\text{front}} = Q/(\\dot m c_p)$",
              "room_energy_balance": "Heat out with return air $=Q-\\dot m gH$"}
    fmt = {"rack_mass_balance": "{:.1e}", "room_mass_balance": "{:.1e}",
           "rack_temperature_rise": "{:.1e} K", "room_energy_balance": "{:.2%}"}
    lines = ["\\begin{tabular}{llll}", "\\toprule", "Check & Error & Limit & Result \\\\", "\\midrule"]
    for k, c in checks.items():
        err = fmt[k].format(c["value"]).replace("%", "\\%")
        lim = fmt[k].format(c["limit"]).replace("%", "\\%")
        lines.append(f"{labels[k]} & {err} & {lim} & {'pass' if c['passed'] else 'FAIL'} \\\\")
    lines += ["\\midrule",
              f"\\multicolumn{{4}}{{l}}{{\\small Time averages over {len(per_iter)} snapshots, "
              f"{list(per_iter)[0]}--{list(per_iter)[-1]}~s; rack-face suction varies by "
              f"{100 * mean['suction_spread_rackFront']:.2f}\\,\\% across faces.}} \\\\",
              "\\bottomrule", "\\end{tabular}"]
    TABLE.parent.mkdir(parents=True, exist_ok=True)
    TABLE.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"Rack / tile boundary-condition test (time average of {len(per_iter)} snapshots, "
          f"{list(per_iter)[0]}-{list(per_iter)[-1]} s)")
    for k, c in checks.items():
        print(f"  [{'PASS' if c['passed'] else 'FAIL'}] {k}: {c['text']}")
    print(f"  temperatures (C): tiles {mean['T_tiles'] - 273.15:.3f}, rack front "
          f"{mean['T_rackFront'] - 273.15:.3f}, rack back {mean['T_rackBack'] - 273.15:.3f}, "
          f"vent {mean['T_returnVent'] - 273.15:.3f}")
    print(f"  max - min over the snapshots: vent T {spread['T_returnVent']:.3f} K, "
          f"rack-front T {spread['T_rackFront']:.4f} K")
    print(f"  rack-front suction: max-min face flux = {100 * mean['suction_spread_rackFront']:.2f} % of the mean")
    for name in ("converged.txt", "run_time.txt"):
        if name in info:
            print("  " + info[name].replace("\n", "; "))
    ok = all(c["passed"] for c in checks.values())
    print("ALL BOUNDARY-CONDITION CHECKS PASSED" if ok else "SOME CHECKS FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
