"""
s5a_02_tracer.py  --  Stage 5a, step 2: measure recirculation and bypass with a
passive EXHAUST TRACER, solved in Python on the time-averaged flow of each run.

Run it AFTER the Stage 5a runs (Windows, in the project folder):
    python scripts/s5a_02_tracer.py

The idea (paper, Section 10.2). Label every parcel of air with a number s:
s = 1 when it leaves a rack back (fresh exhaust), s = 0 when it leaves a tile
(fresh supply air). In between it is only carried by the flow and spread by
turbulent mixing, so wherever we look, s is the fraction of that air that has
come out of a server since it last left a tile. Then
  * at a rack inlet:      r = s                (recirculation fraction)
  * at the return grilles: b = 1 - s           (bypass fraction)
This is the direct measurement that the two-stream estimates of Stage 4,
r = (T_in - T_sup)/(T_out - T_sup), only approximate.

How it is solved. The steady transport equation of s,
    div(phi s) - div(Gamma grad s) = 0,
is discretised on OpenFOAM's own mesh of the run (the polyMesh copy saved
by the run script): for every cell, what flows out (phi s, upwind) minus what
flows in, minus the turbulent mixing across each face (Gamma A / d times the
difference), is zero. phi are the face mass fluxes AVERAGED over the window
(250-500 s, or 750-1000 s) by the collector, so they satisfy mass conservation; Gamma =
rho (nu/Pr + nut/Prt) uses the averaged turbulent viscosity nut, the same
mixing as heat. The resulting sparse linear system (one equation per cell)
is solved with scipy (added to requirements.txt).

What it leaves out. The URANS runs are unsteady: large slow eddies move air
around in addition to nut. Averaging phi first removes that extra mixing. To
measure how much that matters we solve, with the same code, the transport of
TEMPERATURE on the same averaged flow (rack backs at their averaged exhaust
temperature, tiles at 18 C) and compare it with the real time-averaged
temperature at the rack inlets ("closure check"); if the two agree, the
tracer is trustworthy.

Output: results/stage5a/tracer/<run>.json (recirculation by rack and height
band, bypass, closure check, conservation) and <run>_tracer.npz (the field).
Run time: about 1-2 minutes per run (most of it reading the saved frames and the mesh).
"""

import json
import re
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

PROJECT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_DIR / "src"))
from room_frames import Run                # noqa: E402

RUNS = PROJECT_DIR / "results" / "stage5a" / "runs"
OUT = PROJECT_DIR / "results" / "stage5a" / "tracer"
R_GAS = 8314.462 / 28.96
P0 = 101325.0
MU = 1.83e-5               # dynamic viscosity (Stage 2)
PR, PRT = 0.71, 0.85       # laminar and turbulent Prandtl numbers (Stage 2)
KELVIN = 273.15


# ---------------------------------------------------------------------------
# OpenFOAM mesh
# ---------------------------------------------------------------------------
def _body(path):
    text = Path(path).read_text()
    text = text[text.index("}", text.index("FoamFile")) + 1:]
    text = re.sub(r"//.*", "", text)
    m = re.search(r"\n(\d+)\s*\n\(", text)
    return text[m.end():], int(m.group(1))


def read_polymesh(d):
    """Points, faces (all quads for our box meshes), owner, neighbour, and the
    patches {name: (start face, number of faces)}."""
    d = Path(d)
    b, n = _body(d / "points")
    pts = np.array(re.findall(r"\(([-0-9.eE+]+) ([-0-9.eE+]+) ([-0-9.eE+]+)\)", b)[:n], float)
    b, n = _body(d / "faces")
    faces = np.array(re.findall(r"4\((\d+) (\d+) (\d+) (\d+)\)", b)[:n], int)
    if len(faces) != n:
        raise ValueError("not every face is a quadrilateral")
    b, n = _body(d / "owner")
    owner = np.array(b[:b.index(")")].split()[:n], int)
    b, n = _body(d / "neighbour")
    nei = np.array(b[:b.index(")")].split()[:n], int)
    text = (d / "boundary").read_text()
    patches = {m.group(1): (int(m.group(3)), int(m.group(2))) for m in
               re.finditer(r"\n\s*(\w+)\s*\n\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);", text)}
    return pts, faces, owner, nei, patches


def geometry(pts, faces, owner, nei):
    """Face centres, face areas and cell centres (box cells: mean of the face centres)."""
    fc = pts[faces].mean(axis=1)
    a = pts[faces[:, 2]] - pts[faces[:, 0]]
    b = pts[faces[:, 3]] - pts[faces[:, 1]]
    area = 0.5 * np.linalg.norm(np.cross(a, b), axis=1)
    n_cells = owner.max() + 1
    cc = np.zeros((n_cells, 3))
    cnt = np.zeros(n_cells)
    np.add.at(cc, owner, fc)
    np.add.at(cnt, owner, 1)
    np.add.at(cc, nei, fc[:len(nei)])
    np.add.at(cnt, nei, 1)
    return fc, area, cc / cnt[:, None]


# ---------------------------------------------------------------------------
# The transport solver
# ---------------------------------------------------------------------------
def solve_transport(owner, nei, phi_int, gamma_f, bnd_faces, bnd_phi, bnd_value, n_cells):
    """Steady upwind finite-volume solution of div(phi s) = div(Gamma grad s).

    phi_int  : mass flux of every internal face, owner -> neighbour (kg/s)
    gamma_f  : Gamma A / d of every internal face (kg/s)
    bnd_faces: owner cell of every boundary face that carries flow
    bnd_phi  : its mass flux, positive OUT of the room
    bnd_value: the value carried IN where bnd_phi < 0 (ignored for outflow)
    """
    nf = len(nei)
    fpos, fneg = np.maximum(phi_int, 0), np.maximum(-phi_int, 0)
    rows = np.concatenate([owner[:nf], nei, owner[:nf], nei])
    cols = np.concatenate([owner[:nf], nei, nei, owner[:nf]])
    vals = np.concatenate([fpos + gamma_f, fneg + gamma_f, -(fneg + gamma_f), -(fpos + gamma_f)])
    out = np.maximum(bnd_phi, 0)
    inn = np.maximum(-bnd_phi, 0)
    rows = np.concatenate([rows, bnd_faces])
    cols = np.concatenate([cols, bnd_faces])
    vals = np.concatenate([vals, out])
    A = sp.csr_matrix((vals, (rows, cols)), shape=(n_cells, n_cells))
    b = np.zeros(n_cells)
    np.add.at(b, bnd_faces, inn * bnd_value)
    s = spla.spsolve(A.tocsc(), b)
    return s


def tracer_run(name):
    run = Run(RUNS / name)
    info = run.info
    folder = RUNS / name
    pts, faces, owner, nei, patches = read_polymesh(folder / "polyMesh")
    fc, area, cc = geometry(pts, faces, owner, nei)
    n_cells = owner.max() + 1
    if n_cells != run.n:
        raise ValueError(f"{name}: polyMesh has {n_cells} cells, case_info {run.n}")
    nf = len(nei)
    phi_int = np.fromfile(folder / "mean_phi.bin", dtype=np.float32).astype(float)
    nut = np.fromfile(folder / "mean_nut.bin", dtype=np.float32).astype(float)
    if len(phi_int) != nf or len(nut) != n_cells:
        raise ValueError(f"{name}: mean fields do not match the mesh ({len(phi_int)} faces, {len(nut)} cells)")
    # OpenFOAM numbers cells by its own order; the frames (Python order) are the
    # same order (check C7 of Stage 4), so the mean temperature can be used directly
    idx = run.window()
    T_sum = np.zeros(run.n)
    bphi = {p: np.zeros(n) for p, (s0, n) in patches.items()}
    bT = {p: np.zeros(n) for p, (s0, n) in patches.items()}
    for i in idx:
        T, _ = run.cells(i)
        T_sum += T
        pj = run.patches(i)
        for p in patches:
            if pj.get(p, {}).get("phi") is not None:
                bphi[p] += np.array(pj[p]["phi"])
            if pj.get(p, {}).get("T") is not None:
                bT[p] += np.array(pj[p]["T"])
    Tm = T_sum / len(idx)
    bphi = {p: v / len(idx) for p, v in bphi.items()}
    bT = {p: v / len(idx) - KELVIN for p, v in bT.items()}

    # Mixing coefficient on every internal face: rho (nu/Pr + nut/Prt) A / d
    rho = P0 / (R_GAS * (Tm + KELVIN))
    g_cell = MU / PR + rho * nut / PRT
    dist = np.linalg.norm(cc[nei] - cc[owner[:nf]], axis=1)
    gamma_f = 0.5 * (g_cell[owner[:nf]] + g_cell[nei]) * area[:nf] / dist

    # Boundary faces that carry flow: tiles, grilles, rack fronts and backs
    racks = info["racks"]
    flow_patches = list(info["tiles"]) + list(info["vents"]) + [r[k] for r in racks.values() for k in ("front", "back")]
    bf, bp, bv_s, bv_T = [], [], [], []
    for p in flow_patches:
        s0, n = patches[p]
        bf.append(owner[s0:s0 + n])
        bp.append(bphi[p])
        is_back = any(p == r["back"] for r in racks.values())
        bv_s.append(np.full(n, 1.0 if is_back else 0.0))
        # inflowing temperature: the averaged exhaust at a rack back, the supply at the tiles
        bv_T.append(bT[p] if is_back else np.full(n, info["supply_C"]))
    bf, bp = np.concatenate(bf), np.concatenate(bp)
    bv_s, bv_T = np.concatenate(bv_s), np.concatenate(bv_T)

    # Mass conservation of the averaged fluxes
    net = np.zeros(n_cells)
    np.add.at(net, owner[:nf], phi_int)
    np.add.at(net, nei, -phi_int)
    np.add.at(net, bf, bp)
    m_in = float(np.sum(np.maximum(-bp, 0)))
    s = solve_transport(owner, nei, phi_int, gamma_f, bf, bp, bv_s, n_cells)
    theta = solve_transport(owner, nei, phi_int, gamma_f, bf, bp, bv_T, n_cells)

    # ---- Results ---------------------------------------------------------------
    def flux_mean(field, plist):
        num = den = 0.0
        for p in plist:
            s0, n = patches[p]
            ph = bphi[p]
            out = ph > 0
            num += float(np.sum(ph[out] * field[owner[s0:s0 + n]][out]))
            den += float(np.sum(ph[out]))
        return num / den

    bands_s = run.inlet_bands(s)
    bands_theta = run.inlet_bands(theta)
    bands_T = run.inlet_bands(Tm)
    t_sup = info["supply_C"]
    rack_r = {r: flux_mean(s, [pp["front"]]) for r, pp in racks.items()}
    t_out = {r: float(np.sum(bT[pp["back"]] * bphi[pp["back"]]) / np.sum(bphi[pp["back"]])) for r, pp in racks.items()}
    # Temperature-based recirculation estimate of Stage 1 / Stage 4, band by band
    r_T = {r: ((bands_T[r] - t_sup) / (t_out[r] - t_sup)).tolist() for r in racks}
    diff = np.concatenate([bands_theta[r] - bands_T[r] for r in racks])
    res = {
        "name": name,
        "bypass_tracer": 1.0 - flux_mean(s, info["vents"]),
        # mean recirculation over all rack inlets, weighted by each rack's air flow
        "recirc_tracer_mean": float(sum(rack_r[r] * racks[r]["m_kg_s"] for r in racks)
                                    / sum(racks[r]["m_kg_s"] for r in racks)),
        "recirc_tracer_band_mean": float(np.mean(np.concatenate(list(bands_s.values())))),
        "recirc_tracer_max": float(max(v.max() for v in bands_s.values())),
        "recirc_tracer_by_rack": rack_r,
        "recirc_tracer_bands": {r: v.tolist() for r, v in bands_s.items()},
        "recirc_T_bands": r_T,
        # the temperature estimate, rack by rack from the flux-weighted inlet temperature, weighted the same way
        "recirc_T_mean": float(sum((flux_mean(Tm, [racks[r]["front"]]) - t_sup) / (t_out[r] - t_sup) * racks[r]["m_kg_s"]
                                   for r in racks) / sum(racks[r]["m_kg_s"] for r in racks)),
        "closure_rms_K": float(np.sqrt(np.mean(diff ** 2))),
        "closure_max_K": float(np.abs(diff).max()),
        "closure_mean_K": float(diff.mean()),
        "tracer_min": float(s.min()), "tracer_max": float(s.max()),
        # tracer carried out of the room minus tracer carried in, relative to what is carried in
        "tracer_balance": float((np.sum(np.maximum(bp, 0) * s[bf]) - np.sum(np.maximum(-bp, 0) * bv_s))
                                / np.sum(np.maximum(-bp, 0) * bv_s)),
        "mass_imbalance_max_rel": float(np.abs(net).max() / m_in),
        "mass_imbalance_total_rel": float(abs(net.sum()) / m_in),
        "t_out": t_out,
    }
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(OUT / f"{name}_tracer.npz", s=s.astype(np.float32), theta=theta.astype(np.float32))
    (OUT / f"{name}.json").write_text(json.dumps(res, indent=1))
    return res


def main():
    names = sorted(p.name for p in RUNS.glob("s5a_*") if (p / "mean_phi.bin").exists()
                   and (p / "run_stats.txt").exists() and "status : ok" in (p / "run_stats.txt").read_text())
    if not names:
        sys.exit("No finished Stage 5a runs. Run the WSL script first (see the README).")
    print(f"{'run':18s} {'bypass':>7s} {'r mean':>7s} {'r max':>6s} {'r_T mean':>8s} {'closure RMS':>11s} {'mass':>9s}")
    for n in names:
        r = tracer_run(n)
        print(f"{n:18s} {r['bypass_tracer']:7.3f} {r['recirc_tracer_mean']:7.3f} {r['recirc_tracer_max']:6.3f} "
              f"{r['recirc_T_mean']:8.3f} {r['closure_rms_K']:8.2f} K {r['mass_imbalance_total_rel']:9.1e}")
    print(f"Saved results in {OUT}")


if __name__ == "__main__":
    main()
