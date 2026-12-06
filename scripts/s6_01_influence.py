"""
s6_01_influence.py  --  Stage 6, step 1: for every steady design case, how much
of each rack's exhaust reaches every rack inlet (the "influence matrices" the
fast model of Stage 6 is built from).

The Stage 5a tracer (scripts/s5a_02_tracer.py) labels ALL exhaust with s = 1.
Here each rack j gets its own tracer s_j: 1 in the air leaving rack j's back,
0 in the air leaving the tiles and every other rack. Each s_j obeys the same
steady transport equation on the case's time-averaged flow (same matrix, same
mixing), only the inflow value differs. Because the equation is linear,

    s = s_1 + s_2 + ... + s_10            (the Stage 5a tracer)

and, for ANY exhaust temperatures, the temperature carried by that flow is

    T = T_sup + sum_j s_j (T_out,j - T_sup).

So three small tables describe the whole room for that flow:
    C[b, j]  value of s_j in inlet band b (100 bands: 10 racks x 10 heights)
    F[i, j]  value of s_j in the air entering rack i (flux-weighted over its front)
    v[j]     value of s_j in the air leaving through the return grilles
(scripts/s6_02_surrogate.py turns them into the fast model.)

The matrix of the transport equation is the same for all ten tracers, so it is
factorised once (scipy splu) and the ten solutions are cheap.

Run it AFTER Stage 5a (and 5b, if run): it reads results/stage5a/runs and
results/stage5b/runs. Output: results/stage6/influence/<case>.npz and .json.
Run time: about 2-3 minutes per case (reading the frames, one factorisation).
To redo only some cases, give part of their name, e.g.  python scripts/s6_01_influence.py sst_phi0.9
"""

import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

PROJECT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_DIR / "src"))
from room_frames import Run  # noqa: E402

spec = importlib.util.spec_from_file_location("s5a_02", PROJECT_DIR / "scripts" / "s5a_02_tracer.py")
tr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tr)          # read_polymesh, geometry and the constants of the tracer

OUT = PROJECT_DIR / "results" / "stage6" / "influence"
STAGES = {"stage5a": ["s5a_base", "s5a_phi0.8", "s5a_phi0.9", "s5a_phi1.0", "s5a_phi1.3", "s5a_cac", "s5a_hac",
                      "s5a_cac_phi0.9", "s5a_hac_phi0.9", "s5a_blank", "s5a_hotrack"],
          "stage5b": ["s5b_jet50", "s5b_jet33", "s5b_tiles_mid", "s5b_tiles_hot", "s5b_sst_base",
                      "s5b_sst_phi0.9", "s5b_sst_cac_phi0.9"]}


def averaged_boundary(run, patches):
    """Window averages of the boundary mass fluxes and temperatures, and of the cell temperature
    (the same averaging as scripts/s5a_02_tracer.py)."""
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
    n = len(idx)
    return T_sum / n, {p: v / n for p, v in bphi.items()}, {p: v / n - tr.KELVIN for p, v in bT.items()}


def influence(folder):
    run = Run(folder)
    info = run.info
    pts, faces, owner, nei, patches = tr.read_polymesh(folder / "polyMesh")
    fc, area, cc = tr.geometry(pts, faces, owner, nei)
    n_cells = owner.max() + 1
    nf = len(nei)
    phi_int = np.fromfile(folder / "mean_phi.bin", dtype=np.float32).astype(float)
    nut = np.fromfile(folder / "mean_nut.bin", dtype=np.float32).astype(float)
    Tm, bphi, bT = averaged_boundary(run, patches)

    # Mixing coefficient on every internal face (as in the Stage 5a tracer)
    rho = tr.P0 / (tr.R_GAS * (Tm + tr.KELVIN))
    g_cell = tr.MU / tr.PR + rho * nut / tr.PRT
    dist = np.linalg.norm(cc[nei] - cc[owner[:nf]], axis=1)
    gamma_f = 0.5 * (g_cell[owner[:nf]] + g_cell[nei]) * area[:nf] / dist

    racks = info["racks"]
    names = list(racks)
    flow_patches = list(info["tiles"]) + list(info["vents"]) + [racks[r][k] for r in names for k in ("front", "back")]
    bf, bp, which = [], [], []
    for p in flow_patches:
        s0, n = patches[p]
        bf.append(owner[s0:s0 + n])
        bp.append(bphi[p])
        j = next((k for k, r in enumerate(names) if racks[r]["back"] == p), -1)
        which.append(np.full(n, j))                       # which rack's back this face is (-1: none)
    bf, bp, which = np.concatenate(bf), np.concatenate(bp), np.concatenate(which)

    # The matrix of Eq. (tracerfv): the same assembly as solve_transport in s5a_02_tracer.py
    fpos, fneg = np.maximum(phi_int, 0), np.maximum(-phi_int, 0)
    rows = np.concatenate([owner[:nf], nei, owner[:nf], nei, bf])
    cols = np.concatenate([owner[:nf], nei, nei, owner[:nf], bf])
    vals = np.concatenate([fpos + gamma_f, fneg + gamma_f, -(fneg + gamma_f), -(fpos + gamma_f), np.maximum(bp, 0)])
    A = sp.csc_matrix((vals, (rows, cols)), shape=(n_cells, n_cells))
    lu = spla.splu(A)
    inn = np.maximum(-bp, 0)

    S = np.zeros((n_cells, len(names)))
    for j in range(len(names)):
        b = np.zeros(n_cells)
        np.add.at(b, bf, inn * (which == j))              # tracer j comes in only at rack j's back
        S[:, j] = lu.solve(b)

    def flux_mean(field, plist):
        num = den = 0.0
        for p in plist:
            s0, n = patches[p]
            ph = bphi[p]
            out = ph > 0
            num += float(np.sum(ph[out] * field[owner[s0:s0 + n]][out]))
            den += float(np.sum(ph[out]))
        return num / den

    C = np.zeros((len(names), 10, len(names)))           # [rack i, band, source rack j]
    F = np.zeros((len(names), len(names)))
    v = np.zeros(len(names))
    for j in range(len(names)):
        bands = run.inlet_bands(S[:, j])
        for i, r in enumerate(names):
            C[i, :, j] = bands[r]
            F[i, j] = flux_mean(S[:, j], [racks[r]["front"]])
        v[j] = flux_mean(S[:, j], info["vents"])
    # What the CFD gave: exhaust temperatures, rack rises and the time-averaged inlet bands
    m = np.array([float(np.sum(bphi[racks[r]["back"]]) * -1) for r in names])       # kg/s into the room
    T_out = np.array([float(np.sum(bT[racks[r]["back"]] * bphi[racks[r]["back"]]) / np.sum(bphi[racks[r]["back"]]))
                      for r in names])
    T_in = np.array([flux_mean(Tm, [racks[r]["front"]]) for r in names])
    bands_cfd = run.inlet_bands(Tm)
    m_tiles = float(-sum(np.sum(bphi[p]) for p in info["tiles"]))
    return {"names": names, "C": C, "F": F, "v": v, "S_sum": S.sum(axis=1), "m_rack": m, "m_tiles": m_tiles,
            "T_out": T_out, "T_in": T_in, "rise": T_out - T_in, "supply_C": info["supply_C"],
            "bands_cfd": np.array([bands_cfd[r] for r in names]), "phi": info["phi"],
            "variant": info["variant"], "q_total_W": info["q_total_W"],
            "power_W": np.array([racks[r]["power_W"] for r in names])}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    done = 0
    only = sys.argv[1] if len(sys.argv) > 1 else None   # optional: redo only the cases whose name contains this
    for stage, cases in STAGES.items():
        for n in cases:
            if only and only not in n:
                continue
            folder = PROJECT_DIR / "results" / stage / "runs" / n
            if not (folder / "mean_phi.bin").exists():
                continue
            t0 = time.time()
            r = influence(folder)
            # The sum of the ten tracers must be the Stage 5a tracer of the same case (check C1)
            tr_file = PROJECT_DIR / "results" / stage / "tracer" / f"{n}_tracer.npz"
            diff = None
            if tr_file.exists():
                s_all = np.load(tr_file)["s"].astype(float)
                diff = float(np.abs(r["S_sum"] - s_all).max())
            np.savez_compressed(OUT / f"{n}.npz", C=r["C"], F=r["F"], v=r["v"], m_rack=r["m_rack"],
                                T_out=r["T_out"], T_in=r["T_in"], rise=r["rise"], bands_cfd=r["bands_cfd"],
                                power_W=r["power_W"])
            meta = {"name": n, "stage": stage, "racks": r["names"], "phi": r["phi"], "variant": r["variant"],
                    "supply_C": r["supply_C"], "m_tiles_kg_s": r["m_tiles"], "q_total_W": r["q_total_W"],
                    "sum_of_tracers_vs_stage5_tracer_max": diff,
                    "tracer_min": float(r["C"].min()), "tracer_max": float(r["C"].max()),
                    "seconds": round(time.time() - t0, 1)}
            (OUT / f"{n}.json").write_text(json.dumps(meta, indent=1))
            done += 1
            print(f"{n:20s} recirculation into each rack (row sums of F): "
                  f"{np.round(r['F'].sum(axis=1), 3).tolist()}  "
                  f"sum-of-tracers check {diff if diff is None else f'{diff:.1e}'}  ({meta['seconds']} s)")
    if not done:
        sys.exit("No finished Stage 5 runs found. Run Stage 5a (and 5b) first.")
    print(f"Saved {done} cases in {OUT}")


if __name__ == "__main__":
    main()
