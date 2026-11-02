"""
s5b_05_compare_machines.py  --  compare the results of the author's laptop
(OpenFOAM v2606, results/) with those of the development machine on which
every case was first run (OpenFOAM v1912, data/dev_machine/reference_results.json).

The same case files were run on both machines, with different OpenFOAM
versions, compilers and numbers of cores, so the two sets of results differ
only through round-off and the chaotic, time-dependent flow. This script
measures by how much: for the Stage 4 3D room, the Stage 4b comparison with
the measurements, and every Stage 5a design case (hottest and mean inlet band,
RMS difference over the 100 inlet bands, RTI, tracer recirculation and bypass).

The room is symmetric (mirror images across the middle of the rows, and
between the two rows), so a flow that breaks that symmetry can settle in
either of its mirror images on different computers. The band differences are
therefore also computed after mirroring, and the smallest is reported, with a
mark when it needed a mirror image.

It writes paper/tables/tab_repro.tex and results/machine_comparison.json.
Run it after s5a_03_analyse_design.py. Run time: about 1 second.
"""

import json
import sys
from pathlib import Path

import numpy as np

PROJECT_DIR = Path(__file__).resolve().parent.parent
REF = json.loads((PROJECT_DIR / "data" / "dev_machine" / "reference_results.json").read_text())
TAB = PROJECT_DIR / "paper" / "tables"
NAMES = {"s5a_base": "baseline ($\\phi=1.1$)", "s5a_phi0.8": "$\\phi=0.8$", "s5a_phi0.9": "$\\phi=0.9$",
         "s5a_phi1.0": "$\\phi=1.0$", "s5a_phi1.3": "$\\phi=1.3$", "s5a_cac": "cold-aisle containment",
         "s5a_hac": "hot-aisle containment", "s5a_cac_phi0.9": "CAC, $\\phi=0.9$", "s5a_hac_phi0.9": "HAC, $\\phi=0.9$",
         "s5a_blank": "missing blanking panels", "s5a_hotrack": "one 15 kW rack (A3)"}


def main():
    f5 = PROJECT_DIR / "results" / "stage5a" / "design_summary.json"
    if not f5.exists():
        sys.exit("Run Stage 5a first (results/stage5a/design_summary.json is missing).")
    lap = json.loads(f5.read_text())["runs"]
    rows, out = [], {"stage5a": {}}
    z = lambda x: 0.0 if abs(x) < 5e-4 else x          # print -0.000 as 0.000
    for n, d in REF["stage5a_runs"].items():
        if n not in lap:
            continue
        L = lap[n]
        racks = list(d["inlet_bands"])
        images = {"same": {k: k for k in racks},                                        # rack -> rack
                  "mirrored along the rows": {f"{w}{i}": f"{w}{6 - i}" for w in "AB" for i in range(1, 6)},
                  "rows swapped": {f"{w}{i}": f"{'B' if w == 'A' else 'A'}{i}" for w in "AB" for i in range(1, 6)},
                  "turned by 180 degrees": {f"{w}{i}": f"{'B' if w == 'A' else 'A'}{6 - i}"
                                            for w in "AB" for i in range(1, 6)}}
        a = np.concatenate([np.array(d["inlet_bands"][r]) for r in racks])
        best = None
        for label, m in images.items():
            b = np.concatenate([np.array(L["inlet_bands"][m[r]]) for r in racks])
            rms = float(np.sqrt(np.mean((a - b) ** 2)))
            # use a mirror image only when it clearly fits better (the same state would give a
            # small difference anyway): RMS above 0.5 K as it is, and three times smaller mirrored
            if best is None or (rms < best[1] / 3 and best[1] > 0.5):
                best = (label, rms, b)
        b = best[2]
        o = {"inlet_max": (d["inlet_max_C"], L["metrics"]["inlet_max_C"]),
             "inlet_mean": (d["inlet_mean_C"], L["metrics"]["inlet_mean_C"]),
             "bands_rms_K": best[1], "bands_max_K": float(np.abs(a - b).max()), "image": best[0],
             "RTI": (d["RTI"], L["metrics"]["RTI"]),
             "r": (d["recirc_tracer_mean"], (L["tracer"] or {}).get("recirc_tracer_mean", float("nan"))),
             "b": (d["bypass_tracer"], (L["tracer"] or {}).get("bypass_tracer", float("nan"))),
             "end_time": (d["end_time"], L["variant"].get("end_time", 500.0))}
        out["stage5a"][n] = o
        rows.append(f"    {NAMES.get(n, n)} & {o['inlet_max'][0]:.2f} & {o['inlet_max'][1]:.2f} & "
                    f"{o['inlet_mean'][0]:.2f} & {o['inlet_mean'][1]:.2f} & {o['bands_rms_K']:.2f}"
                    f"{'$^*$' if o['image'] != 'same' else ''} & "
                    f"{z(o['r'][0]):.3f} & {z(o['r'][1]):.3f} & {z(o['b'][0]):.3f} & {z(o['b'][1]):.3f} \\\\")
    s4 = PROJECT_DIR / "results" / "stage4" / "room_summary.json"
    if s4.exists():
        r4 = json.loads(s4.read_text())["runs"].get("s4_3d_h10cm_realizableKE")
        d4 = REF["stage4_runs"].get("s4_3d_h10cm_realizableKE")
        if r4 and d4:
            out["stage4_3d_inlet_max"] = (d4["inlet_max_C"], r4["metrics"]["inlet_max_C"])
    s4b = PROJECT_DIR / "results" / "stage4b" / "kuzay_summary.json"
    if s4b.exists():
        c = json.loads(s4b.read_text())["comparison"]
        out["stage4b_rmse"] = {n: (v["rmse_K"], c[n]["rmse_K"]) for n, v in REF["stage4b_comparison"].items() if n in c}
    dmax = [abs(o["inlet_max"][1] - o["inlet_max"][0]) for o in out["stage5a"].values()]
    dmean = [abs(o["inlet_mean"][1] - o["inlet_mean"][0]) for o in out["stage5a"].values()]
    dr = [abs(o["r"][1] - o["r"][0]) for o in out["stage5a"].values()]
    out["summary"] = {"inlet_max_K_max": max(dmax), "inlet_mean_K_max": max(dmean), "recirc_max": max(dr),
                      "bands_rms_K_range": [min(o["bands_rms_K"] for o in out["stage5a"].values()),
                                            max(o["bands_rms_K"] for o in out["stage5a"].values())]}
    TAB.mkdir(parents=True, exist_ok=True)
    (TAB / "tab_repro.tex").write_text(
        "\\begin{tabular}{lrrrrrrrrr}\n  \\toprule\n"
        "  & \\multicolumn{2}{c}{max $T_{in}$ ($^\\circ$C)} & \\multicolumn{2}{c}{mean $T_{in}$ ($^\\circ$C)} & "
        "bands & \\multicolumn{2}{c}{$\\bar r$} & \\multicolumn{2}{c}{$b$} \\\\\n"
        "  Case & dev. & laptop & dev. & laptop & RMS (K) & dev. & laptop & dev. & laptop \\\\\n  \\midrule\n"
        + "\n".join(rows) + "\n  \\bottomrule\n\\end{tabular}\n")
    # every pair of numbers in the file is (development machine, this computer); say so in the file itself
    out["pair_order"] = ["development machine", "this computer (results/)"]
    (PROJECT_DIR / "results" / "machine_comparison.json").write_text(json.dumps(out, indent=1))
    s = out["summary"]
    print(f"Stage 5a, development machine vs this computer: hottest band within {s['inlet_max_K_max']:.2f} K, "
          f"mean inlet within {s['inlet_mean_K_max']:.2f} K, bands {s['bands_rms_K_range'][0]:.2f}-"
          f"{s['bands_rms_K_range'][1]:.2f} K RMS, recirculation within {s['recirc_max']:.3f}")
    print(f"Wrote {TAB / 'tab_repro.tex'}")


if __name__ == "__main__":
    main()
