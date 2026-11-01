"""
s4b_05_make_video.py  --  Stage 4b, step 5: supplementary video V4 from our own
runs of the measured data centre, with its caption file.

Run it AFTER s4b_04_analyse_kuzay.py (it reads the saved frames directly).

  V4  The hot aisle of the measured room with its end door open and closed:
      side by side, the vertical section through the middle of rack 3 (the
      rack with the sensors), temperature colours and velocity arrows, one
      frame every 2 s of simulated time over the averaging window.

It uses the 5 cm runs if they have finished and otherwise the 10 cm runs.
The video goes to supplementary/videos/V4_hot_aisle_door_rack3.mp4 with a
caption file V4_hot_aisle_door_rack3.txt stating (1) what we wanted to see,
(2) what we expected and why (written before the runs, see
notes/stage4b_development_runs.md), (3) what we got (numbers computed from
the runs by s4b_04).

Run time: about 1-3 minutes (100 frames).
"""

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_DIR / "src"))
from room_frames import Run                # noqa: E402

RUNS = PROJECT_DIR / "results" / "stage4b" / "runs"
VID = PROJECT_DIR / "supplementary" / "videos"
SUMMARY = PROJECT_DIR / "results" / "stage4b" / "kuzay_summary.json"
GEOM = json.loads((PROJECT_DIR / "config" / "kuzay_room.json").read_text())


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


s4v = load("s4_03", PROJECT_DIR / "scripts" / "s4_03_make_videos.py")      # ffmpeg writer
s4b = load("s4b_04", PROJECT_DIR / "scripts" / "s4b_04_analyse_kuzay.py")   # grid helpers


def main():
    if not SUMMARY.exists():
        sys.exit("Run python scripts/s4b_04_analyse_kuzay.py first.")
    summary = json.loads(SUMMARY.read_text())
    tag = "h5cm" if all((RUNS / f"s4b_{d}_h5cm_realizableKE" / "frames").exists() and
                        f"s4b_{d}_h5cm_realizableKE" in summary["runs"] for d in ("open", "closed")) else "h10cm"
    names = {d: f"s4b_{d}_{tag}_realizableKE" for d in ("open", "closed")}
    if not all(n in summary["runs"] for n in names.values()):
        sys.exit("V4 needs both the door-open and the door-closed run (5 cm or 10 cm).")
    runs = {d: Run(RUNS / n) for d, n in names.items()}
    grids = {d: s4b.grid_index(r) for d, r in runs.items()}
    idx = {d: r.window() for d, r in runs.items()}
    n_frames = min(len(v) for v in idx.values())
    x3 = 0.5 * sum(GEOM["racks_x"]["rack3"])
    VID.mkdir(parents=True, exist_ok=True)
    path = VID / "V4_hot_aisle_door_rack3.mp4"

    fig, axes = plt.subplots(1, 2, figsize=(11.2, 5.4))
    writer = s4v.ffmpeg_writer(10)
    cb = {}
    with writer.saving(fig, str(path), dpi=100):
        for f in range(n_frames):
            for ax, d in zip(axes, ("open", "closed")):
                run, g = runs[d], grids[d]
                i = idx[d][f]
                T, U = run.cells(i)
                xc, yc, zc = g[0], g[1], g[2]
                sp = run.info["mesh"]
                ey, ez = s4b.cell_edges(sp["ys"], sp["ny"]), s4b.cell_edges(sp["zs"], sp["nz"])
                ix3 = int(np.argmin(np.abs(xc - x3)))
                A = s4b.to_array(run, T, g)[ix3]
                Uy = s4b.to_array(run, U[:, 1], g)[ix3]
                Uz = s4b.to_array(run, U[:, 2], g)[ix3]
                ax.clear()
                pc = ax.pcolormesh(ey, ez, A.T, cmap="coolwarm", vmin=20.5, vmax=31.0, shading="flat")
                Y, Z = np.meshgrid(yc, zc, indexing="ij")
                ax.quiver(Y[::2, ::3], Z[::2, ::3], np.nan_to_num(Uy[::2, ::3]), np.nan_to_num(Uz[::2, ::3]),
                          scale=10, width=0.003, color="k", alpha=0.7)
                # the sensors (black ticks on the back of rack 3)
                yb = GEOM["rack_row"]["y_back"] - GEOM["sensors"]["distance_behind_rack_m"]
                zs = [GEOM["rack_row"]["slot1_bottom_z"] + (u - 0.5) * GEOM["rack_row"]["u_height"]
                      for u in GEOM["sensors"]["slots_U"]]
                ax.plot([yb] * len(zs), zs, "k_", ms=6)
                ax.set_aspect("equal")
                ax.set_xlabel("y' (m): wall | hot aisle | rack 3 | cold side")
                ax.set_ylabel("z' (m)")
                ax.set_title(f"door {d}   t = {run.times[i]:5.0f} s", fontsize=10)
            if "cb" not in cb:
                cb["cb"] = fig.colorbar(pc, ax=axes, shrink=0.75, label="temperature (C)")
            fig.suptitle("V4  Section through rack 3 of the measured room: hot-aisle end door open and closed",
                         fontsize=10)
            writer.grab_frame()
    plt.close(fig)

    # ---- Caption ---------------------------------------------------------------------
    comp, diffs = summary["comparison"], summary["differences"]
    ro, rc = summary["runs"][names["open"]], summary["runs"][names["closed"]]
    co, cc = comp[names["open"]], comp[names["closed"]]
    dkey = f"door closed - open ({'5' if tag == 'h5cm' else '10'} cm)"
    dd = diffs.get(dkey, {})
    md = np.array(summary["measured_door_effect_K"])
    meas = json.loads((PROJECT_DIR / "results" / "stage4b" / "measurements.json").read_text())
    title = "V4: The hot aisle of the measured data centre, end door open and closed"
    lines = [title, "=" * len(title), "",
             f"File: {path.name}",
             f"Source: our OpenFOAM runs {names['open']} and {names['closed']} "
             f"({runs['open'].stats.get('openfoam_version', '?')}), {runs['open'].n:,} and "
             f"{runs['closed'].n:,} cells, buoyantPimpleFoam, realizable k-epsilon; a simplified model of the "
             "room of Kuzay et al. (2022), whose measurements are in data/kuzay2022/.",
             f"Frames: simulated time {ro['window'][0]:.0f}-{ro['window'][1]:.0f} s, one every 2 s. Section "
             f"through the middle of rack 3 (x' = {x3:.2f} m); black ticks: the 12 exhaust sensors.", ""]
    sections = [
        ("What we wanted to see",
         "How the exhaust of the loaded servers in rack 3 moves in the narrow hot aisle behind the row, "
         "and whether closing the door at the end of the hot aisle changes the air the sensors see."),
        ("What we expected and why",
         "Written before the runs (notes/stage4b_development_runs.md). Each loaded server blows its own "
         "exhaust out of its own slots, so we expected warm layers behind slots 27-28 and 35-36 (the two "
         "hottest servers of rack 3, about +9 K) rising along the back of the rack by buoyancy and "
         "collecting under the ceiling of the hot aisle. Because the walls are adiabatic and the layout file "
         "lists only 2.0 kW of servers while the cooler removed 4.1-4.5 kW, we expected the whole hot aisle "
         "to be about 2-2.5 K cooler than measured, whatever the flow. Closing the door should keep the "
         "exhaust in the hot aisle a little better and warm the sensors by a few tenths of a kelvin; it "
         "cannot change the return temperature, which is fixed by the energy balance."),
        ("What we got",
         f"Return temperature {ro['T_return_C']:.2f} C (open) and {rc['T_return_C']:.2f} C (closed), against "
         f"{meas['designs']['open']['cooler']['return_C']:.2f} and {meas['designs']['closed']['cooler']['return_C']:.2f} C "
         f"measured: {-co['return_error_K']:.1f}-{-cc['return_error_K']:.1f} K too cold, as expected from the missing heat. At the sensors "
         f"the model is on average {co['bias_K']:+.2f} K (open) and {cc['bias_K']:+.2f} K (closed) off, with "
         f"RMS errors {co['rmse_K']:.2f} and {cc['rmse_K']:.2f} K; measured relative to the return "
         f"temperature the RMS errors are {co['rel_rmse_K']:.2f} and {cc['rel_rmse_K']:.2f} K. The hottest "
         f"model sensor is at {co['model_peak_U']}U (door open) and {cc['model_peak_U']}U (door closed), the hottest "
         f"measured one at {co['measured_peak_U']}U and {cc['measured_peak_U']}U. Behind rack 3 the warm exhaust of the upper servers rises to the top of the "
         f"rack (slots 37-42: {ro['hot_aisle_upper_rack3_C']:.1f} C, door open) but not to the ceiling: above the racks "
         f"the hot aisle holds cooler air ({ro['hot_aisle_above_racks_C']:.1f} C) that comes in over the tops of the racks, "
         "so the expected layer under the ceiling did not form. Closing the door changes the model's sensors by "
         f"{dd.get('mean_K', float('nan')):+.2f} K on average (largest {dd['per_sensor_K'][int(np.argmax(np.abs(dd['per_sensor_K'])))]:+.2f} K); "
         f"measured: {md.mean():+.2f} K on average (largest {md[int(np.argmax(np.abs(md)))]:+.2f} K). "
         + ("Both are smaller than the largest day-to-day spread of the measured averages "
            f"({meas['day_to_day_range_max_C']:.1f} K), so neither shows a door effect that clearly stands out from "
            f"the scatter (only at 20U does the measured change, {md[0]:+.2f} K, exceed that sensor's own "
            f"{meas['day_to_day_range_C']['20']:.1f} K spread)."
            if max(dd.get("max_abs_K", 99), np.abs(md).max()) < meas["day_to_day_range_max_C"] else
            f"The day-to-day spread of the measured averages is up to {meas['day_to_day_range_max_C']:.1f} K.")),
    ]
    for i, (head, text) in enumerate(sections, 1):
        lines += [f"({i}) {head}", text, ""]
    lines += ["Colours: air temperature (blue 20.5 C ... red 31 C). Arrows: air velocity in the section.",
              "Made by scripts/s4b_05_make_video.py from frames saved by wsl/s4_collect_frames.py."]
    path.with_suffix(".txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"  {path.name}: {path.stat().st_size / 1e6:.1f} MB  (+ {path.with_suffix('.txt').name})")


if __name__ == "__main__":
    main()
