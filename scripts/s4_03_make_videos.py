"""
s4_03_make_videos.py  --  Stage 4, step 3: make the supplementary videos from
our own OpenFOAM runs, each with a caption file.

Run it AFTER s4_02_analyse_room.py (it reads the saved frames directly).

  V1  Cold air leaving the tiles (2D baseline, 2.5 cm): temperature colours
      and velocity arrows, one frame every 0.5 s of simulated time.
  V2  Hot air over the rack tops and round the row ends, seen in a vertical
      cross-section through the END rack of the 3D room (one frame every 2 s).
  V3  Recirculation round the row ends (3D room, plan view 1.85 m above the
      floor, near the top of the racks).

Every video goes to supplementary/videos/ as an MP4 (H.264, plays in any
browser or media player) together with a caption file V<n>_*.txt stating
(1) what we wanted to see, (2) what we expected and why, (3) what we got;
the numbers in (3) are computed from the same frames.

The MP4 encoder comes from the Python package imageio-ffmpeg (installed by
requirements.txt), so nothing else needs installing on Windows.
Run time: about 3-6 minutes (it draws about 750 frames).
"""

import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter

PROJECT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_DIR / "src"))
from room_frames import Run                # noqa: E402

RUNS = PROJECT_DIR / "results" / "stage4" / "runs"
VID = PROJECT_DIR / "supplementary" / "videos"
SUMMARY = PROJECT_DIR / "results" / "stage4" / "room_summary.json"
TLEV = np.linspace(18, 31, 27)


def ffmpeg_writer(fps):
    import imageio_ffmpeg
    matplotlib.rcParams["animation.ffmpeg_path"] = imageio_ffmpeg.get_ffmpeg_exe()
    # H.264 in a widely playable pixel format; "veryfast" keeps encoding quick
    return FFMpegWriter(fps=fps, codec="libx264",
                        extra_args=["-pix_fmt", "yuv420p", "-preset", "veryfast", "-crf", "23"])


def grid2d(run, values, axis_a, axis_b, size_a, size_b, sel=None):
    """Put cell values of a 2D slice onto a regular grid (NaN where racks are)."""
    h = run.info["h"]
    sel = np.ones(run.n, bool) if sel is None else sel
    na, nb = int(round(size_a / h)), int(round(size_b / h))
    a = np.floor(run.xyz[sel, axis_a] / h).astype(int)
    b = np.floor(run.xyz[sel, axis_b] / h).astype(int)
    g = np.full((nb, na), np.nan)
    g[b, a] = values[sel] if values.shape[0] == run.n else values
    # Repeat the outermost cells onto the walls, so the picture reaches the walls
    # instead of stopping half a cell short (a white strip along the edges)
    g = np.pad(g, 1, mode="edge")
    ca = np.concatenate([[0.0], (np.arange(na) + 0.5) * h, [size_a]])
    cb = np.concatenate([[0.0], (np.arange(nb) + 0.5) * h, [size_b]])
    return g, ca, cb


def draw_racks(ax):
    for x0, lab in ((1.2, "A"), (3.6, "B")):
        ax.add_patch(plt.Rectangle((x0, 0), 1.2, 2.0, facecolor="0.55", edgecolor="k", zorder=3))
        ax.text(x0 + 0.6, 1.0, f"rack {lab}", ha="center", va="center", color="w", fontsize=8, zorder=4)


def make_video(path, frames, draw, fps, size=(9.6, 5.4)):
    fig, ax = plt.subplots(figsize=size)
    writer = ffmpeg_writer(fps)
    with writer.saving(fig, str(path), dpi=100):
        for i in frames:
            ax.clear()
            draw(ax, i)
            writer.grab_frame()
    plt.close(fig)


# ---------------------------------------------------------------------------
def video_1(summary):
    name = "s4_2d_h2.5cm_realizableKE"
    run = Run(RUNS / name)
    idx = run.window()
    step = max(1, len(idx) // 600)              # every frame up to 600 (here 501: 25 s at 20 fps)
    idx = idx[::step]
    cbar = {}

    def draw(ax, i):
        T, U = run.cells(i)
        Tg, xc, yc = grid2d(run, T, 0, 1, 6.0, 3.0)
        Ug, _, _ = grid2d(run, U[:, 0], 0, 1, 6.0, 3.0)
        Vg, _, _ = grid2d(run, U[:, 1], 0, 1, 6.0, 3.0)
        cs = ax.contourf(xc, yc, np.ma.masked_invalid(Tg), levels=TLEV, cmap="coolwarm", extend="both")
        k = 6
        ax.quiver(xc[::k], yc[::k], np.nan_to_num(Ug[::k, ::k]), np.nan_to_num(Vg[::k, ::k]),
                  scale=12, width=0.0022, color="k", alpha=0.7)
        draw_racks(ax)
        ax.plot([2.4, 3.6], [0, 0], color="#1f77b4", lw=6, solid_capstyle="butt", zorder=4)
        ax.text(3.0, 0.06, "perforated tiles (18 C)", ha="center", fontsize=7, color="#1f77b4", zorder=5)
        ax.set_xlim(0, 6)
        ax.set_ylim(0, 3)
        ax.set_aspect("equal")
        ax.set_xlabel("x (m)")
        ax.set_ylabel("height (m)")
        ax.set_title(f"V1  Cold air leaving the tiles (2D baseline)    t = {run.times[i]:6.1f} s", fontsize=10)
        if "cb" not in cbar:
            cbar["cb"] = ax.figure.colorbar(cs, ax=ax, label="temperature (C)", shrink=0.8)

    path = VID / "V1_cold_air_tiles_2D.mp4"
    make_video(path, idx, draw, fps=20)
    m = summary["runs"][name]["metrics"]
    s = summary["runs"][name]
    write_caption(path, "V1: Cold air leaving the tiles (2D cross-section of the baseline room)", [
        ("What we wanted to see",
         "How the cold supply air leaves the perforated tiles, fills the cold aisle and is drawn into the "
         "fronts of the two racks, and where the 10 % of air the servers do not need goes."),
        ("What we expected and why",
         "The tiles supply 1.10 times the air the racks draw (paper, Section 3). In a 2D section the rows are "
         "infinitely long, so air can only leave the cold aisle through the rack fronts or over the rack "
         "tops. We therefore expected the cold aisle to fill completely with supply air, the surplus to "
         "spill over both rack tops into the hot aisles (bypass of about 1 - 1/1.10 = 9 %), and no hot air "
         "to reach the rack fronts."),
        ("What we got",
         f"Time-averaged over {s['window'][0]:.0f}-{s['window'][1]:.0f} s of simulated time: the highest "
         f"rack inlet temperature is {m['inlet_max_C']:.2f} C (supply 18 C), so RCI_HI = {m['RCI_HI']:.1f} % "
         f"and no inlet exceeds 27 C. The return air is at {m['T_return_C']:.2f} C, giving RTI = "
         f"{m['RTI']:.1f} % and an estimated bypass of {100 * m['bypass']:.1f} %. The video shows the "
         "surplus cold air leaving over the rack tops, as expected; the hot exhaust rises in the hot aisles "
         "to the return grilles and does not return to the cold aisle. The 2D section therefore cannot show "
         "recirculation in this room: that needs the row ends of the 3D model (V2, V3). Note: the unsteady "
         "mixing of warm air above the racks seen here is a feature of this 2.5 cm mesh; on the 1.25 cm mesh, "
         "and with the other turbulence models, the air above the racks is calm (paper, Section 8.4). The rack "
         "inlets are at supply temperature in both states."),
    ], name, run)


def video_3d(summary, which):
    name = "s4_3d_h10cm_realizableKE"
    run = Run(RUNS / name)
    idx = run.window()
    h = run.info["h"]
    x, y, z = run.xyz.T
    ys = run.info["mesh"]["ys"]
    if which == 2:
        y0 = 0.5 * (ys[1] + ys[2])                        # through the end rack (rack 1)
        yv = np.unique(np.round(y, 9))
        sel = np.isclose(y, yv[np.argmin(np.abs(yv - y0))])
        axes, size, title = (0, 2), (6.0, 3.0), "V2  Hot air over the end racks (3D, cross-section through rack 1)"
    else:
        zv = np.unique(np.round(z, 9))
        z0 = zv[np.argmin(np.abs(zv - 1.85))]
        sel = np.isclose(z, z0)
        axes, size, title = (0, 1), (6.0, 7.2), f"V3  Row-end recirculation (3D, plan view at {z0:.2f} m)"
    cbar = {}

    def draw(ax, i):
        T, U = run.cells(i)
        Tg, ac, bc = grid2d(run, T, *axes, *size, sel=sel)
        Ua, _, _ = grid2d(run, U[:, axes[0]], *axes, *size, sel=sel)
        Ub, _, _ = grid2d(run, U[:, axes[1]], *axes, *size, sel=sel)
        cs = ax.contourf(ac, bc, np.ma.masked_invalid(Tg), levels=TLEV, cmap="coolwarm", extend="both")
        k = 2
        ax.quiver(ac[::k], bc[::k], np.nan_to_num(Ua[::k, ::k]), np.nan_to_num(Ub[::k, ::k]),
                  scale=12, width=0.0025, color="k", alpha=0.7)
        if which == 2:
            draw_racks(ax)
        else:
            for x0, row in ((1.2, "A"), (3.6, "B")):
                ax.add_patch(plt.Rectangle((x0, ys[1]), 1.2, ys[6] - ys[1], facecolor="0.55", edgecolor="k", zorder=3))
                for r in range(1, 6):
                    ax.text(x0 + 0.6, 0.5 * (ys[r] + ys[r + 1]), f"{row}{r}", ha="center", va="center",
                            color="w", fontsize=7, zorder=4)
        ax.set_aspect("equal")
        ax.set_xlabel("x (m)")
        ax.set_ylabel("height (m)" if which == 2 else "y (m), along the rows")
        ax.set_title(f"{title}    t = {run.times[i]:6.1f} s", fontsize=9)
        if "cb" not in cbar:
            cbar["cb"] = ax.figure.colorbar(cs, ax=ax, label="temperature (C)", shrink=0.8)

    tag = "V2_hot_air_over_end_racks_3D" if which == 2 else "V3_row_end_recirculation_3D"
    path = VID / f"{tag}.mp4"
    make_video(path, idx, draw, fps=10, size=(9.6, 5.4) if which == 2 else (7.6, 7.6))
    s = summary["runs"][name]
    m = s["metrics"]
    b = {r: np.array(v) for r, v in s["inlet_bands"].items()}
    ends = [r for r in b if r[1] in "15"]
    mids = [r for r in b if r[1] in "234"]
    end_top = np.mean([b[r][-1] for r in ends])
    mid_top = np.mean([b[r][-1] for r in mids])
    # Middle heights (bands 2-7, 0.2-1.4 m), where only the row ends see warm air
    end_mid = np.mean([b[r][1:7].mean() for r in ends])
    mid_mid = np.mean([b[r][1:7].mean() for r in mids])
    centre_top = np.mean([b[r][-1] for r in b if r[1] == "3"])
    side_top = np.mean([b[r][-1] for r in b if r[1] in "24"])
    hottest = max(b, key=lambda r: b[r].max())
    if which == 2:
        sections = [
            ("What we wanted to see",
             "Whether hot exhaust air finds its way back to the server inlets over the top of the racks, "
             "watched in a vertical cross-section through the end rack of a row, where the 3D model lets air "
             "move along the rows as well as across them."),
            ("What we expected and why",
             "In the 2D section (V1) the surplus cold air spills over the rack tops and keeps hot air out of "
             "the cold aisle. At the row ends the cold aisle is open: cold air can leak out sideways and the "
             "hot air above the hot aisles can be drawn round and over the end racks by the suction of the "
             "rack fronts, so we expected the top server inlets of the END racks to be warmer than those in "
             "the middle of the row, and warmer than in 2D."),
            ("What we got",
             f"Time-averaged over {s['window'][0]:.0f}-{s['window'][1]:.0f} s: warm air does reach the inlets, "
             f"but only by a few kelvin. At the top of the racks (1.8-2.0 m) the end racks average "
             f"{end_top:.2f} C, but the centre rack (3) is just as warm ({centre_top:.2f} C) and only racks 2 "
             f"and 4 are cooler ({side_top:.2f} C): warm air from above the cold aisle comes down into the top "
             f"inlets in the middle and at the ends of the row. The clearer row-end effect is lower down: "
             f"between 0.2 and 1.4 m the end racks take in air at {end_mid:.2f} C, the middle racks at "
             f"{mid_mid:.2f} C (pure supply air), because room air leaks in sideways at the open aisle ends. "
             f"The hottest inlet is on rack {hottest} at {b[hottest].max():.2f} C, far below the ASHRAE limit of "
             f"27 C (RCI_HI = {m['RCI_HI']:.1f} %): at this 10 % surplus of supply air the baseline room is "
             "safe; the design study (Stage 5) tests these two paths under harsher conditions."),
        ]
    else:
        sections = [
            ("What we wanted to see",
             "The path of the air round the ends of the rack rows, seen from above near the top of the racks "
             "(the height at which V2 shows the inlets are most at risk)."),
            ("What we expected and why",
             "A 2D section assumes infinitely long rows; real rows end. At each row end the cold aisle opens "
             "into the room, so we expected cold air to escape sideways from the cold aisle and warm room air "
             "to be drawn round the row ends into the end-rack fronts, making the end racks the hottest - the "
             "classic 'end-of-row' hot spot that 2D models cannot show."),
            ("What we got",
             f"Time-averaged over {s['window'][0]:.0f}-{s['window'][1]:.0f} s: the video shows four large "
             "slow eddies in the open space beyond the row ends and warm air moving along the room towards the "
             "aisle ends. As expected, the end racks (1 and 5 of each row) take in warmer air than the middle "
             f"racks between 0.2 and 1.4 m ({end_mid:.2f} C against {mid_mid:.2f} C). Less expected, at the "
             f"top of the racks the centre rack is as warm as the end racks ({centre_top:.2f} C against "
             f"{end_top:.2f} C; racks 2 and 4: {side_top:.2f} C), because warm air also sinks into the top of "
             "the cold aisle in the middle of the row. The hottest inlet is on "
             f"rack {hottest} ({b[hottest].max():.2f} C). Return temperature {m['T_return_C']:.2f} C, "
             f"RTI = {m['RTI']:.1f} %, SHI = {m['SHI']:.3f}."),
        ]
    write_caption(path, ("V2: Hot air over the end racks (3D)" if which == 2 else
                         "V3: Recirculation round the row ends (3D, plan view)"), sections, name, run)


def write_caption(mp4, title, sections, case, run):
    lines = [title, "=" * len(title), "",
             f"File: {mp4.name}",
             f"Source: our OpenFOAM run {case} ({run.stats.get('openfoam_version', '?')}), "
             f"{run.n:,} cells, transient solver buoyantPimpleFoam, realizable k-epsilon model.",
             f"Frames: simulated time {run.times[run.window()[0]]:.0f}-{run.times[-1]:.0f} s, "
             "after the room has settled (paper, Section 8).", ""]
    for i, (head, text) in enumerate(sections, 1):
        lines += [f"({i}) {head}", text, ""]
    lines += ["Colours: air temperature (blue 18 C supply ... red 31 C exhaust). Arrows: air velocity.",
              "Made by scripts/s4_03_make_videos.py from frames saved by wsl/s4_collect_frames.py."]
    mp4.with_suffix(".txt").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    VID.mkdir(parents=True, exist_ok=True)
    if not SUMMARY.exists():
        sys.exit("Run python scripts/s4_02_analyse_room.py first.")
    summary = json.loads(SUMMARY.read_text())
    done = []
    if (RUNS / "s4_2d_h2.5cm_realizableKE" / "frames").exists():
        video_1(summary)
        done.append("V1")
    if (RUNS / "s4_3d_h10cm_realizableKE" / "frames").exists():
        video_3d(summary, 2)
        video_3d(summary, 3)
        done += ["V2", "V3"]
    for p in sorted(VID.glob("V*.mp4")):
        print(f"  {p.name}: {p.stat().st_size / 1e6:.1f} MB  (+ {p.with_suffix('.txt').name})")
    print(f"Made {', '.join(done) or 'no'} videos in {VID}")


if __name__ == "__main__":
    main()
