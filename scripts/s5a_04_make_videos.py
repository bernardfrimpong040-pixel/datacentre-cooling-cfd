"""
s5a_04_make_videos.py  --  Stage 5a, step 4: supplementary videos V5 and V6 from
our own design-study runs, each with a caption file.

Run it AFTER s5a_03_analyse_design.py (it reads the saved frames directly).

  V5  Containment with 10 % too little cooling air: plan views 1.85 m above
      the floor (near the top of the racks) of the open room, cold-aisle
      containment and hot-aisle containment, side by side (phi = 0.9).
  V6  Missing blanking panels: vertical section through the middle rack of
      both rows, panels in place against panels missing, side by side.

One frame every 2 s of simulated time over each run's averaging window
(250-500 s, or 750-1000 s for the four runs that needed 1000 s to settle),
10 frames per second. The panels are matched frame by frame from the start of
each run's own window, so two panels side by side can show different simulated
times (each panel's title gives its time); this is fine because every run has
settled by then, but the caption file says so. Each video goes to supplementary/videos/ with a caption
file stating (1) what we wanted to see, (2) what we expected and why (written
before the runs, notes/stage5a_development_runs.md), (3) what we got (numbers
from results/stage5a/design_summary.json).

Run time: about 2-4 minutes.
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

RUNS = PROJECT_DIR / "results" / "stage5a" / "runs"
VID = PROJECT_DIR / "supplementary" / "videos"
SUMMARY = PROJECT_DIR / "results" / "stage5a" / "design_summary.json"
LEV = np.linspace(18, 31, 27)


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


s4v = load("s4_03", PROJECT_DIR / "scripts" / "s4_03_make_videos.py")      # the MP4 writer
s5 = load("s5a_03", PROJECT_DIR / "scripts" / "s5a_03_analyse_design.py")  # slices and labels


def video(names, axis, value, path, title):
    runs = {n: Run(RUNS / n) for n in names}
    idx = {n: r.window() for n, r in runs.items()}
    n_frames = min(len(v) for v in idx.values())
    fig, axes = plt.subplots(1, len(names), figsize=(4.2 * len(names) if axis == "z" else 5.6 * len(names),
                                                     5.4 if axis == "z" else 3.8))
    axes = np.atleast_1d(axes)
    writer = s4v.ffmpeg_writer(10)
    cb = {}
    with writer.saving(fig, str(path), dpi=100):
        for f in range(n_frames):
            for ax, n in zip(axes, names):
                run = runs[n]
                i = idx[n][f]
                T, U = run.cells(i)
                (Tg, a, b), c0 = s5.field_slice(run, T, axis, value)
                (Ug, _, _), _ = s5.field_slice(run, U[:, 0], axis, value)
                (Vg, _, _), _ = s5.field_slice(run, U[:, 1 if axis == "z" else 2], axis, value)
                ax.clear()
                cs = ax.contourf(a, b, np.ma.masked_invalid(Tg), levels=LEV, cmap="coolwarm", extend="both")
                k = 3
                ax.quiver(a[1:-1:k], b[1:-1:k], np.nan_to_num(Ug[1:-1:k, 1:-1:k]), np.nan_to_num(Vg[1:-1:k, 1:-1:k]),
                          scale=12, width=0.003, color="k", alpha=0.7)
                ax.set_aspect("equal")
                ax.set_xlabel("x (m)")
                ax.set_ylabel("y (m)" if axis == "z" else "height (m)")
                ax.set_title(f"{s5.plain(n)}   t = {run.times[i]:5.0f} s", fontsize=8)
            if "cb" not in cb:
                cb["cb"] = fig.colorbar(cs, ax=list(axes), shrink=0.75, label="temperature (C)")
            fig.suptitle(title, fontsize=10)
            writer.grab_frame()
    plt.close(fig)
    return runs


def caption(path, title, sections, runs, frames_text=None, made_by="scripts/s5a_04_make_videos.py"):
    """Write the caption file. frames_text (optional, Stage 5b) replaces the line
    about the frames, for videos that are not taken from an averaging window."""
    r0 = next(iter(runs.values()))
    if frames_text is None:
        frames_text = ("Frames: one every 2 s over each run's own averaging window, after the room has settled ("
                       + "; ".join(f"{n}: {r.times[r.window()[0]]:.0f}-{r.times[-1]:.0f} s" for n, r in runs.items())
                       + "). Panels are matched frame by frame from the start of each window, so they can show "
                       "different simulated times; each panel's title gives its time.")
    lines = [title, "=" * len(title), "", f"File: {path.name}",
             "Source: our OpenFOAM runs " + ", ".join(runs) +
             f" ({r0.stats.get('openfoam_version', '?')}), 10 cm cells ("
             + ", ".join(f"{r.n:,}" for r in runs.values()) + " cells), buoyantPimpleFoam, "
             "realizable k-epsilon.", frames_text, ""]
    for i, (head, text) in enumerate(sections, 1):
        lines += [f"({i}) {head}", text, ""]
    lines += [f"Colours: air temperature (blue 18 C supply ... red {LEV[-1]:.0f} C). Arrows: air velocity in the plane shown.",
              f"Made by {made_by} from frames saved by wsl/s4_collect_frames.py."]
    path.with_suffix(".txt").write_text("\n".join(lines) + "\n", encoding="utf-8")


def band(res, rack, z):
    return res["inlet_bands"][rack][min(9, int(z / 0.2))]


def main():
    if not SUMMARY.exists():
        sys.exit("Run python scripts/s5a_03_analyse_design.py first.")
    S = json.loads(SUMMARY.read_text())["runs"]
    VID.mkdir(parents=True, exist_ok=True)
    made = []
    v5 = ["s5a_phi0.9", "s5a_cac_phi0.9", "s5a_hac_phi0.9"]
    if all(n in S for n in v5):
        path = VID / "V5_containment_phi0.9.mp4"
        runs = video(v5, "z", 1.85, path, "V5  Containment with 10 % too little cooling air (plan 1.85 m above the floor)")
        o, c, h = (S[n] for n in v5)
        tr = lambda r, k: r["tracer"][k] if r["tracer"] else float("nan")
        caption(path, "V5: Cold- and hot-aisle containment when the cooling air falls 10 % short", [
            ("What we wanted to see",
             "How the air reaches the rack inlets when the cooling units supply only 90 % of what the racks draw "
             "(phi = 0.9), in the open room and with each kind of containment."),
            ("What we expected and why",
             "Written before the runs. Without containment the racks must make up the missing 10 % with recirculated "
             "exhaust, mostly over the tops and round the ends of the rows. Cold-aisle containment should draw the "
             "shortfall through the 0.1 m gaps at the top of its end doors, so warm room air enters the cold aisle at "
             "its ends near the top. Hot-aisle containment should do worse, because exhaust leaks out of the hot aisle "
             "under the ceiling into the room the racks draw from."),
            ("What we got",
             f"Hottest inlet band: {o['metrics']['inlet_max_C']:.2f} C open, {c['metrics']['inlet_max_C']:.2f} C with "
             f"cold-aisle and {h['metrics']['inlet_max_C']:.2f} C with hot-aisle containment (racks "
             f"{o['metrics']['inlet_max_rack']}, {c['metrics']['inlet_max_rack']}, {h['metrics']['inlet_max_rack']}); "
             f"mean inlet {o['metrics']['inlet_mean_C']:.2f}, {c['metrics']['inlet_mean_C']:.2f} and "
             f"{h['metrics']['inlet_mean_C']:.2f} C. Mean recirculation at the inlets from the tracer: "
             f"{tr(o, 'recirc_tracer_mean'):.3f}, {tr(c, 'recirc_tracer_mean'):.3f} and {tr(h, 'recirc_tracer_mean'):.3f}. "
             f"RCI_HI {o['metrics']['RCI_HI']:.1f}, {c['metrics']['RCI_HI']:.1f} and {h['metrics']['RCI_HI']:.1f} %. "
             # was the expectation (hot-aisle containment clearly worse) borne out? "clearly" = more than 0.5 K
             + ("The expectation that hot-aisle containment would do worse was NOT borne out: the two kinds of "
                f"containment differ by only {abs(h['metrics']['inlet_max_C'] - c['metrics']['inlet_max_C']):.2f} K at "
                "the hottest band. With the racks drawing a fixed airflow, the shortfall is the same 10 % in both and "
                "reaches the inlets as a mixture either way; what differs is the path it takes."
                if h['metrics']['inlet_max_C'] - c['metrics']['inlet_max_C'] < 0.5 else
                "As expected, hot-aisle containment does worse than cold-aisle containment.")
             + " (Hottest band = the hottest of the time-averaged inlet bands.)"),
        ], runs)
        made.append("V5")
    v6 = ["s5a_base", "s5a_blank"]
    if all(n in S for n in v6):
        path = VID / "V6_missing_blanking_panels.mp4"
        runs = video(v6, "y", 3.6, path, "V6  Missing blanking panels (section through the middle rack of both rows)")
        b0, b1 = S["s5a_base"], S["s5a_blank"]
        # the gap (1.3-1.5 m) straddles the inlet bands 1.2-1.4 m and 1.4-1.6 m: the change of
        # each of these two bands, for every rack (20 values)
        gap = [band(b1, r, z) - band(b0, r, z) for r in b0["inlet_bands"] for z in (1.3, 1.5)]
        caption(path, "V6: Missing blanking panels", [
            ("What we wanted to see",
             "Whether exhaust leaks back into the cold aisle through a gap left in every rack (a 0.2 m band at "
             "1.3-1.5 m with no blanking panels; in the model this is one continuous slot along each row, open at "
             "the row ends), and how much it warms the inlets."),
            ("What we expected and why",
             "Written before the runs. The servers push their air into the hot aisle, so its pressure is a little "
             "higher than the cold aisle's; exhaust should flow back through the gaps and warm the inlets of the "
             "band at 1.3-1.5 m by 1-3 K."),
            ("What we got",
             ("The expectation was wrong about the direction. " if sum(g["kg_s"] for g in b1["gap_flow"].values()) > 0
              else "As expected, exhaust flows back through the gaps. ")
             + f"The air goes through the gaps from the cold aisle to the hot aisle "
             f"({sum(g['kg_s'] for g in b1['gap_flow'].values()):+.3f} kg/s in all, at "
             f"{np.mean([g['T_C'] for g in b1['gap_flow'].values()]):.1f} C, i.e. supply air; positive = towards the hot "
             "aisle): with 10 % surplus supply the cold aisle is at a slightly higher pressure than the hot aisle. "
             "That supply air bypasses the servers, so the racks make up for it with exhaust drawn over their tops. "
             f"At the height of the gap (the two inlet bands 1.2-1.6 m of every rack) the inlets change by {min(gap):+.2f} to "
             f"{max(gap):+.2f} K (mean {np.mean(gap):+.2f} K) "
             f"against the baseline; hottest inlet band {b1['metrics']['inlet_max_C']:.2f} C (baseline "
             f"{b0['metrics']['inlet_max_C']:.2f} C); mean recirculation from the tracer "
             f"{(b1['tracer'] or {}).get('recirc_tracer_mean', float('nan')):.3f} (baseline "
             f"{(b0['tracer'] or {}).get('recirc_tracer_mean', float('nan')):.3f}). Note: the racks in this model move a "
             "fixed airflow with no fan pressure rise, so the push of real server fans that drives exhaust back "
             "through empty slots is not represented."),
        ], runs)
        made.append("V6")
    for p in sorted(VID.glob("V[56]*.mp4")):
        print(f"  {p.name}: {p.stat().st_size / 1e6:.1f} MB  (+ {p.with_suffix('.txt').name})")
    print(f"Made {', '.join(made) or 'no'} videos in {VID}")


if __name__ == "__main__":
    main()
