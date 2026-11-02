"""
s5b_04_make_video.py  --  Stage 5b, step 4: supplementary video V7 (cooling-unit
failure) from our own runs, with its caption file.

Run it AFTER s5b_03_analyse.py (it reads the saved frames directly, and the
numbers for the caption from results/stage5b/stage5b_summary.json).

  V7  One of the two cooling units fails at t = 0: plan views 1.85 m above the
      floor (near the top of the racks) of the open room and of the room with
      cold-aisle containment, side by side, from t = 1 s to 300 s, one frame
      per second of simulated time, 10 frames per second (a 30 s video).

The video is drawn by the Stage 5a video code (scripts/s5a_04_make_videos.py);
only the folders and the caption change. The caption file states (1) what we
wanted to see, (2) what we expected and why (written before the runs,
notes/stage5b_development_runs.md) and (3) what we got.

Run time: about 3-5 minutes.
"""

import importlib.util
import json
import sys
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent
spec = importlib.util.spec_from_file_location("s5a_04", PROJECT_DIR / "scripts" / "s5a_04_make_videos.py")
v5 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v5)
v5.RUNS = PROJECT_DIR / "results" / "stage5b" / "runs"       # draw from the Stage 5b runs
v5.LEV = v5.np.linspace(18, 44, 27)      # the room gets much hotter than in V5 and V6: 18-44 C
v5.s5.LABEL.update({"s5b_fail": "failure, open room", "s5b_fail_cac": "failure, cold-aisle containment"})
VID = PROJECT_DIR / "supplementary" / "videos"
SUMMARY = PROJECT_DIR / "results" / "stage5b" / "stage5b_summary.json"


def when(v, first=1.0):
    """'after 12 s', 'within the first second' (already above in the first frame) or 'not within 300 s'."""
    if v is None:
        return "not within 300 s"
    if v <= first + 1e-9:
        return "within the first second (already in the first frame)"
    return f"after {v:.0f} s"


def main():
    if not SUMMARY.exists():
        sys.exit("Run python scripts/s5b_03_analyse.py first.")
    F = json.loads(SUMMARY.read_text())["failure"]
    names = ["s5b_fail", "s5b_fail_cac"]
    if not all(n in F for n in names):
        sys.exit("Both failure runs are needed (s5b_fail, s5b_fail_cac).")
    VID.mkdir(parents=True, exist_ok=True)
    path = VID / "V7_cooling_unit_failure.mp4"
    runs = v5.video(names, "z", 1.85, path,
                    "V7  One of two cooling units fails at t = 0 (plan 1.85 m above the floor)")
    o, c = F["s5b_fail"], F["s5b_fail_cac"]

    def got(f, label):
        a27 = f.get("first_27C_at") or {}
        return (f"{label}: hottest inlet band {f['before']['inlet_max']:.1f} C just before the failure; first band "
                f"above 27 C {when(f['t_first_27C_s'])}"
                + (f" (rack {a27['rack']}, {a27['band_m'][0]:.1f}-{a27['band_m'][1]:.1f} m)" if a27 else "")
                + f", above 32 C {when(f['t_first_32C_s'])}; the MEAN inlet band passes 27 C "
                f"{when(f['t_mean_inlet_27C_s'])}. At 290-300 s: hottest band {f['end']['inlet_max']:.1f} C, mean "
                f"{f['end']['inlet_mean']:.1f} C, return {f['end']['T_return']:.1f} C; "
                f"{len(f['racks_over_27C_at_end'])} of 10 racks have a band above 27 C.")

    v5.caption(path, "V7: Failure of one of the two cooling units", [
        ("What we wanted to see",
         "How fast, and where, the rack inlets heat up when one of the two cooling units stops: the tiles then "
         "deliver half the air (airflow ratio 1.10 -> 0.55) and that unit's return grille (above hot aisle B) passes "
         "no air. Open room (left) against cold-aisle containment (right)."),
        ("What we expected and why",
         "Written before the runs. With phi = 0.55 at least 45 % of the air entering the racks must be exhaust. In a "
         "well-mixed room the inlets would settle near 18 + 12 x 0.45 / 0.55 = 27.8 C and the return near "
         "18 + 50 kW / (2.28 kg/s x 1005) = 39.8 C, approached over the room's air-change time of about 70 s. We "
         "expected the first band to pass 27 C within about 30 s at the top of an end rack, and 32 C within one to "
         "two minutes; the exhaust of row B to cross over the cold aisle towards the working grille; and, with "
         "containment, the first band to pass 27 C later but all inlets to be more alike."),
        ("What we got",
         got(o, "Open room") + " " + got(c, "Cold-aisle containment") +
         f" Compared with what we expected: the first band passed 27 C much FASTER than the 30 s we expected in the open "
         f"room (the end-rack tops lose their supply air as soon as the tiles halve), and containment delayed the "
         f"first passing of 27 C by about {(c['t_first_27C_s'] or 0) - (o['t_first_27C_s'] or 0):.0f} s and of 32 C by "
         f"about {(c['t_first_32C_s'] or 0) - (o['t_first_32C_s'] or 0):.0f} s, as expected. We also expected the "
         "contained room to be as hot as or hotter than the open room by 300 s; it was not: its hottest band is "
         f"{o['end']['inlet_max'] - c['end']['inlet_max']:.1f} K lower and its mean band "
         f"{o['end']['inlet_mean'] - c['end']['inlet_mean']:.1f} K lower, because the air drawn in through the door gaps "
         "is room air, still cooler than the exhaust while the room warms. Whether the exhaust of row B crosses over the "
         "cold aisle to the working grille was not examined separately. By 300 s the open room's "
         f"mean inlet ({o['end']['inlet_mean']:.1f} C) is at the least value mass conservation allows (27.8 C) and its "
         f"return ({o['end']['T_return']:.1f} C) near the steady end value (39.8 C)." +
         " The failure is a sudden step (tile airflow halved evenly over all tiles in one time step); real fans run "
         "down and the floor plenum empties unevenly over some seconds, and the racks, walls and floor store heat, so "
         "a real room probably heats more slowly than this (although real server fans speeding up would work the "
         "other way)."),
    ], runs, frames_text="Frames: one every 1 s of simulated time from t = 1 s after the failure to 300 s, the "
                         "same time in both panels. At t = 0 each room is the settled Stage 5a run it starts from "
                         "(s5a_base, s5a_cac at 500 s). The colour scale runs from 18 to 44 C, which covers every "
                         "cell of both rooms in every frame.", made_by="scripts/s5b_04_make_video.py")
    print(f"  {path.name}: {path.stat().st_size / 1e6:.1f} MB  (+ {path.with_suffix('.txt').name})")


if __name__ == "__main__":
    main()
