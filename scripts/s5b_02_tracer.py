"""
s5b_02_tracer.py  --  Stage 5b, step 2: the exhaust tracer of Stage 5a
(scripts/s5a_02_tracer.py) for the steady Stage 5b room cases: the tile
layouts and jets and the three SST repeats.

It runs exactly the Stage 5a code; only the folders change (the runs are read
from results/stage5b/runs, the results go to results/stage5b/tracer). The
failure cases (no average: they change all the time) and the measured room
(no tracer needed) are left out.

Run it AFTER wsl/s5b_run_cases.sh. Run time: about 1-2 minutes per case
(about 10-15 minutes in all).
"""

import importlib.util
import sys
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent
spec = importlib.util.spec_from_file_location("s5a_02", PROJECT_DIR / "scripts" / "s5a_02_tracer.py")
tr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tr)
tr.RUNS = PROJECT_DIR / "results" / "stage5b" / "runs"          # point the Stage 5a code at Stage 5b
tr.OUT = PROJECT_DIR / "results" / "stage5b" / "tracer"

STEADY = ["s5b_jet50", "s5b_jet33", "s5b_tiles_mid", "s5b_tiles_hot",
          "s5b_sst_base", "s5b_sst_phi0.9", "s5b_sst_cac_phi0.9"]


def main():
    tr.OUT.mkdir(parents=True, exist_ok=True)
    names = [n for n in STEADY if (tr.RUNS / n / "mean_phi.bin").exists()
             and "status : ok" in (tr.RUNS / n / "run_stats.txt").read_text()]
    if not names:
        sys.exit("No finished Stage 5b runs. Run the WSL script first (see the README).")
    print(f"{'run':20s} {'bypass':>7s} {'r mean':>7s} {'r max':>6s} {'r_T mean':>8s} {'closure RMS':>11s}")
    for n in names:
        r = tr.tracer_run(n)
        print(f"{n:20s} {r['bypass_tracer']:7.3f} {r['recirc_tracer_mean']:7.3f} {r['recirc_tracer_max']:6.3f} "
              f"{r['recirc_T_mean']:8.3f} {r['closure_rms_K']:8.2f} K")
    missing = [n for n in STEADY if n not in names]
    if missing:
        print("Not finished (skipped): " + ", ".join(missing))
    print(f"Saved results in {tr.OUT}")


if __name__ == "__main__":
    main()
