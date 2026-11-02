#!/usr/bin/env python3
"""
s5b_start_from_run.py  --  Stage 5b: start a case from the final fields of an
earlier run (used for the cooling-unit failure cases).

    python3 wsl/s5b_start_from_run.py <earlier run folder> <case folder>

for example  ~/dc_cfd_runs/s5a_base  cases/s5b_fail

The failure case has the same mesh as the earlier run (same cells, in the same
order); only some boundary conditions differ (half the tile airflow, one return
grille closed). So for every field file in <case>/0 (U, T, p, p_rgh, k,
epsilon, nut, alphat) this script keeps the case's own boundary conditions and
replaces its uniform starting value ("internalField uniform ...") by the
earlier run's values in every cell, taken from its newest time folder. At
t = 0 the failure case is therefore exactly the settled room of the earlier run.

If the earlier run was split over several cores, run reconstructPar
-latestTime in it first (wsl/s5b_run_cases.sh does this).
Run time: a few seconds.
"""

import json
import re
import sys
from pathlib import Path


def newest_time(run):
    """The newest time folder of a run (a folder whose name is a number > 0)."""
    times = []
    for p in run.iterdir():
        try:
            t = float(p.name)
        except ValueError:
            continue
        if p.is_dir() and t > 0 and (p / "T").exists():
            times.append((t, p))
    if not times:
        sys.exit(f"ERROR: no time folder with fields in {run}; run its case first (Stage 5a)")
    return max(times)


def internal_block(text):
    """The text from 'internalField' up to and including its closing ';'."""
    i = text.index("internalField")
    m = re.match(r"internalField\s+uniform\s+[^;]*;", text[i:])
    if m:
        return text[i:i + m.end()], None
    m = re.match(r"internalField\s+nonuniform\s+List<\w+>\s*(\d+)\s*\(", text[i:])
    if not m:
        raise ValueError("unknown internalField format")
    n = int(m.group(1))
    j = text.index(")\n;", i + m.end())          # the list ends with ")" on its own line, then ";"
    return text[i:j + 3], n


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    run, case = Path(sys.argv[1]).expanduser(), Path(sys.argv[2])
    info = json.loads((case / "case_info.json").read_text())
    t, tdir = newest_time(run)
    done = []
    for f in sorted((case / "0").iterdir()):
        src = tdir / f.name
        if not src.exists():                     # e.g. omega when the earlier run used k-epsilon
            continue
        old, n_old = internal_block(src.read_text())
        if n_old is not None and n_old != info["n_cells"]:
            sys.exit(f"ERROR: {src} has {n_old} cells, the case has {info['n_cells']}: not the same mesh")
        text = f.read_text()
        mine, _ = internal_block(text)
        f.write_text(text.replace(mine, old, 1))
        done.append(f.name)
    info["started_from"] = {"run": run.name, "time_s": t}
    (case / "case_info.json").write_text(json.dumps(info, indent=2))
    print(f"{case.name}: starts from {run.name} at t = {t:g} s ({', '.join(done)})")


if __name__ == "__main__":
    main()
