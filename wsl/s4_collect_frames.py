"""
s4_collect_frames.py  --  Stage 4 helper that runs INSIDE Ubuntu (WSL), next to
the OpenFOAM solver. You normally do not run it yourself: wsl/s4_run_room.sh
starts it.

Why it exists: the room cases are transient. To average them over time and to
make videos we need the temperature and velocity every 0.5-2 s of simulated
time, but OpenFOAM writes ALL fields (9 files, several MB) each time, which
would fill the disk. This script watches the run folder and, for every time
folder the solver has finished writing:
  1. (parallel runs) rebuilds that time from the processor folders with
     reconstructPar, for the fields T, U and phi only;
  2. if the time is inside the averaging window (t >= --from), saves
       frames/t_<time>.bin   cell values as 32-bit floats: T, then Ux, Uy (, Uz)
       frames/t_<time>.json  temperature and mass flux on every boundary face
       (and, from Stage 5, any extra scalar listed in case_info "extra_fields",
       e.g. the tracer sExh, in frames/t_<time>_<field>.bin and the .json)
     into the project's results folder (small files);
  3. deletes the time folder (except the newest one, which is kept so the case
     can be opened in ParaView afterwards).

It uses only the Python standard library, because Ubuntu's own python3 has no
numpy. Run time: it keeps pace with the solver (well under 1 s per frame).

Usage (by s4_run_room.sh):
  python3 s4_collect_frames.py RUN_DIR OUT_DIR --from 120 --watch PID [--parallel]
"""

import argparse
import array
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

NUM = r"[-+0-9.eE]+"


def time_dirs(folder):
    """Numeric time folders (> 0) in `folder`, sorted by time."""
    if not folder.exists():
        return []
    out = []
    for p in folder.iterdir():
        if p.is_dir() and re.fullmatch(NUM, p.name):
            try:
                if float(p.name) > 0:
                    out.append(p.name)
            except ValueError:
                pass
    return sorted(out, key=float)


def patch_sizes(run_dir):
    """{patch: number of faces} from constant/polyMesh/boundary (empty patches skipped)."""
    text = (run_dir / "constant" / "polyMesh" / "boundary").read_text()
    sizes = {}
    for m in re.finditer(r"\n\s*(\w+)\s*\n\s*\{(.*?)\}", text, re.S):
        body = m.group(2)
        t = re.search(r"\btype\s+(\w+)\s*;", body)
        n = re.search(r"\bnFaces\s+(\d+)\s*;", body)
        if t and n and t.group(1) != "empty":
            sizes[m.group(1)] = int(n.group(1))
    return sizes


def internal_values(text, n_cells, n_comp):
    """Cell values of a field file as a flat list (n_comp numbers per cell)."""
    m = re.search(r"internalField\s+nonuniform\s+List<\w+>\s*(\d+)\s*\(", text)
    if m is None:
        u = re.search(r"internalField\s+uniform\s+\(?([^;]*?)\)?\s*;", text)
        vals = [float(v) for v in u.group(1).split()]
        return vals * n_cells
    start = m.end()
    if n_comp == 1:
        end = text.index(")", start)
        vals = [float(v) for v in text[start:end].split()]
    else:
        end = text.index("\n)", start)
        vals = [float(v) for v in text[start:end].replace("(", " ").replace(")", " ").split()]
    if len(vals) != n_cells * n_comp:
        raise ValueError(f"expected {n_cells * n_comp} numbers, read {len(vals)}")
    return vals


def boundary_values(text, patch, n_faces):
    """One value per face of a scalar field on `patch` (uniform values repeated)."""
    bf = text[text.index("boundaryField"):]
    m = re.search(r"\n\s*" + re.escape(patch) + r"\s*\n\s*\{(.*?)\n\s*\}", bf, re.S)
    if m is None:
        return None
    block = m.group(1)
    uni = re.search(r"\bvalue\s+uniform\s+(" + NUM + r")\s*;", block)
    if uni:
        return [float(uni.group(1))] * n_faces
    non = re.search(r"\bvalue\s+nonuniform\s+List<scalar>\s*(\d+)\s*\((.*?)\)", block, re.S)
    if non:
        return [float(v) for v in non.group(2).split()]
    return None          # e.g. zeroGradient: no value written


def internal_list(text):
    """All values of a scalar field's internalField (cells, or internal faces
    for a surface field such as phi), as a list of floats."""
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", text)
    if m is None:
        u = re.search(r"internalField\s+uniform\s+(" + NUM + r")\s*;", text)
        return None if u is None else float(u.group(1))
    end = text.index(")", m.end())
    vals = [float(v) for v in text[m.end():end].split()]
    if len(vals) != int(m.group(1)):
        raise ValueError(f"expected {m.group(1)} values, read {len(vals)}")
    return vals


class MeanFields:
    """Running time averages of whole fields over the averaging window (Stage 5:
    the face mass fluxes phi and the turbulent viscosity nut, from which
    scripts/s5a_02 computes the exhaust tracer). Written at the end as
    mean_<field>.bin (32-bit floats) with mean_fields.json (how many frames)."""

    def __init__(self, names, out_dir):
        self.names, self.out_dir, self.sums, self.count = list(names), out_dir, {}, 0

    def add(self, folder):
        if not self.names:
            return
        for f in self.names:
            vals = internal_list((folder / f).read_text())
            if isinstance(vals, float):                       # a uniform field (e.g. nut at t = 0)
                vals = [vals] * len(self.sums.get(f, [])) if f in self.sums else None
            if vals is None:
                raise ValueError(f"{f}: uniform field before any non-uniform one")
            s = self.sums.setdefault(f, [0.0] * len(vals))
            for i, v in enumerate(vals):
                s[i] += v
        self.count += 1

    def write(self):
        if not self.names or self.count == 0:
            return
        for f, s in self.sums.items():
            with open(self.out_dir.parent / f"mean_{f}.bin", "wb") as fh:
                array.array("f", [v / self.count for v in s]).tofile(fh)
        (self.out_dir.parent / "mean_fields.json").write_text(
            json.dumps({"fields": list(self.sums), "frames": self.count}))


def save_frame(run_dir, t, out_dir, n_cells, n_comp, sizes, extras=()):
    folder = run_dir / t
    T_text = (folder / "T").read_text()
    U_text = (folder / "U").read_text()
    phi_text = (folder / "phi").read_text()
    T = internal_values(T_text, n_cells, 1)
    U = internal_values(U_text, n_cells, 3)
    # Cell data: all T, then Ux, Uy (and Uz in 3D), as 32-bit floats
    data = array.array("f", T)
    for c in range(n_comp):
        data.extend(array.array("f", U[c::3]))
    name = f"t_{float(t):010.3f}"
    with open(out_dir / f"{name}.bin.part", "wb") as f:
        data.tofile(f)
    patches = {}
    for patch, n in sizes.items():
        patches[patch] = {"T": boundary_values(T_text, patch, n),
                          "phi": boundary_values(phi_text, patch, n)}
    # Extra scalar fields (Stage 5: the tracer sExh), each to its own file
    # t_<time>_<field>.bin, and their boundary values into the .json
    for field in extras:
        f_text = (folder / field).read_text()
        with open(out_dir / f"{name}_{field}.bin", "wb") as f:
            array.array("f", internal_values(f_text, n_cells, 1)).tofile(f)
        for patch, n in sizes.items():
            patches[patch][field] = boundary_values(f_text, patch, n)
    (out_dir / f"{name}.json").write_text(json.dumps({"time": float(t), "patches": patches}))
    os.replace(out_dir / f"{name}.bin.part", out_dir / f"{name}.bin")   # appears only when complete


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir")
    ap.add_argument("out_dir")
    ap.add_argument("--from", dest="t_from", type=float, required=True)
    ap.add_argument("--watch", type=int, default=None, help="solver process id; stop when it ends")
    ap.add_argument("--parallel", action="store_true")
    a = ap.parse_args()
    run_dir, out_dir = Path(a.run_dir), Path(a.out_dir) / "frames"
    out_dir.mkdir(parents=True, exist_ok=True)
    info = json.loads((run_dir / "case_info.json").read_text())
    n_cells = info["n_cells"]
    n_comp = 3 if info["mesh"].get("kind") == "box" else 2
    sizes = patch_sizes(run_dir)
    extras = info.get("extra_fields", [])
    means = MeanFields(info.get("mean_fields", []), out_dir)
    done = set()
    failed = []

    def alive():
        if a.watch is None:
            return False
        try:
            os.kill(a.watch, 0)
            return True
        except OSError:
            return False

    while True:
        running = alive()
        src = run_dir / "processor0" if a.parallel else run_dir
        times = [t for t in time_dirs(src) if t not in done]
        # While the solver runs, the newest folder may still be being written
        ready = times[:-1] if running else times
        for i, t in enumerate(ready):
            last = (not running) and i == len(ready) - 1
            try:
                if a.parallel:
                    subprocess.run(["reconstructPar", "-time", t, "-fields", "(" + " ".join(["T", "U", "phi"] + extras + [f for f in means.names if f != "phi"]) + ")"], cwd=run_dir,
                                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
                if float(t) >= a.t_from - 1e-9:
                    save_frame(run_dir, t, out_dir, n_cells, n_comp, sizes, extras)
                    means.add(run_dir / t)
            except Exception as err:          # keep going: one bad time must not stop the rest
                print(f"collector: time {t} could not be saved ({type(err).__name__}: {err}); "
                      "its folder is kept", flush=True)
                failed.append(t)
                done.add(t)
                continue
            if not last:
                shutil.rmtree(run_dir / t, ignore_errors=True)
                if a.parallel:
                    for p in run_dir.glob("processor*"):
                        shutil.rmtree(p / t, ignore_errors=True)
            done.add(t)
        if not running:
            break
        time.sleep(2)
    means.write()
    print(f"collector: {len(list(out_dir.glob('*.bin')))} frames saved in {out_dir}")
    if failed:
        print(f"collector: {len(failed)} time(s) failed: {', '.join(failed)}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
