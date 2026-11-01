"""
s4b_02_kuzay_geometry.py  --  Stage 4b, step 2 (OPTIONAL): read the geometry of
the measured room straight from the OpenFOAM mesh of Kuzay et al. (2022), so
that the numbers in config/kuzay_room.json can be checked against their source.

You only need this if you want to re-check the geometry. It needs their
archive experimentalScenarios.tar.xz (118 MB, Zenodo 10.5281/zenodo.7035829)
extracted somewhere; pass the folder that holds previousDesign/ and
retrofittedDesign/:

    python scripts/s4b_02_kuzay_geometry.py  path/to/experimental

What it does, for each design:
  1. reads constant/polyMesh/boundary (patch names, sizes, first faces);
  2. reads the mesh points and the faces of the patches it needs;
  3. prints the bounding box of the room walls, the floor levels, the cooler
     faces and one server slot, and finds the door: the wall faces present
     in the "retrofitted" mesh but not in the "previous" one near the end of
     the hot aisle;
  4. writes results/stage4b/kuzay_geometry_extracted.json (kept in the
     repository, so check C1 can compare it with config/kuzay_room.json even
     when the 118 MB archive is not on your computer).

Run time: about 1-2 minutes (their mesh has 2.4 million cells; the faces file
alone is 287 MB of text). Memory: about 1.5 GB.
"""

import json
import re
import sys
from pathlib import Path

import numpy as np

PROJECT_DIR = Path(__file__).resolve().parent.parent
OUT = PROJECT_DIR / "results" / "stage4b"
ORIGIN = np.array(json.loads((PROJECT_DIR / "config" / "kuzay_room.json").read_text())["origin_in_their_mesh"])


def list_body(path):
    """Open an OpenFOAM list file and return (number of entries, open file at the first entry)."""
    fh = open(path)
    for line in fh:
        if re.match(r"^\d+\s*$", line):
            n = int(line)
            next(fh)                                # the line with "("
            return n, fh
    raise ValueError(f"{path}: no list found")


def read_mesh(case, names):
    """Points (all) and, for every patch in `names`, its faces' centres and areas."""
    pm = Path(case) / "constant" / "polyMesh"
    txt = (pm / "boundary").read_text()
    patches = {m.group(1): (int(m.group(2)), int(m.group(3))) for m in
               re.finditer(r"\n    (\w+)\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);", txt)}
    n, fh = list_body(pm / "points")
    pts = np.array([line.strip()[1:-1].split() for _, line in zip(range(n), fh)], float)
    want = {k: patches[k] for k in names if k in patches}
    lo = min(s for _, s in want.values())
    hi = max(s + nf for nf, s in want.values())
    n, fh = list_body(pm / "faces")
    lines = {}
    for i, line in enumerate(fh):                  # keep only the faces we need
        if i >= hi:
            break
        if i >= lo:
            lines[i] = line
    out = {}
    for k, (nf, s) in want.items():
        cen, area, allp = [], [], []
        for i in range(s, s + nf):
            line = lines[i]
            ids = [int(x) for x in line[line.index("(") + 1:line.rindex(")")].split()]
            p = pts[ids]
            c = p.mean(0)
            a = np.zeros(3)
            for j in range(len(p)):                # area vector of a polygon
                a += np.cross(p[j] - c, p[(j + 1) % len(p)] - c) / 2
            cen.append(c)
            area.append(np.linalg.norm(a))
            allp.append(p)
        allp = np.vstack(allp) - ORIGIN
        out[k] = {"centres": np.array(cen) - ORIGIN, "areas": np.array(area),
                  "min": allp.min(0), "max": allp.max(0)}
    return out, sorted(patches)


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)
    base = Path(sys.argv[1])
    names = ["ceiling", "floor", "leftWall", "rightWall", "frontWall", "backWall", "inrowInlet", "inrowOutlet",
             "rack3fr27BottomWall", "rack1fr42BottomWall", "objects"]
    res, meshes = {}, {}
    for design in ("previousDesign", "retrofittedDesign"):
        print(f"Reading {design} ...")
        meshes[design], plist = read_mesh(base / design / "case", names)
        res[design] = {"patches": plist}
    p = meshes["previousDesign"]
    walls = [p[k] for k in ("ceiling", "floor", "leftWall", "rightWall", "frontWall", "backWall")]
    lo = np.min([w["min"] for w in walls], axis=0)
    hi = np.max([w["max"] for w in walls], axis=0)
    fl = p["floor"]
    high = fl["centres"][:, 2] > 0.25                       # the platform top (z = 0.33 in their mesh)
    low = fl["centres"][:, 2] < 0.01                        # the low floor (z = 0.07)
    ext = {"room_min": lo.tolist(), "room_max": hi.tolist(),
           "platform_top_z": float(np.median(fl["centres"][high, 2])),
           "platform_last_x": float(fl["centres"][high, 0].max()),
           "low_floor_first_x": float(fl["centres"][low, 0].min()),
           "cooler_return": {"min": p["inrowInlet"]["min"].tolist(), "max": p["inrowInlet"]["max"].tolist()},
           "cooler_supply": {"min": p["inrowOutlet"]["min"].tolist(), "max": p["inrowOutlet"]["max"].tolist()},
           "rack3_slot27_bottom_z": float(p["rack3fr27BottomWall"]["min"][2]),
           "rack1_slot42_bottom_z": float(p["rack1fr42BottomWall"]["min"][2]),
           "rack3_x": [float(p["rack3fr27BottomWall"]["min"][0]), float(p["rack3fr27BottomWall"]["max"][0])]}
    # The door: wall ('objects') faces of the retrofitted mesh near the end of the
    # hot aisle (x' 2.8-3.2, y' < 0.75) that the previous mesh does not have
    door = {}
    for design in ("previousDesign", "retrofittedDesign"):
        o = meshes[design]["objects"]
        c, a = o["centres"], o["areas"]
        m = (c[:, 0] > 2.8) & (c[:, 0] < 3.2) & (c[:, 1] < 0.75)
        door[design] = {"area_m2": float(a[m].sum()),
                        "x": [float(c[m, 0].min()), float(c[m, 0].max())] if m.any() else None,
                        "z": [float(c[m, 2].min()), float(c[m, 2].max())] if m.any() else None}
    ext["door_faces"] = door
    ext["patches_only_in"] = {d: sorted(set(res[d]["patches"]) - set(res[o]["patches"]))
                              for d, o in (("previousDesign", "retrofittedDesign"),
                                           ("retrofittedDesign", "previousDesign"))}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "kuzay_geometry_extracted.json").write_text(json.dumps(ext, indent=2))
    print(json.dumps(ext, indent=2))
    print(f"Wrote {OUT / 'kuzay_geometry_extracted.json'}")


if __name__ == "__main__":
    main()
