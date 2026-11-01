"""
polymesh.py  --  read the mesh OpenFOAM actually built (constant/polyMesh) and
compute the centre of every cell, so that the cell order assumed by our Python
mesher (foam_case.RectMesh / BoxMesh) can be CHECKED against OpenFOAM itself.

For the hexahedral cells blockMesh makes, the centre is the mean of the
cell's 8 corner points. Used by checks/check_stage4.py (check C7).
"""

import re
from pathlib import Path

import numpy as np


def _body(path):
    """Text after the FoamFile header, and the number of entries in the list."""
    text = Path(path).read_text()
    text = text[text.index("}", text.index("FoamFile")) + 1:]
    text = re.sub(r"//.*", "", text)
    m = re.search(r"\n(\d+)\s*\n\(", text)
    return text[m.end():], int(m.group(1))


def cell_centres(polymesh_dir):
    d = Path(polymesh_dir)
    b, n = _body(d / "points")
    pts = np.array(re.findall(r"\(([-0-9.eE+]+) ([-0-9.eE+]+) ([-0-9.eE+]+)\)", b)[:n], float)
    b, n = _body(d / "faces")
    faces = [list(map(int, f.split())) for f in re.findall(r"\d+\(([\d ]+)\)", b)[:n]]
    owner_b, n_o = _body(d / "owner")
    owner = np.array(owner_b[:owner_b.index(")")].split()[:n_o], int)
    nei_b, n_n = _body(d / "neighbour")
    nei = np.array(nei_b[:nei_b.index(")")].split()[:n_n], int)
    n_cells = max(owner.max(), nei.max() if len(nei) else -1) + 1
    corners = [set() for _ in range(n_cells)]
    for f, c in enumerate(owner):
        corners[c].update(faces[f])
    for f, c in enumerate(nei):
        corners[c].update(faces[f])
    return np.array([pts[sorted(v)].mean(axis=0) for v in corners])
