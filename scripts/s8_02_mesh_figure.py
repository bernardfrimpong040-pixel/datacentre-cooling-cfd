"""
s8_02_mesh_figure.py  --  figure of the computational mesh of the 3D room (for the paper).

The editor asked to see the mesh. This draws the 10 cm mesh of the baseline room
from the same geometry the case writer uses (config/room_baseline.json and the block
levels of scripts/s4_01_make_room_cases.py), so the picture is the mesh that was run:
  (a) plan view (x across the aisles, y along the rows) at a height inside the racks,
  (b) vertical cross-section through the middle of the rows (x-z),
with racks (solid, not meshed), floor tiles and return grilles marked, and
(c) a close-up of one corner of a rack inlet with the 10 cm mesh and the 5 cm mesh
of the grid study drawn on top of each other.

Output: paper/figures/fig_s8_mesh.png
How to run (from the project folder):   python scripts/s8_02_mesh_figure.py
Run time: about 5 seconds.
"""

import importlib.util
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

PROJECT_DIR = Path(__file__).resolve().parent.parent
_spec = importlib.util.spec_from_file_location("s4_01", PROJECT_DIR / "scripts" / "s4_01_make_room_cases.py")
s4 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s4)
ROOM = s4.ROOM
FIG = PROJECT_DIR / "paper" / "figures"

H = 0.10                      # cell size of the room model (m)


def grid_lines(ax, x0, x1, y0, y1, h, **kw):
    """Draw the lines of a uniform mesh of cell size h over a rectangle."""
    n_x = round((x1 - x0) / h)
    n_y = round((y1 - y0) / h)
    for i in range(n_x + 1):
        ax.plot([x0 + i * h] * 2, [y0, y1], **kw)
    for j in range(n_y + 1):
        ax.plot([x0, x1], [y0 + j * h] * 2, **kw)


def main():
    W = ROOM["room"]["width_x"]
    L = ROOM["room"]["length_y"]
    Hr = ROOM["room"]["height_above_floor_z"]
    rw, rd, rh = ROOM["racks"]["width"], ROOM["racks"]["depth"], ROOM["racks"]["height"]
    n_r = ROOM["racks"]["racks_per_row"]
    xs = s4.xs_2d()                       # block x levels: walls, grilles, racks, aisles
    # Rack rows: block columns 3 and 5 of the x levels (as in make_3d)
    rowA = (xs[3], xs[4])
    rowB = (xs[5], xs[6])
    cold = (xs[4], xs[5])
    y0 = round((L - n_r * rw) / 2, 10)
    y1 = y0 + n_r * rw
    vents = [(xs[1], xs[2]), (xs[7], xs[8])]   # return grilles in the ceiling (x ranges)

    grid = dict(color="0.65", lw=0.35, zorder=1)
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.6), gridspec_kw={"width_ratios": [1.0, 1.15, 0.62]})

    # ---- (a) plan view ------------------------------------------------------------
    ax = axes[0]
    grid_lines(ax, 0, W, 0, L, H, **grid)
    for (xa, xb), row in ((rowA, "A"), (rowB, "B")):
        for k in range(n_r):
            ax.add_patch(Rectangle((xa, y0 + k * rw), xb - xa, rw, fc="0.25", ec="k", lw=0.8, zorder=3))
            ax.text((xa + xb) / 2, y0 + (k + 0.5) * rw, f"{row}{k + 1}", color="w", ha="center", va="center",
                    fontsize=7, zorder=4)
    ax.add_patch(Rectangle((cold[0], y0), cold[1] - cold[0], y1 - y0, fc="tab:blue", alpha=0.25, ec="tab:blue",
                           lw=1.0, zorder=2))
    for xa, xb in vents:
        ax.add_patch(Rectangle((xa, y0), xb - xa, y1 - y0, fill=False, ec="tab:red", lw=1.2, ls="--", zorder=3))
    # legend instead of labels, so nothing is cut off at the room edge
    ax.add_patch(Rectangle((0, 0), 0, 0, fc="0.25", ec="k", label="rack (solid, not meshed)"))
    ax.add_patch(Rectangle((0, 0), 0, 0, fc="tab:blue", alpha=0.25, ec="tab:blue", label="perforated floor tiles"))
    ax.add_patch(Rectangle((0, 0), 0, 0, fill=False, ec="tab:red", ls="--", label="return grilles (ceiling)"))
    ax.legend(loc="lower center", fontsize=7, framealpha=0.95, ncol=1)
    ax.set_xlim(0, W)
    ax.set_ylim(0, L)
    ax.set_aspect("equal")
    ax.set_xlabel("x (m), across the aisles")
    ax.set_ylabel("y (m), along the rows")
    ax.set_title("(a) Plan view, 10 cm mesh", fontsize=10, loc="left")

    # ---- (b) vertical cross-section through the middle of the rows ---------------
    ax = axes[1]
    grid_lines(ax, 0, W, 0, Hr, H, **grid)
    for xa, xb in (rowA, rowB):
        ax.add_patch(Rectangle((xa, 0), xb - xa, rh, fc="0.25", ec="k", lw=0.8, zorder=3))
    ax.plot([cold[0], cold[1]], [0, 0], color="tab:blue", lw=5, solid_capstyle="butt", zorder=4)
    ax.annotate("supply through tiles", ((cold[0] + cold[1]) / 2, 0.02), (3.0, 0.55), ha="center", fontsize=8,
                color="tab:blue", arrowprops=dict(arrowstyle="->", color="tab:blue"), zorder=5)
    for xa, xb in vents:
        ax.plot([xa, xb], [Hr, Hr], color="tab:red", lw=5, solid_capstyle="butt", zorder=4)
    ax.text(sum(vents[0]) / 2, Hr - 0.08, "return", ha="center", va="top", fontsize=8, color="tab:red", zorder=5)
    ax.text(sum(vents[1]) / 2, Hr - 0.08, "return", ha="center", va="top", fontsize=8, color="tab:red", zorder=5)
    for (xa, xb), lab in ((rowA, "rack row A"), (rowB, "rack row B")):
        ax.text((xa + xb) / 2, rh / 2, lab, color="w", ha="center", va="center", fontsize=8, rotation=90, zorder=5)
    ax.text(0.6, 1.0, "hot\naisle", ha="center", fontsize=8)
    ax.text(5.4, 1.0, "hot\naisle", ha="center", fontsize=8)
    ax.text(3.0, 1.0, "cold aisle", ha="center", fontsize=8)
    ax.set_xlim(0, W)
    ax.set_ylim(0, Hr)
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("z (m)")
    ax.set_title("(b) Cross-section at mid-row, 10 cm mesh", fontsize=10, loc="left")

    # ---- (c) close-up: 10 cm and 5 cm meshes at the top of a rack inlet ----------
    ax = axes[2]
    zx0, zx1, zz0, zz1 = cold[0] - 0.4, cold[0] + 0.4, rh - 0.4, rh + 0.4
    grid_lines(ax, zx0, zx1, zz0, zz1, 0.05, color="tab:orange", lw=0.6, zorder=1)
    grid_lines(ax, zx0, zx1, zz0, zz1, 0.10, color="k", lw=1.0, zorder=2)
    ax.add_patch(Rectangle((zx0, zz0), cold[0] - zx0, rh - zz0, fc="0.25", ec="k", lw=1.2, zorder=3, alpha=0.85))
    ax.text((zx0 + cold[0]) / 2, (zz0 + rh) / 2, "rack A", color="w", ha="center", va="center", fontsize=8,
            zorder=4)
    ax.plot([], [], color="k", lw=1.0, label="10 cm (all cases)")
    ax.plot([], [], color="tab:orange", lw=0.6, label="5 cm (grid study)")
    ax.legend(loc="upper right", fontsize=7, framealpha=0.95)
    ax.set_xlim(zx0, zx1)
    ax.set_ylim(zz0, zz1)
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("z (m)")
    ax.set_title("(c) Rack inlet corner", fontsize=10, loc="left")

    fig.tight_layout()
    FIG.mkdir(parents=True, exist_ok=True)
    out = FIG / "fig_s8_mesh.png"
    fig.savefig(out, dpi=300)
    print(f"Saved {out}  (cells: 10 cm room = 115,200; 5 cm room = 921,600)")


if __name__ == "__main__":
    main()
