"""
room_frames.py  --  read the Stage 4 room results saved by wsl/s4_collect_frames.py.

For every saved time t a run folder results/stage4/runs/<case>/frames/ holds
    t_<time>.bin   32-bit floats: T of every cell, then Ux, Uy (, Uz)
    t_<time>.json  temperature and mass flux on every boundary face
This module turns them into numpy arrays and computes the quantities the
industry metrics need: rack inlet temperatures by height, rack exhaust
temperatures, the return temperature and the mass flows.
"""

import json
from pathlib import Path

import numpy as np

from foam_case import mesh_from_spec

KELVIN = 273.15


class Run:
    """One room run: its mesh, its saved frames and its run statistics."""

    def __init__(self, folder):
        self.folder = Path(folder)
        self.info = json.loads((self.folder / "case_info.json").read_text())
        self.mesh = mesh_from_spec(self.info["mesh"])
        self.xyz = self.mesh.cell_centres()
        self.dim = self.info["dim"]
        self.n = self.info["n_cells"]
        if len(self.xyz) != self.n:
            raise ValueError(f"{folder}: mesh gives {len(self.xyz)} cells, case_info says {self.n}")
        # t_<time>.bin only (not the extra-field files t_<time>_<field>.bin)
        self.frames = sorted(p for p in (self.folder / "frames").glob("t_*.bin") if p.stem.count("_") == 1)
        self.times = np.array([float(p.stem[2:]) for p in self.frames])
        self.stats = {}
        if (self.folder / "run_stats.txt").exists():
            for line in (self.folder / "run_stats.txt").read_text().splitlines():
                if ":" in line:
                    a, b = line.split(":", 1)
                    self.stats[a.strip()] = b.strip()

    def cells(self, i):
        """(T in deg C, U as an (n, dim) array) of frame i."""
        data = np.fromfile(self.frames[i], dtype=np.float32).astype(float)
        if data.size != self.n * (1 + self.dim):
            raise ValueError(f"{self.frames[i].name}: {data.size} numbers, expected {self.n * (1 + self.dim)}")
        T = data[:self.n] - KELVIN
        U = data[self.n:].reshape(self.dim, self.n).T
        return T, U

    def extra(self, i, field):
        """Cell values of an extra scalar (e.g. the tracer sExh) in frame i."""
        p = self.frames[i].with_name(f"{self.frames[i].stem}_{field}.bin")
        data = np.fromfile(p, dtype=np.float32).astype(float)
        if data.size != self.n:
            raise ValueError(f"{p.name}: {data.size} numbers, expected {self.n}")
        return data

    def patches(self, i):
        return json.loads(self.frames[i].with_suffix(".json").read_text())["patches"]

    def window(self):
        """Indices of the frames inside the averaging window."""
        return np.where(self.times >= self.info["average_from"] - 1e-6)[0]

    # ------------------------------------------------------------------
    # Rack inlet temperatures by height
    # ------------------------------------------------------------------
    def inlet_cells(self):
        """For every rack, the cells touching its FRONT face, and their heights.

        Air leaves the room through the rack front (the servers draw it in),
        so the face temperature equals the temperature of these cells. Using
        the cells (whose positions we know) avoids relying on the order in
        which OpenFOAM lists the faces of a patch.
        Returns {rack: (cell indices, heights z)}.
        """
        h = self.info["h"]
        x, up = self.xyz[:, 0], self.xyz[:, self.dim - 1]
        out = {}
        if self.dim == 2:
            fronts = {"A": 2.4 + h / 2, "B": 3.6 - h / 2}
            for r, xc in fronts.items():
                idx = np.where(np.isclose(x, xc) & (up < self.info["rack_height"]))[0]
                out[r] = (idx, up[idx])
        else:
            y = self.xyz[:, 1]
            ys = self.info["mesh"]["ys"]
            for name, pp in self.info["racks"].items():
                row, k = name[0], int(name[1:])
                xc = 2.4 + h / 2 if row == "A" else 3.6 - h / 2
                # the rack's y range: saved in case_info from Stage 5 on, else rows 1..5 of the Stage 4 levels
                y0, y1 = pp["y"] if "y" in pp else (ys[k], ys[k + 1])
                idx = np.where(np.isclose(x, xc) & (up < self.info["rack_height"])
                               & (y > y0) & (y < y1))[0]
                out[name] = (idx, up[idx])
        return out

    def inlet_bands(self, T, n_bands=10):
        """Mean inlet temperature in n_bands equal height bands of every rack
        (10 bands of 0.2 m: a stand-in for the servers stacked in a rack).
        Returns {rack: array of n_bands temperatures, bottom first}."""
        hgt = self.info["rack_height"]
        out = {}
        for rack, (idx, z) in self.inlet_cells().items():
            band = np.minimum((z / hgt * n_bands).astype(int), n_bands - 1)
            out[rack] = np.array([T[idx][band == b].mean() for b in range(n_bands)])
        return out

    # ------------------------------------------------------------------
    # Boundary quantities from the .json files
    # ------------------------------------------------------------------
    def flows(self, i):
        """Mass flows (kg/s, positive) and flux-weighted temperatures (deg C) of frame i."""
        p = self.patches(i)

        def mass(name):
            return -float(np.sum(p[name]["phi"])) if name in self.info["tiles"] else float(np.sum(p[name]["phi"]))

        def t_flux(names):
            phi = np.concatenate([np.array(p[n]["phi"]) for n in names])
            T = np.concatenate([np.array(p[n]["T"]) for n in names])
            return float(np.sum(phi * T) / np.sum(phi)) - KELVIN

        out = {"m_tiles": sum(mass(n) for n in self.info["tiles"]),
               "m_vents": sum(mass(n) for n in self.info["vents"]),
               "T_return": t_flux(self.info["vents"]),
               "T_supply_faces": t_flux(self.info["tiles"])}
        racks = {}
        for r, pp in self.info["racks"].items():
            back = np.array(p[pp["back"]]["T"])
            racks[r] = {"m": -float(np.sum(p[pp["back"]]["phi"])),         # inflow at the back
                        "m_front": float(np.sum(p[pp["front"]]["phi"])),   # outflow at the front
                        "T_out": float(np.mean(back)) - KELVIN,
                        "T_in_flux": t_flux([pp["front"]])}
        out["racks"] = racks
        return out
