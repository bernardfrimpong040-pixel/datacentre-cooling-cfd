"""
s1_02_problem_setup.py  --  Stage 1, step 2: turn the room description into
the numbers the CFD needs, and draw the room.

What it does (each step is numbered in the code below):
  1. Reads config/room_baseline.json (the ONLY place where the room is defined).
  2. Works out the airflow every rack needs from its power (energy balance).
  3. Works out the cooling-unit airflow, the airflow per floor tile and the
     air speed through the tiles.
  4. Works out the 2D (per metre of row) velocities used by the 2D model.
  5. Works out the dimensionless numbers that tell us what kind of flow this
     is: Reynolds number (turbulent or not) and Richardson number (does
     buoyancy matter compared with the fans?).
  6. Predicts the "ideal" return temperature and RTI if air streams did NOT mix.
  7. Counts the cells of each candidate mesh and estimates memory, and (if
     s1_01 has been run) says whether each mesh fits on this laptop.
  8. Draws two figures: the 2D cross-section and the 3D room plan.
  9. Saves results/stage1/problem_setup.json and a LaTeX table for the paper.

Run time: about 3 seconds.

Run from the project folder:   python scripts/s1_02_problem_setup.py
"""

import json
import shutil
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")               # draw to files, no window needed
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

# Let Python find our own module in the src/ folder
PROJECT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_DIR / "src"))
import dc_metrics as dcm            # noqa: E402  (import after the path fix)

CONFIG_FILE = PROJECT_DIR / "config" / "room_baseline.json"
OUT_DIR = PROJECT_DIR / "results" / "stage1"
PAPER_FIG_DIR = PROJECT_DIR / "paper" / "figures"
PAPER_TAB_DIR = PROJECT_DIR / "paper" / "tables"
GB_PER_MILLION_CELLS = 2.0          # same rule of thumb as s1_01


def load_config(path=CONFIG_FILE):
    """Read the JSON room description and return it as a Python dict."""
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def compute_setup(cfg):
    """Steps 2-7: return a dict of all derived quantities."""
    room, racks, tiles = cfg["room"], cfg["racks"], cfg["tiles"]
    crah, air, aisles = cfg["cooling_units"], cfg["air"], cfg["aisles"]
    out = {}

    # ---- Step 2: airflow per rack from P = m_dot * cp * dT -------------------
    m_rack, v_rack = dcm.rack_airflow(racks["power_per_rack_W"],
                                      racks["server_temperature_rise_K"],
                                      rho=air["density"], cp=air["cp"])
    n_racks = racks["racks_per_row"] * racks["number_of_rows"]
    out["rack_mass_flow_kg_s"] = m_rack
    out["rack_volume_flow_m3_s"] = v_rack
    out["rack_volume_flow_CFM"] = v_rack * 2118.88   # 1 m^3/s = 2118.88 ft^3/min
    out["number_of_racks"] = n_racks
    out["total_IT_power_kW"] = n_racks * racks["power_per_rack_W"] / 1000.0
    out["total_rack_volume_flow_m3_s"] = n_racks * v_rack

    # ---- Step 3: cooling units and tiles -------------------------------------
    v_crah_total = crah["airflow_ratio_to_racks"] * out["total_rack_volume_flow_m3_s"]
    n_tiles = tiles["tiles_across_cold_aisle"] * racks["racks_per_row"]
    tile_area = tiles["tile_size"] ** 2
    v_tile = v_crah_total / n_tiles
    out["cooling_unit_total_flow_m3_s"] = v_crah_total
    out["cooling_unit_flow_each_m3_s"] = v_crah_total / crah["number_of_units"]
    out["number_of_tiles"] = n_tiles
    out["flow_per_tile_m3_s"] = v_tile
    out["flow_per_tile_CFM"] = v_tile * 2118.88
    # "Superficial" speed = flow / whole tile area (what the room sees on average)
    out["tile_superficial_velocity_m_s"] = v_tile / tile_area
    # Speed inside the holes = flow / OPEN area only (the jets are faster)
    out["tile_hole_velocity_m_s"] = v_tile / (tile_area * tiles["open_area_fraction"])
    # Pressure drop across a tile (orifice formula): dp = 0.5 rho (v_hole / Cd)^2,
    # with a discharge coefficient Cd = 0.6 (a typical sharp-edged-hole value,
    # an ASSUMPTION used only to compare tile types here).
    cd = 0.6
    out["tile_pressure_drop_Pa"] = 0.5 * air["density"] * (out["tile_hole_velocity_m_s"] / cd) ** 2
    v_hole_25 = v_tile / (tile_area * 0.25)          # the same flow through a 25 % tile
    out["tile_pressure_drop_if_25pct_open_Pa"] = 0.5 * air["density"] * (v_hole_25 / cd) ** 2

    # ---- Step 4: 2D model (a slice 1 m thick through the middle of the row) --
    row_length = racks["racks_per_row"] * racks["width"]
    # Rack: volume flow per metre of row, spread over the rack face height
    out["rack_face_velocity_2d_m_s"] = (v_rack / racks["width"]) / racks["height"]
    # Tiles: cooling-unit flow per metre of row, spread over the cold-aisle width
    out["tile_velocity_2d_m_s"] = (v_crah_total / row_length) / aisles["cold_aisle_width"]
    out["row_length_m"] = row_length

    # ---- Step 5: dimensionless numbers ---------------------------------------
    nu, beta, g = air["kinematic_viscosity"], air["thermal_expansion_coefficient"], air["gravity"]
    dT = racks["server_temperature_rise_K"]
    U_tile = out["tile_velocity_2d_m_s"]
    U_rack = out["rack_face_velocity_2d_m_s"]
    # Reynolds number Re = U L / nu  (inertia / viscosity). Above ~4000: turbulent.
    out["Re_cold_aisle"] = U_tile * aisles["cold_aisle_width"] / nu
    out["Re_rack_face"] = U_rack * racks["height"] / nu
    # Richardson number Ri = g beta dT H / U^2  (buoyancy / inertia).
    # Ri << 1: fans dominate; Ri ~ 1: mixed convection; Ri >> 1: buoyancy dominates
    # We use the FULL hot-cold contrast dT = 12 K, so these are UPPER BOUNDS:
    # they apply where hot exhaust meets cold supply air (e.g. at the rack tops).
    out["Ri_cold_aisle"] = g * beta * dT * racks["height"] / U_tile ** 2
    out["Ri_hot_aisle"] = g * beta * dT * racks["height"] / U_rack ** 2

    # ---- Step 6: ideal (no-mixing) predictions --------------------------------
    # With no recirculation every rack inlet is at T_supply, so T_out = T_s + dT.
    # The cooling units move MORE air than the racks, so the extra (bypass) air
    # mixes into the return:  T_return = T_s + dT / ratio  (derived in the paper)
    ratio = crah["airflow_ratio_to_racks"]
    t_s = crah["supply_temperature_C"]
    out["ideal_return_temperature_C"] = t_s + dT / ratio
    out["ideal_RTI_percent"] = dcm.rti(out["ideal_return_temperature_C"], t_s, dT)
    out["ideal_bypass_fraction"] = dcm.bypass_fraction(
        out["ideal_return_temperature_C"], t_s + dT, t_s)

    # ---- Step 7: mesh sizes ----------------------------------------------------
    W, L, H, P = room["width_x"], room["length_y"], room["height_above_floor_z"], room["plenum_depth"]
    meshes = []
    for h in cfg["mesh_candidates"]["cell_sizes_2d_m"]:
        cells = round(W / h) * round(H / h)
        meshes.append({"model": "2D", "cell_size_m": h, "cells": cells,
                       "memory_GB_estimate": cells / 1e6 * GB_PER_MILLION_CELLS})
    for h in cfg["mesh_candidates"]["cell_sizes_3d_m"]:
        # 3D includes the under-floor plenum
        cells = round(W / h) * round(L / h) * round((H + P) / h)
        meshes.append({"model": "3D", "cell_size_m": h, "cells": cells,
                       "memory_GB_estimate": cells / 1e6 * GB_PER_MILLION_CELLS})
    # Compare with the laptop budget if s1_01 has already been run
    specs_file = OUT_DIR / "laptop_specs.json"
    budget = None
    if specs_file.exists():
        budget = json.loads(specs_file.read_text())["max_cells_million_rule_of_thumb"]
    for m in meshes:
        if budget is None:
            m["fits_laptop"] = "not checked (run s1_01 first)"
        else:
            m["fits_laptop"] = "yes" if m["cells"] / 1e6 <= budget else "no"
    out["meshes"] = meshes
    out["laptop_budget_million_cells"] = budget
    return out


def draw_cross_section(cfg, path):
    """Step 8a: draw the 2D x-z cross-section with arrows showing the airflow."""
    room, racks, aisles, vents = cfg["room"], cfg["racks"], cfg["aisles"], cfg["return_vents"]
    W, H, P = room["width_x"], room["height_above_floor_z"], room["plenum_depth"]
    ha, ca, d, h = aisles["hot_aisle_width"], aisles["cold_aisle_width"], racks["depth"], racks["height"]

    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    # Plenum below the floor (z from -P to 0) and the room above
    ax.add_patch(Rectangle((0, -P), W, P, facecolor="#dbe9f6", edgecolor="k"))
    ax.add_patch(Rectangle((0, 0), W, H, facecolor="white", edgecolor="k", lw=1.5))
    ax.text(W / 2, -P / 2, "under-floor plenum (cold air from cooling units)",
            ha="center", va="center", fontsize=8)
    # Rack rows: A on the left, B on the right
    xA, xB = ha, ha + d + ca
    for x0, label in [(xA, "Rack row A"), (xB, "Rack row B")]:
        ax.add_patch(Rectangle((x0, 0), d, h, facecolor="#9e9e9e", edgecolor="k"))
        ax.text(x0 + d / 2, h / 2, label, ha="center", va="center",
                rotation=90, color="white", fontsize=9, weight="bold")
    # Perforated tiles in the cold-aisle floor (dashed blue line)
    x_cold0, x_cold1 = xA + d, xB
    ax.plot([x_cold0, x_cold1], [0, 0], color="#1f77b4", lw=4, ls=(0, (2, 1)))
    # Ceiling return vents above each hot aisle (thick red marks)
    for xc in [ha / 2, W - ha / 2]:
        ax.plot([xc - vents["width"] / 2, xc + vents["width"] / 2], [H, H],
                color="#d62728", lw=5)
    # Arrows: cold air up, into rack fronts, hot air out of backs and up
    def arrow(p0, p1, color):
        ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=12,
                                     color=color, lw=1.6))
    xm = (x_cold0 + x_cold1) / 2
    arrow((xm, 0.05), (xm, 1.2), "#1f77b4")
    arrow((xm, 1.0), (x_cold0 + 0.05, 1.0), "#1f77b4")
    arrow((xm, 1.0), (x_cold1 - 0.05, 1.0), "#1f77b4")
    arrow((xA - 0.02, 1.0), (ha * 0.45, 1.6), "#d62728")
    arrow((ha * 0.45, 1.6), (ha / 2, H - 0.05), "#d62728")
    arrow((xB + d + 0.02, 1.0), (W - ha * 0.45, 1.6), "#d62728")
    arrow((W - ha * 0.45, 1.6), (W - ha / 2, H - 0.05), "#d62728")
    # Recirculation path over the rack top (dashed, the problem we study)
    ax.annotate("", xy=(x_cold0 + 0.15, h - 0.15), xytext=(xA + 0.15, h + 0.3),
                arrowprops=dict(arrowstyle="-|>", color="#ff7f0e", ls="--", lw=1.4,
                                connectionstyle="arc3,rad=-0.3"))
    ax.text(xA + d / 2 + 0.3, h + 0.5, "hot-air recirculation\nover the rack", color="#ff7f0e",
            fontsize=8, ha="center")
    # Aisle labels
    ax.text(ha / 2, 0.25, "HOT\naisle", ha="center", fontsize=8, color="#d62728")
    ax.text(W - ha / 2, 0.25, "HOT\naisle", ha="center", fontsize=8, color="#d62728")
    ax.text(xm + 0.32, 0.25, "COLD\naisle", ha="center", fontsize=8, color="#1f77b4")
    ax.text(ha / 2, H + 0.08, "return vent", ha="center", fontsize=7, color="#d62728")
    ax.text(W - ha / 2, H + 0.08, "return vent", ha="center", fontsize=7, color="#d62728")
    ax.text(xm, -0.08, "perforated tiles", ha="center", va="top", fontsize=7, color="#1f77b4")
    ax.set_xlim(-0.2, W + 0.2)
    ax.set_ylim(-P - 0.1, H + 0.35)
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)  -- across the aisles")
    ax.set_ylabel("z (m)  -- height")
    ax.set_title("2D cross-section of the baseline room (middle of the rows)", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def draw_plan(cfg, path):
    """Step 8b: draw the 3D room seen from above (plan view)."""
    room, racks, aisles = cfg["room"], cfg["racks"], cfg["aisles"]
    W, L = room["width_x"], room["length_y"]
    ha, ca, d, w = aisles["hot_aisle_width"], aisles["cold_aisle_width"], racks["depth"], racks["width"]
    n = racks["racks_per_row"]
    row_len = n * w
    y0 = (L - row_len) / 2                       # rows centred along y
    fig, ax = plt.subplots(figsize=(5.2, 5.6))
    ax.add_patch(Rectangle((0, 0), W, L, facecolor="white", edgecolor="k", lw=1.5))
    for x0 in [ha, ha + d + ca]:
        for i in range(n):
            ax.add_patch(Rectangle((x0, y0 + i * w), d, w, facecolor="#9e9e9e", edgecolor="k"))
    # Tiles: 2 across x n along y in the cold aisle
    xc0 = ha + d
    ts = cfg["tiles"]["tile_size"]
    for j in range(cfg["tiles"]["tiles_across_cold_aisle"]):
        for i in range(n):
            ax.add_patch(Rectangle((xc0 + j * ts, y0 + i * w), ts, w,
                                   facecolor="#cfe3f5", edgecolor="#1f77b4", hatch="..", lw=0.6))
    # Cooling units at the two end walls, facing the cold aisle
    cu_w = cfg["cooling_units"]["unit_width"]      # size of each cooling unit
    cu_d = cfg["cooling_units"]["unit_depth"]
    for yy in [0, L - cu_d]:
        ax.add_patch(Rectangle((W / 2 - cu_w / 2, yy), cu_w, cu_d, facecolor="#2ca02c",
                               edgecolor="k", alpha=0.8))
        ax.text(W / 2, yy + cu_d / 2, "cooling unit", ha="center", va="center",
                fontsize=8, color="white", weight="bold")
    ax.text(ha / 2, L / 2, "hot aisle", rotation=90, ha="center", va="center", color="#d62728")
    ax.text(W - ha / 2, L / 2, "hot aisle", rotation=90, ha="center", va="center", color="#d62728")
    ax.text(xc0 + ca / 2, y0 - 0.25, "cold aisle (perforated tiles)", ha="center",
            fontsize=8, color="#1f77b4")
    ax.set_xlim(-0.2, W + 0.2)
    ax.set_ylim(-0.2, L + 0.2)
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)  -- along the rows")
    ax.set_title(f"Plan view: {2 * n} racks, two cooling units", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def latex_sci(x):
    """Write 83118.6 as $8.31\\times10^{4}$ for LaTeX."""
    mantissa, exponent = f"{x:.2e}".split("e")
    return f"${mantissa}\\times10^{{{int(exponent)}}}$"


def write_latex_table(s, path):
    """Step 9b: write the key numbers as a LaTeX table the paper \\input{}s."""
    rows = [
        ("Racks / total IT load", f"{s['number_of_racks']} / {s['total_IT_power_kW']:.0f} kW"),
        ("Airflow per rack", f"{s['rack_volume_flow_m3_s']:.3f} m$^3$/s ({s['rack_volume_flow_CFM']:.0f} CFM)"),
        ("Total cooling-unit airflow", f"{s['cooling_unit_total_flow_m3_s']:.3f} m$^3$/s"),
        ("Flow per perforated tile", f"{s['flow_per_tile_m3_s']:.3f} m$^3$/s ({s['flow_per_tile_CFM']:.0f} CFM)"),
        ("Tile superficial / hole velocity", f"{s['tile_superficial_velocity_m_s']:.2f} / {s['tile_hole_velocity_m_s']:.2f} m/s"),
        ("2D tile velocity", f"{s['tile_velocity_2d_m_s']:.3f} m/s"),
        ("2D rack face velocity", f"{s['rack_face_velocity_2d_m_s']:.3f} m/s"),
        ("Tile pressure drop (56\\,\\% / if 25\\,\\% open)", f"{s['tile_pressure_drop_Pa']:.1f} / {s['tile_pressure_drop_if_25pct_open_Pa']:.1f} Pa"),
        ("Reynolds number, cold aisle", latex_sci(s['Re_cold_aisle'])),
        ("Richardson number, cold aisle (upper bound)", f"{s['Ri_cold_aisle']:.2f}"),
        ("Richardson number, hot aisle (upper bound)", f"{s['Ri_hot_aisle']:.2f}"),
        ("Ideal return temperature", f"{s['ideal_return_temperature_C']:.2f} $^\\circ$C"),
        ("Ideal RTI / bypass fraction", f"{s['ideal_RTI_percent']:.1f}\\,\\% / {s['ideal_bypass_fraction']:.3f}"),
    ]
    lines = ["\\begin{tabular}{ll}", "\\toprule", "Quantity & Value \\\\", "\\midrule"]
    lines += [f"{a} & {b} \\\\" for a, b in rows]
    lines += ["\\bottomrule", "\\end{tabular}"]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_mesh_table(s, path):
    """Step 9c: LaTeX table of candidate meshes (cells and memory estimate)."""
    lines = ["\\begin{tabular}{lrrr}", "\\toprule",
             "Model & Cell size (m) & Cells & Memory est.\\ (GB) \\\\", "\\midrule"]
    for m in s["meshes"]:
        lines.append(f"{m['model']} & {m['cell_size_m']:.3f} & {m['cells']:,} & "
                     f"{m['memory_GB_estimate']:.2f} \\\\".replace(",", "{,}"))
    lines += ["\\bottomrule", "\\end{tabular}"]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    for folder in (OUT_DIR, PAPER_FIG_DIR, PAPER_TAB_DIR):
        folder.mkdir(parents=True, exist_ok=True)

    cfg = load_config()
    setup = compute_setup(cfg)

    # Figures: save in results/ (kept in git) and copy into paper/figures/
    for name, func in [("fig_s1_cross_section.png", draw_cross_section),
                       ("fig_s1_plan_view.png", draw_plan)]:
        func(cfg, OUT_DIR / name)
        shutil.copy(OUT_DIR / name, PAPER_FIG_DIR / name)

    (OUT_DIR / "problem_setup.json").write_text(json.dumps(setup, indent=2))
    write_latex_table(setup, PAPER_TAB_DIR / "tab_s1_setup.tex")
    write_mesh_table(setup, PAPER_TAB_DIR / "tab_s1_meshes.tex")

    # ---- Print a readable summary ------------------------------------------
    print("Baseline room -- derived quantities")
    for key, value in setup.items():
        if key != "meshes":
            print(f"  {key:34s}: {value:.4g}" if isinstance(value, float)
                  else f"  {key:34s}: {value}")
    print("Candidate meshes:")
    for m in setup["meshes"]:
        print(f"  {m['model']}  h = {m['cell_size_m']:.3f} m  cells = {m['cells']:>9,}"
              f"  memory ~ {m['memory_GB_estimate']:.2f} GB  fits laptop: {m['fits_laptop']}")
    print(f"Saved results to {OUT_DIR} and tables/figures to {PROJECT_DIR / 'paper'}")


if __name__ == "__main__":
    main()
