"""
s2_01_boundary_conditions.py  --  Stage 2, step 1: work out every boundary
condition of the 2D server-room model and write them down in one file.

A CFD solver needs, on every edge ("patch") of the domain, a rule for every
unknown field: velocity U, pressure p_rgh, temperature T and the turbulence
fields k, epsilon, omega, nut, alphat. This script:

  1. Reads the room (config/room_baseline.json) and the modelling assumptions
     (config/bc_assumptions.json).
  2. Works out the MASS flow through tiles, rack fronts and rack backs, per
     metre of row (the 2D model is a slice 1 m deep).
  3. Works out the rack heat per metre of row and checks that it heats the
     rack air by exactly the server temperature rise (12 K).
  4. Works out the inlet turbulence values k, epsilon, omega at the tiles and
     rack exhausts from an intensity I and a length scale l.
  5. Writes the full table "patch x field -> OpenFOAM boundary condition" to
     results/stage2/bc_2d_baseline.json (Stage 4 builds the case from it).
  6. Draws the 2D domain with every patch labelled, and writes two LaTeX tables.

Run time: about 3 seconds.
Run from the project folder:   python scripts/s2_01_boundary_conditions.py
"""

import json
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

PROJECT_DIR = Path(__file__).resolve().parent.parent
ROOM_FILE = PROJECT_DIR / "config" / "room_baseline.json"
ASSUMPTIONS_FILE = PROJECT_DIR / "config" / "bc_assumptions.json"
OUT_DIR = PROJECT_DIR / "results" / "stage2"
PAPER_FIG_DIR = PROJECT_DIR / "paper" / "figures"
PAPER_TAB_DIR = PROJECT_DIR / "paper" / "tables"

C_MU = 0.09                       # standard k-epsilon model constant C_mu
R_UNIVERSAL = 8314.462            # universal gas constant, J/(kmol K)
KELVIN = 273.15                   # 0 deg C in kelvin


def air_density(t_celsius, pressure_pa, molar_mass):
    """Ideal-gas law: rho = p / (R_specific * T), with T in kelvin."""
    r_specific = R_UNIVERSAL / molar_mass          # J/(kg K), about 287 for air
    return pressure_pa / (r_specific * (t_celsius + KELVIN))


def inlet_turbulence(u, intensity, length, nu):
    """Turbulence values at an inlet from intensity I and length scale l.

    k       = 1.5 (U I)^2                       turbulent kinetic energy, m^2/s^2
    epsilon = C_mu^(3/4) k^(3/2) / l            dissipation rate, m^2/s^3
    omega   = k^(1/2) / (C_mu^(1/4) l)          specific dissipation rate, 1/s
    nu_t    = C_mu k^2 / epsilon                eddy viscosity, m^2/s
    """
    k = 1.5 * (u * intensity) ** 2
    epsilon = C_MU ** 0.75 * k ** 1.5 / length
    omega = k ** 0.5 / (C_MU ** 0.25 * length)
    nu_t = C_MU * k ** 2 / epsilon
    return {"k": k, "epsilon": epsilon, "omega": omega,
            "nu_t": nu_t, "nu_t_over_nu": nu_t / nu}


def compute_values(room, ass):
    """Steps 2-4: every number the boundary conditions need."""
    racks, tiles, cu, air = room["racks"], room["tiles"], room["cooling_units"], room["air"]
    th, turb = ass["thermo"], ass["inlet_turbulence"]
    depth = ass["mesh_2d"]["depth_m"]
    p0, M = th["operating_pressure_Pa"], th["molar_mass_kg_per_kmol"]
    t_supply = cu["supply_temperature_C"]
    d_t = racks["server_temperature_rise_K"]
    v = {}

    # ---- Step 2: mass flows per metre of row ---------------------------------
    # Mass flow of ONE rack from P = m cp dT (no density needed)
    m_rack = racks["power_per_rack_W"] / (air["cp"] * d_t)
    # A row has 1/width racks per metre, so per metre of row:
    m_row_per_m = m_rack / racks["width"]
    # The 2D slice is `depth` metres deep
    v["rack_mass_flow_per_row_kg_s"] = m_row_per_m * depth
    # Cooling units supply phi times the air of BOTH rows
    v["tile_mass_flow_kg_s"] = cu["airflow_ratio_to_racks"] * 2 * v["rack_mass_flow_per_row_kg_s"]

    # Densities from the ideal-gas law at the supply and exhaust temperatures
    v["rho_supply"] = air_density(t_supply, p0, M)
    v["rho_exhaust"] = air_density(t_supply + d_t, p0, M)
    # Velocities that these mass flows produce
    cold_aisle = room["aisles"]["cold_aisle_width"]
    v["tile_velocity_m_s"] = v["tile_mass_flow_kg_s"] / (v["rho_supply"] * cold_aisle * depth)
    v["rack_exhaust_velocity_m_s"] = v["rack_mass_flow_per_row_kg_s"] / (
        v["rho_exhaust"] * racks["height"] * depth)

    # ---- Step 3: heat per metre of row and the temperature rise it gives -----
    v["rack_heat_per_row_W"] = racks["power_per_rack_W"] / racks["width"] * depth
    v["rack_temperature_rise_check_K"] = v["rack_heat_per_row_W"] / (
        v["rack_mass_flow_per_row_kg_s"] * air["cp"])

    # ---- Step 4: inlet turbulence --------------------------------------------
    nu = th["dynamic_viscosity_Pa_s"] / v["rho_supply"]
    v["tile_turbulence"] = inlet_turbulence(v["tile_velocity_m_s"], turb["tile_intensity"],
                                            turb["tile_length_scale_m"], nu)
    nu_hot = th["dynamic_viscosity_Pa_s"] / v["rho_exhaust"]
    v["rack_turbulence"] = inlet_turbulence(v["rack_exhaust_velocity_m_s"],
                                            turb["rack_exhaust_intensity"],
                                            turb["rack_exhaust_length_scale_m"], nu_hot)
    # Ideal return temperature (Stage 1) -- used for back-flow at the vents
    v["return_temperature_C"] = t_supply + d_t / cu["airflow_ratio_to_racks"]
    return v


def build_bc_table(v, ass):
    """Step 5: patch -> field -> OpenFOAM boundary condition (type + settings)."""
    th, turb = ass["thermo"], ass["inlet_turbulence"]
    k_ = lambda c: round(c + KELVIN, 2)            # deg C -> K, 2 decimals

    # Shorthands for conditions that repeat on many patches
    wall = {
        "U": {"type": "noSlip"},
        "p_rgh": {"type": "fixedFluxPressure"},
        "p": {"type": "calculated"},
        "T": {"type": "zeroGradient", "_why": "adiabatic wall: no heat crosses it"},
        "k": {"type": "kqRWallFunction"},
        "epsilon": {"type": "epsilonWallFunction"},
        "omega": {"type": "omegaWallFunction"},
        "nut": {"type": ass["wall_treatment"]["nut_wall_function"]},
        "alphat": {"type": "compressible::alphatJayatillekeWallFunction",
                   "Prt": th["prandtl_turbulent"]},
    }

    def outflow(t_back_c):
        """Rules for a patch where air LEAVES the room (k, eps, omega, T just flow out)."""
        return {
            "T": {"type": "inletOutlet", "inletValue": k_(t_back_c),
                  "_why": "outflow: T comes from inside; if air ever flows back in it has this T"},
            "k": {"type": "inletOutlet", "inletValue": v["tile_turbulence"]["k"]},
            "epsilon": {"type": "inletOutlet", "inletValue": v["tile_turbulence"]["epsilon"]},
            "omega": {"type": "inletOutlet", "inletValue": v["tile_turbulence"]["omega"]},
            "nut": {"type": "calculated"},
            "alphat": {"type": "calculated"},
            "p": {"type": "calculated"},
        }

    def turbulent_inlet(intensity, length):
        """k, epsilon, omega at an inlet from an intensity and a mixing length."""
        return {
            "k": {"type": "turbulentIntensityKineticEnergyInlet", "intensity": intensity},
            "epsilon": {"type": "turbulentMixingLengthDissipationRateInlet", "mixingLength": length},
            "omega": {"type": "turbulentMixingLengthFrequencyInlet", "mixingLength": length},
            "nut": {"type": "calculated"},
            "alphat": {"type": "calculated"},
            "p": {"type": "calculated"},
        }

    supply_c = ass["_supply_C"]
    table = {}
    # --- Perforated tiles: cold air enters the room at a fixed MASS flow -------
    table["tiles"] = {
        "U": {"type": "flowRateInletVelocity", "massFlowRate": v["tile_mass_flow_kg_s"],
              "rhoInlet": round(v["rho_supply"], 4)},
        "p_rgh": {"type": "fixedFluxPressure"},
        "T": {"type": "fixedValue", "value": k_(supply_c)},
        **turbulent_inlet(turb["tile_intensity"], turb["tile_length_scale_m"]),
    }
    # --- Rack fronts: air LEAVES the room into the servers ---------------------
    for row in ["A", "B"]:
        table[f"rack{row}Front"] = {
            # A NEGATIVE inlet flow rate = air leaves the room, with the SAME
            # speed on every face, like server fans that draw evenly over the
            # rack height. (flowRateOutletVelocity would copy the uneven profile
            # of the room air next to the rack instead.)
            "U": {"type": "flowRateInletVelocity", "massFlowRate": -v["rack_mass_flow_per_row_kg_s"],
                  "rhoInlet": round(v["rho_supply"], 4),
                  "_why": "uniform suction over the rack face; negative = out of the room"},
            "p_rgh": {"type": "fixedFluxPressure"},
            # T: inletOutlet behaves like zeroGradient while air flows out (it
            # always does here) and, unlike zeroGradient, writes the face values
            # to disk, so the check script can read the rack inlet temperatures.
            **outflow(supply_c),
        }
        # --- Rack backs: the same air RE-ENTERS the room, heated by the servers
        table[f"rack{row}Back"] = {
            "U": {"type": "flowRateInletVelocity", "massFlowRate": v["rack_mass_flow_per_row_kg_s"],
                  "rhoInlet": round(v["rho_exhaust"], 4)},
            "p_rgh": {"type": "fixedFluxPressure"},
            "T": {"type": "outletMappedUniformInletHeatAddition",
                  "outletPatch": f"rack{row}Front", "Q": round(v["rack_heat_per_row_W"], 3),
                  "_why": "T_back = (average T at the rack front) + Q / (m_dot cp)"},
            **turbulent_inlet(turb["rack_exhaust_intensity"], turb["rack_exhaust_length_scale_m"]),
        }
    # --- Ceiling return vents: pressure outlets --------------------------------
    for vent in ["returnVentA", "returnVentB"]:
        table[vent] = {
            "U": {"type": "pressureInletOutletVelocity"},
            "p_rgh": {"type": "prghPressure", "p": th["operating_pressure_Pa"]},
            **outflow(v["return_temperature_C"]),
        }
    # --- Solid surfaces --------------------------------------------------------
    for name in ["floor", "ceiling", "sideWalls", "rackTops"]:
        table[name] = dict(wall)
    # --- The two faces of the 1-cell-thick 2D slice ----------------------------
    table["frontAndBack"] = {f: {"type": "empty"} for f in
                             ["U", "p_rgh", "p", "T", "k", "epsilon", "omega", "nut", "alphat"]}
    return table


def draw_bc_diagram(room, path):
    """Step 6a: the 2D domain with every patch coloured and labelled."""
    W, H = room["room"]["width_x"], room["room"]["height_above_floor_z"]
    ha, ca = room["aisles"]["hot_aisle_width"], room["aisles"]["cold_aisle_width"]
    d, h = room["racks"]["depth"], room["racks"]["height"]
    vw = room["return_vents"]["width"]
    xA, xB = ha, ha + d + ca
    fig, ax = plt.subplots(figsize=(8.2, 4.8))
    ax.add_patch(Rectangle((0, 0), W, H, facecolor="white", edgecolor="#555555", lw=2))
    for x0 in (xA, xB):
        ax.add_patch(Rectangle((x0, 0), d, h, facecolor="#d9d9d9", edgecolor="#555555", lw=2))

    def seg(x0, y0, x1, y1, color, lw=5):
        ax.plot([x0, x1], [y0, y1], color=color, lw=lw, solid_capstyle="butt")

    blue, red, orange, green = "#1f77b4", "#d62728", "#ff7f0e", "#2ca02c"
    seg(xA + d, 0, xB, 0, blue)                       # tiles
    seg(xA + d, 0, xA + d, h, green)                  # rack A front
    seg(xB, 0, xB, h, green)                          # rack B front
    seg(xA, 0, xA, h, red)                            # rack A back
    seg(xB + d, 0, xB + d, h, red)                    # rack B back
    for xc in (ha / 2, W - ha / 2):                   # vents
        seg(xc - vw / 2, H, xc + vw / 2, H, orange)
    kw = dict(fontsize=7.5, ha="center", va="center")
    ax.text((xA + d + xB) / 2, -0.32, "tiles\nU: massFlowRate in, T = 18 °C\nk, ε, ω: I = 10 %, l = 0.042 m",
            color=blue, **kw)
    # Labels INSIDE each rack block, so they never overlap the coloured patches
    for x0, row in ((xA, "A"), (xB, "B")):
        ax.text(x0 + d / 2, h / 2,
                f"Rack {row}\n\ngreen = rack{row}Front\nair leaves room,\nuniform suction"
                f"\n\nred = rack{row}Back\nair re-enters,\nT = T̄(front)\n+ Q/(ṁ cp)",
                fontsize=6.8, ha="center", va="center", color="#333333")
    ax.text(ha / 2, H + 0.22, "returnVentA\np_rgh fixed (prghPressure)", color=orange, **kw)
    ax.text(W - ha / 2, H + 0.22, "returnVentB\np_rgh fixed (prghPressure)", color=orange, **kw)
    ax.text(W / 2, H - 0.15, "ceiling, floor, sideWalls, rackTops: no-slip, adiabatic, wall functions",
            color="#555555", **kw)
    ax.text(W / 2, 2.55, "frontAndBack: empty (2D)", color="#555555", **kw)
    ax.set_xlim(-0.2, W + 0.2)
    ax.set_ylim(-0.7, H + 0.5)
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("z (m)")
    ax.set_title("Boundary patches of the 2D model and their conditions", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def write_tables(v, table):
    """Step 6b: two LaTeX tables for the paper."""
    t, r = v["tile_turbulence"], v["rack_turbulence"]
    rows = [
        ("Rack mass flow, per metre of row (each row)", f"{v['rack_mass_flow_per_row_kg_s']:.4f} kg/s"),
        ("Tile mass flow, per metre of row", f"{v['tile_mass_flow_kg_s']:.4f} kg/s"),
        ("Air density at 18 / 30 $^\\circ$C (ideal gas)", f"{v['rho_supply']:.4f} / {v['rho_exhaust']:.4f} kg/m$^3$"),
        ("Tile velocity / rack exhaust velocity", f"{v['tile_velocity_m_s']:.3f} / {v['rack_exhaust_velocity_m_s']:.3f} m/s"),
        ("Rack heat per metre of row, $Q$", f"{v['rack_heat_per_row_W']:.1f} W"),
        ("Check: $Q/(\\dot m c_p)$", f"{v['rack_temperature_rise_check_K']:.4f} K"),
        ("Tile inlet $k$ / $\\varepsilon$ / $\\omega$", f"{t['k']:.3e} / {t['epsilon']:.3e} / {t['omega']:.3f}"),
        ("Tile inlet $\\nu_t/\\nu$", f"{t['nu_t_over_nu']:.0f}"),
        ("Rack exhaust $k$ / $\\varepsilon$ / $\\omega$", f"{r['k']:.3e} / {r['epsilon']:.3e} / {r['omega']:.3f}"),
        ("Rack exhaust $\\nu_t/\\nu$", f"{r['nu_t_over_nu']:.1f}"),
    ]
    lines = ["\\begin{tabular}{ll}", "\\toprule", "Quantity (2D model, 1 m deep) & Value \\\\", "\\midrule"]
    lines += [f"{a} & {b} \\\\" for a, b in rows]
    lines += ["\\bottomrule", "\\end{tabular}"]
    (PAPER_TAB_DIR / "tab_s2_bc_values.tex").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Patch x field matrix with short names (legend in the paper caption)
    short = {"flowRateInletVelocity": "flowRateIn", "flowRateOutletVelocity": "flowRateOut",
             "pressureInletOutletVelocity": "pressureInOut", "fixedFluxPressure": "fixedFlux",
             "outletMappedUniformInletHeatAddition": "mappedHeat", "turbulentIntensityKineticEnergyInlet": "intensity",
             "turbulentMixingLengthDissipationRateInlet": "mixLength", "turbulentMixingLengthFrequencyInlet": "mixLength",
             "kqRWallFunction": "wallFn", "epsilonWallFunction": "wallFn", "omegaWallFunction": "wallFn",
             "nutUSpaldingWallFunction": "Spalding", "compressible::alphatJayatillekeWallFunction": "Jayatilleke",
             "zeroGradient": "zeroGrad", "inletOutlet": "inletOutlet", "calculated": "calc"}
    fields = ["U", "p_rgh", "T", "k", "epsilon", "omega", "nut", "alphat"]
    head = "Patch & $\\mathbf{U}$ & $p_{rgh}$ & $T$ & $k$ & $\\varepsilon$ & $\\omega$ & $\\nu_t$ & $\\alpha_t$ \\\\"
    lines = ["\\begin{tabular}{lllllllll}", "\\toprule", head, "\\midrule"]
    groups = [("tiles", "tiles"), ("rackAFront", "rack fronts"), ("rackABack", "rack backs"),
              ("returnVentA", "return vents"), ("floor", "walls$^\\ast$")]
    for key, label in groups:
        cells = [short.get(table[key][f]["type"], table[key][f]["type"]) for f in fields]
        if table[key]["U"].get("massFlowRate", 0) < 0:      # suction written as a negative inflow
            cells[0] += " ($-$)"
        lines.append(label + " & " + " & ".join(cells) + " \\\\")
    lines += ["\\bottomrule", "\\end{tabular}"]
    (PAPER_TAB_DIR / "tab_s2_bc_types.tex").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    for folder in (OUT_DIR, PAPER_FIG_DIR, PAPER_TAB_DIR):
        folder.mkdir(parents=True, exist_ok=True)
    room = json.loads(ROOM_FILE.read_text(encoding="utf-8"))
    ass = json.loads(ASSUMPTIONS_FILE.read_text(encoding="utf-8"))
    ass["_supply_C"] = room["cooling_units"]["supply_temperature_C"]

    values = compute_values(room, ass)
    table = build_bc_table(values, ass)

    out = {"values": values, "boundary_conditions": table,
           "_note": "Temperatures in the boundary conditions are in kelvin, as OpenFOAM needs."}
    (OUT_DIR / "bc_2d_baseline.json").write_text(json.dumps(out, indent=2))
    draw_bc_diagram(room, OUT_DIR / "fig_s2_bc_diagram.png")
    shutil.copy(OUT_DIR / "fig_s2_bc_diagram.png", PAPER_FIG_DIR / "fig_s2_bc_diagram.png")
    write_tables(values, table)

    print("2D boundary-condition values (per metre of row):")
    for key, val in values.items():
        if isinstance(val, dict):
            print(f"  {key}: " + ", ".join(f"{a} = {b:.4g}" for a, b in val.items()))
        else:
            print(f"  {key:34s}: {val:.6g}")
    print(f"Patches defined: {', '.join(table)}")
    print(f"Saved {OUT_DIR / 'bc_2d_baseline.json'}")


if __name__ == "__main__":
    main()
