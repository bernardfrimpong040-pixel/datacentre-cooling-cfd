"""
check_stage1.py  --  Automatic checks for Stage 1.

Normal use (all checks must PASS):
    python checks/check_stage1.py

Proof that the checks can catch mistakes (every check must FAIL on a
deliberately broken input, so this run ends with "ALL CHECKS CAUGHT THE FAULT"):
    python checks/check_stage1.py --demo-broken

The checks:
  C1  config/room_baseline.json is complete and physically sensible
  C2  the metric formulas give the hand-calculated answers
  C3  the metric functions refuse bad inputs (empty lists, NaN, outlet colder
      than inlet) instead of returning a silently wrong number
  C4  energy balance: the heat the cooling units remove equals the IT power
  C5  every Stage 1 output file (results, figures, LaTeX tables) exists
  C6  every reference cited in the paper is in references.bib, and every
      bib entry is marked as verified and has a DOI or an identifier
  C7  the OpenFOAM smoke test ran and saved a sensible speed
  C8  the laptop-specs file exists and has every field we need

Each check is a function that returns (passed: bool, message: str). The
functions take their inputs as arguments, so the demo can hand them broken
inputs from checks/broken_inputs/.

Developer note: C7 and C8 insist on results from a WINDOWS laptop running
OpenFOAM v26xx (ESI). Only when the environment variable DC_DEV_MACHINE=1 is
set (the assistant's Linux test machine) are other machines accepted. You never
need to set it.

Run time: about 2 seconds.
"""

import importlib.util
import json
import os
import re
import sys
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_DIR / "src"))
sys.path.insert(0, str(PROJECT_DIR / "scripts"))
BROKEN_DIR = PROJECT_DIR / "checks" / "broken_inputs"
RESULTS = PROJECT_DIR / "results" / "stage1"
PAPER = PROJECT_DIR / "paper"


def load_module(path, name):
    """Import a Python file from a path (used to load the BROKEN metrics file)."""
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# =============================================================================
# C1  Configuration file
# =============================================================================
def check_config(config_path):
    cfg = json.loads(Path(config_path).read_text(encoding="utf-8"))
    problems = []
    # (a) every section and key the scripts use must be there
    needed = {
        "room": ["width_x", "length_y", "height_above_floor_z", "plenum_depth"],
        "aisles": ["hot_aisle_width", "cold_aisle_width"],
        "racks": ["racks_per_row", "number_of_rows", "width", "depth", "height",
                  "power_per_rack_W", "server_temperature_rise_K"],
        "tiles": ["tile_size", "open_area_fraction", "tiles_across_cold_aisle"],
        "cooling_units": ["number_of_units", "supply_temperature_C", "airflow_ratio_to_racks",
                          "unit_width", "unit_depth"],
        "return_vents": ["width"],
        "air": ["density", "cp", "kinematic_viscosity", "thermal_expansion_coefficient", "gravity"],
    }
    for section, keys in needed.items():
        for key in keys:
            if key not in cfg.get(section, {}):
                problems.append(f"missing {section}.{key}")
    if problems:
        return False, "; ".join(problems)
    room, aisles, racks = cfg["room"], cfg["aisles"], cfg["racks"]
    tiles, cu = cfg["tiles"], cfg["cooling_units"]
    # (b) all sizes, powers and properties must be positive numbers
    for section in needed:
        for key in needed[section]:
            value = cfg[section][key]
            if not isinstance(value, (int, float)) or value <= 0:
                problems.append(f"{section}.{key} must be a positive number (got {value})")
    if problems:
        return False, "; ".join(problems)
    # (c) layout across x: hot + rack + cold + rack + hot must equal the room width
    total = 2 * aisles["hot_aisle_width"] + 2 * racks["depth"] + aisles["cold_aisle_width"]
    if abs(total - room["width_x"]) > 1e-9:
        problems.append(f"aisles + racks = {total} m but room width = {room['width_x']} m")
    # (d) the cold aisle must be exactly covered by whole tiles
    if abs(tiles["tiles_across_cold_aisle"] * tiles["tile_size"] - aisles["cold_aisle_width"]) > 1e-9:
        problems.append("tiles across the cold aisle do not fill its width")
    # (e) the rows plus the two cooling units must fit along the room
    if racks["racks_per_row"] * racks["width"] + 2 * cu["unit_depth"] > room["length_y"]:
        problems.append("rows plus cooling units are longer than the room")
    # (f) racks must fit under the ceiling
    if racks["height"] >= room["height_above_floor_z"]:
        problems.append("racks are as tall as the room")
    # (g) open-area fraction is a fraction
    if not 0 < tiles["open_area_fraction"] < 1:
        problems.append("tile open_area_fraction must be between 0 and 1")
    # (h) cooling units must supply at least the air the racks draw
    if cu["airflow_ratio_to_racks"] < 1.0:
        problems.append("airflow_ratio_to_racks < 1: racks would starve of cold air")
    # (i) supply temperature should be inside the ASHRAE recommended range
    if not 18.0 <= cu["supply_temperature_C"] <= 27.0:
        problems.append("supply temperature outside the ASHRAE recommended 18-27 C")
    # (j) mesh candidates must be lists of positive cell sizes
    for key in ["cell_sizes_2d_m", "cell_sizes_3d_m"]:
        sizes = cfg.get("mesh_candidates", {}).get(key, [])
        if not sizes or any((not isinstance(h, (int, float))) or h <= 0 for h in sizes):
            problems.append(f"mesh_candidates.{key} must be a list of positive sizes")
    if problems:
        return False, "; ".join(problems)
    return True, "complete; layout adds up; sizes, airflow and supply temperature sensible"


# =============================================================================
# C2  Metric formulas against the hand-worked examples
# =============================================================================
def check_metric_values(metrics_module):
    import s1_03_metrics_worked_example as ex   # the example data and hand answers
    m = metrics_module
    A, B, H = ex.EXAMPLE_A_INLETS, ex.EXAMPLE_B, ex.HAND
    computed = {
        "RCI_HI": m.rci_hi(A),
        "RCI_LO": m.rci_lo(A),
        "dT_equipment": m.mean_equipment_dt(B["t_in"], B["t_out"], B["m_dot"]),
    }
    computed["RTI"] = m.rti(B["t_return"], B["t_supply"], computed["dT_equipment"])
    computed["SHI"], computed["RHI"] = m.shi_rhi(B["t_in"], B["t_out"], B["m_dot"], B["t_supply"])
    computed["bypass"] = m.bypass_fraction(B["t_return"], sum(B["t_out"]) / 3, B["t_supply"])
    bad = [f"{k}: code {v:.6f} vs hand {H[k]:.6f}" for k, v in computed.items()
           if abs(v - H[k]) > 1e-9]
    rec = list(m.recirculation_fraction(B["t_in"], B["t_out"], B["t_supply"]))
    bad += [f"recirculation rack {i+1}" for i, (a, b) in enumerate(zip(rec, H["recirculation"]))
            if abs(a - b) > 1e-9]
    # Physical identity: RHI + SHI must equal 1
    if abs(computed["SHI"] + computed["RHI"] - 1) > 1e-12:
        bad.append("SHI + RHI != 1")
    # A perfect room (every inlet 22 C) must score 100 % on both RCIs
    if abs(m.rci_hi([22.0] * 5) - 100) > 1e-12 or abs(m.rci_lo([22.0] * 5) - 100) > 1e-12:
        bad.append("perfect room does not give RCI = 100 %")
    if bad:
        return False, "; ".join(bad)
    return True, f"{len(computed) + len(rec) + 2} values and identities match the hand working"


# =============================================================================
# C3  Guard rails: bad inputs must be refused
# =============================================================================
def check_guard_rails(metrics_module):
    m = metrics_module
    bad_calls = {
        "rci_hi([])": lambda: m.rci_hi([]),
        "rci_hi([NaN])": lambda: m.rci_hi([20.0, float("nan")]),
        "shi_rhi outlet colder than inlet": lambda: m.shi_rhi([25.0], [20.0], [0.4], 18.0),
        "mean_equipment_dt unequal lengths": lambda: m.mean_equipment_dt([20, 21], [30], [0.4, 0.4]),
        "rti with dT = 0": lambda: m.rti(28.0, 18.0, 0.0),
        "rti with NaN return temperature": lambda: m.rti(float("nan"), 18.0, 12.0),
        "rack_airflow with power 0": lambda: m.rack_airflow(0.0, 12.0),
    }
    accepted = []
    for label, call in bad_calls.items():
        try:
            call()
            accepted.append(label)          # no error raised -> the guard is missing
        except ValueError:
            pass                            # good: the bad input was refused
        except Exception as err:            # refused, but with an unclear crash
            accepted.append(f"{label} (crashed with {type(err).__name__} instead of a clear ValueError)")
    if accepted:
        return False, "these bad inputs were NOT refused: " + "; ".join(accepted)
    return True, f"all {len(bad_calls)} bad inputs refused with a ValueError"


# =============================================================================
# C4  Energy balance of the baseline set-up
# =============================================================================
def check_energy_balance(setup_json, config_path):
    s = json.loads(Path(setup_json).read_text())
    cfg = json.loads(Path(config_path).read_text())
    air, cu = cfg["air"], cfg["cooling_units"]
    # Heat removed by the cooling units = rho * V_cool * cp * (T_return - T_supply)
    q_removed = (air["density"] * s["cooling_unit_total_flow_m3_s"] * air["cp"]
                 * (s["ideal_return_temperature_C"] - cu["supply_temperature_C"]))
    q_it = s["total_IT_power_kW"] * 1000.0
    rel_err = abs(q_removed - q_it) / q_it
    # RTI must also equal 1 / airflow ratio (derived in the paper)
    rti_expected = 100.0 / cu["airflow_ratio_to_racks"]
    if rel_err > 1e-9:
        return False, f"heat removed {q_removed:.1f} W but IT power {q_it:.1f} W (error {rel_err:.2%})"
    if abs(s["ideal_RTI_percent"] - rti_expected) > 1e-9:
        return False, f"ideal RTI {s['ideal_RTI_percent']:.3f} % but 1/ratio = {rti_expected:.3f} %"
    return True, f"heat removed = IT power = {q_it/1000:.1f} kW; ideal RTI = 1/ratio = {rti_expected:.2f} %"


# =============================================================================
# C5  Output files exist and are not empty
# =============================================================================
STAGE1_OUTPUTS = [
    "results/stage1/problem_setup.json",
    "results/stage1/metrics_worked_example.json",
    "results/stage1/fig_s1_cross_section.png",
    "results/stage1/fig_s1_plan_view.png",
    "results/stage1/fig_s1_ashrae_bands.png",
    "paper/figures/fig_s1_cross_section.png",
    "paper/figures/fig_s1_plan_view.png",
    "paper/figures/fig_s1_ashrae_bands.png",
    "paper/tables/tab_s1_setup.tex",
    "paper/tables/tab_s1_meshes.tex",
    "paper/tables/tab_s1_metrics_check.tex",
    "paper/tables/tab_s1_computer.tex",
]


def check_outputs(base_dir):
    missing = [p for p in STAGE1_OUTPUTS
               if not (Path(base_dir) / p).exists() or (Path(base_dir) / p).stat().st_size == 0]
    if missing:
        return False, f"{len(missing)} missing/empty: " + ", ".join(missing[:4]) + (" ..." if len(missing) > 4 else "")
    return True, f"all {len(STAGE1_OUTPUTS)} Stage 1 outputs present"


# =============================================================================
# C6  References: cited keys exist, every entry verified, every entry has an ID
# =============================================================================
def check_references(tex_path, bib_path):
    # The paper/ folder is not on GitHub (see .gitignore). On a fresh copy of the
    # repository there is nothing to check, so the check is skipped, not failed.
    if not Path(tex_path).exists() and not Path(bib_path).exists():
        return True, "SKIPPED: paper/ folder not present (it is kept out of GitHub)"
    tex = Path(tex_path).read_text(encoding="utf-8")
    bib = Path(bib_path).read_text(encoding="utf-8")
    # Keys cited in the paper: \cite{a,b}, \citep{a}, \citet{b} ...
    cited = set()
    for group in re.findall(r"\\(?:no)?cite[a-z]*\*?(?:\[[^\]]*\])*\{([^}]*)\}", tex):
        cited.update(k.strip() for k in group.split(",") if k.strip() not in ("", "*"))
    # Split the bib file into entries; remember the comment lines just above each
    entries = {}
    comment_above = ""
    for chunk in re.split(r"(?=^@)", bib, flags=re.M):
        m = re.match(r"@(\w+)\s*\{\s*([^,\s]+)\s*,", chunk)
        if m:
            entries[m.group(2)] = (comment_above, chunk)
        # The block of comment lines at the very END of this chunk sits just
        # above the NEXT entry, so it belongs to that entry. Walk upwards from
        # the last line and collect lines while they start with "%".
        tail = []
        for line in reversed(chunk.rstrip().splitlines()):
            if line.strip().startswith("%"):
                tail.append(line)
            else:
                break
        comment_above = "\n".join(tail)
    problems = []
    missing = sorted(cited - set(entries))
    if missing:
        problems.append("cited but not in bib: " + ", ".join(missing))
    for key, (comment, body) in entries.items():
        if not re.search(r"%\s*VERIFIED via", comment):
            problems.append(f"{key} has no '% VERIFIED via <source>' line")
        if not re.search(r"\b(doi|isbn|url)\s*=", body, flags=re.I):
            problems.append(f"{key} has no doi/isbn/url field")
    if problems:
        return False, "; ".join(problems[:5]) + (" ..." if len(problems) > 5 else "")
    return True, f"{len(cited)} cited keys found; all {len(entries)} bib entries verified with an identifier"


# =============================================================================
# C7  OpenFOAM smoke test result
# =============================================================================
def check_openfoam_speed(speed_file):
    path = Path(speed_file)
    if not path.exists():
        return False, f"{path.name} not found -- run: bash wsl/s1_openfoam_smoke_test.sh (inside WSL)"
    values = {}
    for line in path.read_text().splitlines():
        if ":" in line:
            k, v = line.split(":", 1)
            values[k.strip()] = v.strip()
    try:
        speed = float(values["microseconds_per_cell_step"])
        courant = float(values["final_max_courant_number"])
    except (KeyError, ValueError):
        return False, "speed file is incomplete"
    # A real laptop needs between ~0.1 and ~100 microseconds per cell per step.
    # (Written as "not (...)" so that NaN, which fails every comparison, also fails.)
    if not (0.1 <= speed <= 100.0):
        return False, f"speed {speed} us/cell/step is not believable"
    if not (courant < 1.0):
        return False, f"Courant number {courant} is not below 1: the test case was unstable"
    version = values.get("openfoam_version", "")
    if not version.startswith("v26") and os.environ.get("DC_DEV_MACHINE") != "1":
        return False, (f"OpenFOAM version '{version}' is not the v26xx release we install -- "
                       "re-run wsl/install_openfoam.sh, then the smoke test")
    return True, f"OpenFOAM {values.get('openfoam_version', '?')}: {speed:.2f} us per cell per step, Co = {courant:.2f}"


# =============================================================================
# C8  Laptop specs
# =============================================================================
def check_specs(specs_file):
    path = Path(specs_file)
    if not path.exists():
        return False, "laptop_specs.json not found -- run: python scripts/s1_01_laptop_specs.py"
    specs = json.loads(path.read_text())
    needed = ["cpu_name", "physical_cores", "ram_total_GB", "disk_free_GB",
              "max_cells_million_rule_of_thumb", "recommended_solver_cores"]
    missing = [k for k in needed if k not in specs]
    if missing:
        return False, "missing fields: " + ", ".join(missing)
    if specs["physical_cores"] < 1 or specs["ram_total_GB"] <= 0:
        return False, "cores or RAM not sensible"
    if (not str(specs.get("operating_system", "")).startswith("Windows")
            and os.environ.get("DC_DEV_MACHINE") != "1"):
        return False, (f"specs are from '{specs.get('operating_system')}', not your Windows "
                       "laptop -- run: python scripts/s1_01_laptop_specs.py")
    return True, (f"{specs['cpu_name']}, {specs['physical_cores']} cores, "
                  f"{specs['ram_total_GB']} GB RAM, budget {specs['max_cells_million_rule_of_thumb']} M cells")


# =============================================================================
# Running the checks
# =============================================================================
def normal_run():
    import dc_metrics
    config = PROJECT_DIR / "config" / "room_baseline.json"
    return [
        ("C1 configuration", lambda: check_config(config)),
        ("C2 metric values", lambda: check_metric_values(dc_metrics)),
        ("C3 guard rails", lambda: check_guard_rails(dc_metrics)),
        ("C4 energy balance", lambda: check_energy_balance(RESULTS / "problem_setup.json", config)),
        ("C5 output files", lambda: check_outputs(PROJECT_DIR)),
        ("C6 references", lambda: check_references(PAPER / "main.tex", PAPER / "references.bib")),
        ("C7 OpenFOAM smoke test", lambda: check_openfoam_speed(RESULTS / "openfoam_speed.txt")),
        ("C8 laptop specs", lambda: check_specs(RESULTS / "laptop_specs.json")),
    ]


def broken_run():
    """The same checks, each fed a deliberately broken input."""
    broken_metrics = load_module(BROKEN_DIR / "broken_metrics.py", "broken_metrics")
    config = PROJECT_DIR / "config" / "room_baseline.json"
    return [
        ("C1 configuration (aisles do not add up)",
         lambda: check_config(BROKEN_DIR / "room_bad_layout.json")),
        ("C2 metric values (RCI divides by n-1)",
         lambda: check_metric_values(broken_metrics)),
        ("C3 guard rails (NaN and empty lists accepted)",
         lambda: check_guard_rails(broken_metrics)),
        ("C4 energy balance (return temperature not updated)",
         lambda: check_energy_balance(BROKEN_DIR / "problem_setup_bad_energy.json", config)),
        ("C5 output files (empty folder)",
         lambda: check_outputs(BROKEN_DIR / "empty_project")),
        ("C6 references (missing key, unverified entry)",
         lambda: check_references(BROKEN_DIR / "main_bad_cite.tex", BROKEN_DIR / "references_bad.bib")),
        ("C7 OpenFOAM smoke test (unstable run)",
         lambda: check_openfoam_speed(BROKEN_DIR / "openfoam_speed_bad.txt")),
        ("C8 laptop specs (fields missing)",
         lambda: check_specs(BROKEN_DIR / "laptop_specs_bad.json")),
    ]


def main():
    demo = "--demo-broken" in sys.argv
    checks = broken_run() if demo else normal_run()
    print("=" * 78)
    print(" STAGE 1 CHECKS" + ("  --  DEMO WITH BROKEN INPUTS (each should FAIL)" if demo else ""))
    print("=" * 78)
    results = []
    for name, func in checks:
        try:
            ok, msg = func()
        except Exception as err:            # a crash counts as a failed check
            ok, msg = False, f"crashed: {type(err).__name__}: {err}"
        results.append(ok)
        print(f" [{'PASS' if ok else 'FAIL'}] {name}\n        {msg}")
    print("=" * 78)
    if demo:
        caught = results.count(False)
        if caught == len(results):
            print(f" ALL CHECKS CAUGHT THE FAULT ({caught}/{len(results)} failed as intended)")
            sys.exit(0)
        print(f" WARNING: {results.count(True)} check(s) did NOT catch their fault")
        sys.exit(1)
    if all(results):
        print(f" ALL {len(results)} CHECKS PASSED")
        sys.exit(0)
    print(f" {results.count(False)} CHECK(S) FAILED -- fix before moving to Stage 2")
    sys.exit(1)


if __name__ == "__main__":
    main()
