"""
s1_04_computer_table.py  --  Stage 1, step 4: put THIS laptop's specs and the
measured OpenFOAM speed into a LaTeX table for the paper, and show how the
speed turns into a run-time estimate.

Run it AFTER:
    python scripts/s1_01_laptop_specs.py          (Windows)
    bash wsl/s1_openfoam_smoke_test.sh            (inside WSL / Ubuntu)

What it does:
  1. Reads results/stage1/laptop_specs.json and results/stage1/openfoam_speed.txt
  2. Estimates run times with the simple rule used in every later stage:

        run time (s) = speed (us per cell per step) x 1e-6 x cells x steps x F

     where F is a "solver cost factor": how much more one step of the real
     solver costs than one step of the simple cavity solver (icoFoam).
     For a buoyant RANS solver we ASSUME F = 4 for now (more equations:
     temperature, k, epsilon or omega). Stage 3 measures F properly.
  3. Writes paper/tables/tab_s1_computer.tex and prints the estimates.

Run time: about 1 second.
"""

import json
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent
RESULTS = PROJECT_DIR / "results" / "stage1"
TABLE = PROJECT_DIR / "paper" / "tables" / "tab_s1_computer.tex"

SOLVER_COST_FACTOR = 4.0      # assumed; replaced by a measured value in Stage 3
STEADY_ITERATIONS = 3000      # typical steady buoyant RANS run (Stage 4 will tell)


def read_speed_file(path):
    """Read 'key : value' lines into a dictionary."""
    values = {}
    for line in path.read_text().splitlines():
        if ":" in line:
            key, value = line.split(":", 1)
            values[key.strip()] = value.strip()
    return values


def latex_safe(text):
    """Escape characters that LaTeX treats as commands (CPU names can contain them).
    The '$' and '\\' in our own math text are left alone."""
    for char in ["&", "%", "#", "_"]:
        text = text.replace(char, "\\" + char)
    return text


def main():
    # Stop with a clear message (not a long error) if an earlier step was skipped
    needed = {"laptop_specs.json": "python scripts\\s1_01_laptop_specs.py",
              "openfoam_speed.txt": "wsl -d Ubuntu-24.04 bash wsl/s1_openfoam_smoke_test.sh",
              "problem_setup.json": "python scripts\\s1_02_problem_setup.py"}
    for name, command in needed.items():
        if not (RESULTS / name).exists():
            print(f"Missing results/stage1/{name}. Run this first:  {command}")
            raise SystemExit(1)
    specs = json.loads((RESULTS / "laptop_specs.json").read_text())
    speed = read_speed_file(RESULTS / "openfoam_speed.txt")
    setup = json.loads((RESULTS / "problem_setup.json").read_text())
    us = float(speed["microseconds_per_cell_step"])

    # ---- Run-time estimates for the candidate meshes (one core) ---------------
    estimates = []
    for m in setup["meshes"]:
        seconds = us * 1e-6 * m["cells"] * STEADY_ITERATIONS * SOLVER_COST_FACTOR
        estimates.append((m["model"], m["cell_size_m"], m["cells"], seconds / 60.0))

    # ---- LaTeX table ------------------------------------------------------------
    rows = [
        ("CPU", specs["cpu_name"]),
        ("Physical / logical cores", f"{specs['physical_cores']} / {specs['logical_cores']}"),
        ("RAM (total)", f"{specs['ram_total_GB']} GB"),
        ("Operating system (where Python ran)", specs["operating_system"]),
        ("OpenFOAM version (smoke test)", speed.get("openfoam_version", "?")),
        ("Measured speed, icoFoam", f"{us:.2f} $\\mu$s per cell per step"),
        ("Mesh budget (rule of thumb)", f"{specs['max_cells_million_rule_of_thumb']} million cells"),
    ]
    lines = ["\\begin{tabular}{ll}", "\\toprule", "Item & Value \\\\", "\\midrule"]
    lines += [f"{a} & {latex_safe(b)} \\\\" for a, b in rows]
    lines += ["\\midrule", "\\multicolumn{2}{l}{\\textit{Estimated steady run time, 1 core "
              f"({STEADY_ITERATIONS} iterations, $F={SOLVER_COST_FACTOR:.0f}$)}}}} \\\\"]
    for model, h, cells, minutes in estimates:
        cells_text = f"{cells:,}".replace(",", "{,}")     # 11{,}250 prints as 11,250
        lines.append(f"{model}, $h={h:.3f}$ m ({cells_text} cells) & {minutes:.0f} min \\\\")
    lines += ["\\bottomrule", "\\end{tabular}"]
    TABLE.parent.mkdir(parents=True, exist_ok=True)
    TABLE.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"Speed: {us:.2f} microseconds per cell per step (icoFoam, 1 core)")
    print(f"Run-time estimates for a steady buoyant RANS case ({STEADY_ITERATIONS} iterations, F = {SOLVER_COST_FACTOR}):")
    for model, h, cells, minutes in estimates:
        print(f"  {model}  h = {h:.3f} m  {cells:>9,} cells  ~ {minutes:7.1f} min on 1 core")
    print("These are first estimates; Stage 3 measures F and the iterations needed.")
    print(f"Saved {TABLE}")


if __name__ == "__main__":
    main()
