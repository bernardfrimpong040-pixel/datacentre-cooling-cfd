"""
s1_01_laptop_specs.py  --  Stage 1, step 1: read the specs of THIS computer.

Why: before we choose mesh sizes we must know how many CPU cores and how much
memory (RAM) the laptop has. OpenFOAM runs inside WSL2 (a Linux virtual
machine inside Windows), and by default WSL2 may use at most HALF of the
Windows RAM. So the memory that matters is about half of what Windows reports.

What it does:
  1. Reads the CPU name, number of cores, total and free RAM, free disk space.
  2. Checks whether WSL is installed (Windows only).
  3. Works out a safe "mesh budget": the largest number of CFD cells we should
     ask the laptop to handle, using a rule of thumb that Stage 3 will check
     against real measurements.
  4. Saves everything to results/stage1/laptop_specs.json and prints a summary.

Run time: about 2 seconds.

Run from the project folder:   python scripts/s1_01_laptop_specs.py
"""

# ---- Standard-library modules (come with Python, nothing to install) -------
import json          # to save the results in a readable text file
import os            # to count CPU cores and find folders
import platform      # to know which operating system we are on
import shutil        # to measure free disk space
import subprocess    # to run the "wsl" command on Windows
import sys           # to know the Python version
from pathlib import Path  # nicer handling of file paths

# ---- Third-party module (installed with: pip install psutil) ----------------
import psutil        # reads memory and physical core counts on any OS

# ---------------------------------------------------------------------------
# Rule-of-thumb numbers (Stage 3 will replace them with measured values)
# ---------------------------------------------------------------------------
GB = 1024 ** 3                 # bytes in one gigabyte
WSL_MEMORY_SHARE = 0.5         # WSL2 default: up to 50 % of Windows RAM
SAFETY_FACTOR = 0.6            # use only 60 % of WSL memory for one case
GB_PER_MILLION_CELLS = 2.0     # buoyant RANS solver, double precision (rule of thumb)

# Folder where results are saved:  <project>/results/stage1
PROJECT_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = PROJECT_DIR / "results" / "stage1"


def cpu_name():
    """Return a human-readable CPU name, e.g. 'Intel(R) Core(TM) i7-1165G7'."""
    # On Windows the exact name is stored in the registry
    if platform.system() == "Windows":
        try:
            import winreg  # only exists on Windows
            key = winreg.OpenKey(
                winreg.HKEY_LOCAL_MACHINE,
                r"HARDWARE\DESCRIPTION\System\CentralProcessor\0")
            name, _ = winreg.QueryValueEx(key, "ProcessorNameString")
            return name.strip()
        except OSError:
            pass  # fall through to the generic answer below
    # On Linux the name is in /proc/cpuinfo
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.exists():
        for line in cpuinfo.read_text(errors="ignore").splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    # Last resort: whatever Python knows
    return platform.processor() or "unknown"


def wsl_status():
    """Return a short text describing WSL, or 'not Windows'."""
    if platform.system() != "Windows":
        return "not Windows (WSL check skipped)"
    try:
        # "wsl -l -v" lists installed Linux distributions and their WSL version.
        # Its output is UTF-16 text, so we decode it ourselves.
        result = subprocess.run(["wsl.exe", "-l", "-v"], capture_output=True,
                                timeout=30)
        text = result.stdout.decode("utf-16-le", errors="ignore")
        text = text.replace("\x00", "").strip()
        if result.returncode != 0 or not text:
            return "WSL not installed yet (see README, section OpenFOAM install)"
        return text
    except (FileNotFoundError, subprocess.TimeoutExpired):
        return "WSL not installed yet (see README, section OpenFOAM install)"


def wsl_memory_limit_gb():
    """If C:\\Users\\<you>\\.wslconfig sets 'memory=6GB', return 6.0, else None.

    By default WSL2 may use half of the Windows RAM; this file can change that.
    """
    config = Path.home() / ".wslconfig"
    if not config.exists():
        return None
    for line in config.read_text(errors="ignore").splitlines():
        line = line.strip().lower().replace(" ", "")
        if line.startswith("memory=") and line.endswith("gb"):
            try:
                return float(line[len("memory="):-2])
            except ValueError:
                return None
    return None


def main():
    # Make sure the output folder exists
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # ---- 1. Read the hardware ------------------------------------------------
    logical_cores = os.cpu_count() or 1                    # includes hyper-threads
    physical_cores = psutil.cpu_count(logical=False) or logical_cores
    ram_total_gb = psutil.virtual_memory().total / GB
    ram_free_gb = psutil.virtual_memory().available / GB
    disk_free_gb = shutil.disk_usage(PROJECT_DIR).free / GB

    # ---- 2. Mesh budget ------------------------------------------------------
    # Memory WSL2 can use, then the part we allow one CFD case to take
    wsl_ram_gb = WSL_MEMORY_SHARE * ram_total_gb
    limit = wsl_memory_limit_gb()          # a .wslconfig setting overrides the default
    if limit is not None:
        wsl_ram_gb = min(limit, ram_total_gb)
    usable_gb = SAFETY_FACTOR * wsl_ram_gb
    max_cells_million = usable_gb / GB_PER_MILLION_CELLS
    # Leave one physical core free so Windows stays responsive
    solver_cores = max(1, physical_cores - 1)

    specs = {
        "operating_system": f"{platform.system()} {platform.release()}",
        "python_version": sys.version.split()[0],
        "cpu_name": cpu_name(),
        "physical_cores": physical_cores,
        "logical_cores": logical_cores,
        "ram_total_GB": round(ram_total_gb, 1),
        "ram_available_now_GB": round(ram_free_gb, 1),
        "disk_free_GB": round(disk_free_gb, 1),
        "wsl_status": wsl_status(),
        "assumed_wsl_ram_GB": round(wsl_ram_gb, 1),
        "usable_ram_per_case_GB": round(usable_gb, 1),
        "max_cells_million_rule_of_thumb": round(max_cells_million, 2),
        "recommended_solver_cores": solver_cores,
        "rule_of_thumb_note": (f"{GB_PER_MILLION_CELLS} GB per million cells, "
                               f"{int(WSL_MEMORY_SHARE*100)} % of RAM for WSL2, "
                               f"{int(SAFETY_FACTOR*100)} % safety; Stage 3 "
                               "replaces this with measured memory use."),
    }

    # ---- 3. Save and print ---------------------------------------------------
    out_file = OUT_DIR / "laptop_specs.json"
    out_file.write_text(json.dumps(specs, indent=2))

    print("=" * 64)
    print(" LAPTOP SPECS  (paste this block into the chat for Stage 3/4)")
    print("=" * 64)
    for key, value in specs.items():
        print(f" {key:34s}: {value}")
    print("=" * 64)
    # Simple warnings a beginner can act on
    if ram_total_gb < 8:
        print(" WARNING: less than 8 GB RAM -> we will keep to 2D cases and very"
              " coarse 3D meshes.")
    if disk_free_gb < 20:
        print(" WARNING: less than 20 GB free disk. OpenFOAM + results need ~20 GB.")
    print(f" Saved: {out_file}")


# This line means: run main() only when the file is run directly
if __name__ == "__main__":
    main()
