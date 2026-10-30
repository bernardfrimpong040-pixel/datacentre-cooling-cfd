# Hot spots and wasted air: CFD of airflow management in a data-centre server room

An open, reproducible OpenFOAM + Python study of airflow and cooling in a
raised-floor data-centre room: hot-air recirculation, cold-air bypass, the
effect of containment, blanking panels, tile layout, rack power density and a
cooling-unit failure, scored with the industry metrics (RCI, RTI, SHI/RHI)
against the ASHRAE inlet range, and finished with a fast surrogate model that
predicts rack inlet temperatures without rerunning CFD.

Author: Bernard Frimpong (M.S. Applied Mathematics, University of Akron).

---

## Project status

| Stage | Content | Status |
|---|---|---|
| 1 | Literature check, problem set-up, metrics, OpenFOAM installation | done |
| 2 | Theory: governing equations, Boussinesq, turbulence, boundary conditions | done |
| 3 | Validation benchmarks (lid-driven cavity, heated square cavity, turbulent backward-facing step) | **done (this release)** |
| 4 | Baseline 2D and 3D room, first videos | next |
| 5 | Design study (containment, blanking panels, tiles, power, failure), videos | |
| 6 | Surrogate / reduced-order model, sensitivity and uncertainty | |
| 7 | Discussion, journal template, reference check, cover letter, summary PDF | |

---

## Folder layout

```
datacentre-cooling-cfd/
├── README.md                  this file
├── requirements.txt           Python packages
├── .gitignore                 keeps paper/ and heavy CFD output out of GitHub
├── .gitattributes             keeps Linux line endings in the .sh scripts
├── config/
│   ├── room_baseline.json     THE room definition (every script reads it)
│   └── bc_assumptions.json    Stage 2 modelling assumptions (turbulence, thermo, wall treatment)
├── data/benchmarks/           published benchmark values, each file says where it was checked
│   ├── ghia1982_u_vertical_centreline.csv, ghia1982_v_horizontal_centreline.csv
│   ├── devahldavis1983_table5.csv
│   └── driver_seegmiller1985.json
├── src/
│   ├── dc_metrics.py          RCI, RTI, SHI/RHI, ASHRAE bands, mixing estimates
│   └── foam_case.py           writes 2D OpenFOAM cases from Python (mesh, fields, settings) and reads results
├── scripts/                   numbered in the order you run them
│   ├── s1_01_laptop_specs.py          reads CPU, cores, RAM, disk, WSL
│   ├── s1_02_problem_setup.py         airflows, Re, Ri, meshes, room figures
│   ├── s1_03_metrics_worked_example.py metrics vs hand working
│   ├── s1_04_computer_table.py        laptop + OpenFOAM speed -> run-time table
│   ├── s2_01_boundary_conditions.py   every boundary condition of the 2D model
│   ├── s2_02_boussinesq_check.py      Boussinesq error against the ideal-gas law
│   ├── s2_03_yplus_estimate.py        rough first-cell y+ for each mesh
│   ├── s2_04_make_rack_bc_test.py     writes a small OpenFOAM test case
│   ├── s2_05_check_rack_bc_test.py    checks the test case's result
│   ├── s3_01_make_benchmarks.py       writes the 15 validation cases, prints their run times
│   └── s3_02_analyse_benchmarks.py    compares them with the published data, GCI, cost
├── wsl/                       run these INSIDE Ubuntu (WSL)
│   ├── install_openfoam.sh            installs OpenFOAM (ESI v2606)
│   ├── s1_openfoam_smoke_test.sh      cavity test, measures laptop speed
│   ├── s2_run_rack_bc_test.sh         lists OpenFOAM's names, runs the rack/tile test
│   ├── s3_run_benchmarks.sh           runs all Stage 3 cases, 6 at a time
│   └── s3_run_one_case.sh             runs one case, records time, iterations, memory
├── checks/
│   ├── check_stage1.py                8 automatic checks (+ --demo-broken)
│   ├── check_stage2.py                8 more checks (+ --demo-broken)
│   ├── check_stage3.py                8 more checks (+ --demo-broken)
│   └── broken_inputs/                 deliberately broken files (stage2/, stage3/)
├── cases/
│   ├── s2_rack_bc_test/               OpenFOAM input files written by s2_04
│   └── s3_*/                          the 15 benchmark cases written by s3_01
├── results/stage1/, stage2/, stage3/  JSON outputs, figures and test results
│   └── stage3/runs/<case>/            final fields + run_stats.txt of each benchmark run
├── notes/                     development notes (stage3_development_runs.md: evidence for 3 statements in the paper)
├── supplementary/videos/      MP4 animations + caption files (from Stage 4)
└── paper/                     LaTeX (NOT pushed to GitHub)
    ├── main.tex, references.bib, reference_check_log.md
    ├── figures/  tables/      written by the scripts
    └── main.pdf
```

---

## What each Stage 1 script does (and how long it takes)

| Script | What it does | Run time |
|---|---|---|
| `scripts/s1_01_laptop_specs.py` | Reads CPU name, cores, RAM, disk and WSL status; works out a safe mesh budget. **Paste its printed block into the chat** so later run times are based on your laptop. | ~2 s |
| `scripts/s1_02_problem_setup.py` | From rack power to airflow (P = m cp dT), tile and rack velocities, Reynolds and Richardson numbers, ideal return temperature and RTI, candidate mesh sizes; draws the room. | ~3 s |
| `scripts/s1_03_metrics_worked_example.py` | Computes every metric on two small examples worked by hand in the paper and confirms they match. Stops with an error if not. | ~2 s |
| `wsl/install_openfoam.sh` | Installs OpenFOAM v2606 from the official OpenCFD repository, plus ffmpeg for videos. One time only. | 5–20 min (download) |
| `wsl/s1_openfoam_smoke_test.sh` | Builds a 10,000-cell lid-driven cavity from scratch, runs 200 steps, measures your speed in µs per cell per step. | 10–30 s |
| `scripts/s1_04_computer_table.py` | Turns your specs and speed into the paper's computer table and first run-time estimates. | ~1 s |
| `checks/check_stage1.py` | 8 checks, all must PASS. With `--demo-broken`, each check is fed a broken input and must FAIL. | ~2 s |

## What each Stage 2 script does (and how long it takes)

| Script | What it does | Run time |
|---|---|---|
| `scripts/s2_01_boundary_conditions.py` | Mass flows, rack heat per metre of row, inlet k/epsilon/omega; writes the full patch x field table of OpenFOAM boundary conditions (`results/stage2/bc_2d_baseline.json`), the patch diagram and two LaTeX tables. | ~3 s |
| `scripts/s2_02_boussinesq_check.py` | Compares the Boussinesq density with the ideal-gas law from 15 to 35 C and confirms the error formulas -x^2 and x. | ~2 s |
| `scripts/s2_03_yplus_estimate.py` | Rough first-cell y+ for the 1, 2 and 4 cm meshes, to choose the wall function. | ~2 s |
| `scripts/s2_04_make_rack_bc_test.py` | Writes a small OpenFOAM case (one rack, 5,250 cells, transient solver, 120 s of simulated time) into `cases/s2_rack_bc_test`, using exactly the boundary conditions above. Close any ParaView/Explorer window showing that folder first. | ~1 s |
| `wsl/s2_run_rack_bc_test.sh` | Inside Ubuntu: deletes old results, checks that your OpenFOAM knows every name we use, then runs the test case with buoyantPimpleFoam and copies back the fields written every 2 s from 60 s to 120 s. | ~1-2 min |
| `scripts/s2_05_check_rack_bc_test.py` | Time-averages the 60-120 s results and checks: rack mass balance, 12 K rack rise, room mass balance, and energy balance (rack heat minus the work of lifting the air). | ~1 s |
| `checks/check_stage2.py` | 8 checks, all must PASS (C8 also re-runs Stage 1 checks). With `--demo-broken` each must FAIL. | ~3 s |

## What each Stage 3 script does (and how long it takes)

| Script | What it does | Run time |
|---|---|---|
| `scripts/s3_01_make_benchmarks.py` | Writes 15 OpenFOAM cases into `cases/`: lid-driven cavity (Re 100, 1000; 32²–128²), heated square cavity (Ra 10⁴–10⁶, ideal gas and Boussinesq), turbulent backward-facing step (3 meshes, 3 turbulence models). Prints each case's estimated run time on your laptop. | ~2 s |
| `wsl/s3_run_benchmarks.sh` | Inside Ubuntu: runs all 15 cases, 6 at a time (one core each), longest first; records wall time, iterations, convergence and peak memory; copies the final fields to `results/stage3/runs/`. | **about 20–30 min** (longest single case ~18 min) |
| `scripts/s3_02_analyse_benchmarks.py` | Compares every run with Ghia et al. (1982), de Vahl Davis (1983) and Driver & Seegmiller (1985); grid convergence index; measured µs per cell per iteration and memory; writes 3 figures, 5 LaTeX tables and `results/stage3/benchmark_summary.json`. | ~10 s |
| `checks/check_stage3.py` | 8 checks, all must PASS (C8 also re-runs the Stage 1 and 2 checks). With `--demo-broken` each must FAIL. | ~5 s |

---

## Prerequisites on Windows (one time)

* **Python 3.13** from python.org, with the `py` launcher ticked during install
  (check: `py -3.13 --version`).
* **Git for Windows** (check: `git --version`). Once only:
  `git config --global user.name "Bernard Frimpong"` and
  `git config --global user.email "<the email of your GitHub account>"`.
  The first `git push` opens a browser window to sign in to GitHub.
* **MiKTeX** (or TeX Live) for `pdflatex` and `bibtex` (check: `pdflatex --version`).
  Overleaf works too: upload the `paper` folder.
* If you use **PowerShell** and `.venv\Scripts\activate` is refused, run once:
  `Set-ExecutionPolicy -Scope CurrentUser RemoteSigned` (or use Command Prompt).
* Do not edit the `.sh` files in Notepad: Windows line endings break them in Ubuntu.
  (If it ever happens, run `wsl -d Ubuntu-24.04 sed -i 's/\r$//' wsl/*.sh`.)

## One-time set-up of WSL2 and Ubuntu (skip if already done)

1. Right-click **Start → Terminal (Admin)** (or PowerShell as Administrator).
2. See the exact distribution names: `wsl --list --online`
3. Install Ubuntu 24.04: `wsl --install -d Ubuntu-24.04`
4. **Restart Windows** when asked. Ubuntu opens and asks for a new Linux
   username and password (the password is needed for `sudo`; typing shows
   nothing, that is normal).
5. Optional: if your laptop has 8 GB RAM or less, let WSL use more memory by
   creating `C:\Users\Bernard Frimpong\.wslconfig` containing:
   ```
   [wsl2]
   memory=6GB
   ```
   then run `wsl --shutdown` once.

Needs Windows 10 version 2004 (build 19041) or later, or Windows 11.

**ParaView** (for looking at results, from Stage 3): install the Windows
version from paraview.org. OpenFOAM cases live inside Ubuntu at
`\\wsl.localhost\Ubuntu-24.04\home\<your-linux-user>\dc_cfd_runs\`; open the
empty `case.foam` file in each case folder. Keep cases on the Linux side (not
on C:), which is also much faster for OpenFOAM.

---

## Full command list (Windows PowerShell or Command Prompt)

Stage 3 (Stages 1 and 2 are already done on this laptop):

```
cd "C:\Users\Bernard Frimpong\Desktop\PUBLICATIONS ARTICLES\datacentre-cooling-cfd"
.venv\Scripts\activate
pip install -r requirements.txt
python scripts\s3_01_make_benchmarks.py
wsl -d Ubuntu-24.04 bash wsl/s3_run_benchmarks.sh
python scripts\s3_02_analyse_benchmarks.py
python checks\check_stage3.py
python checks\check_stage3.py --demo-broken
cd paper
pdflatex main
bibtex main
pdflatex main
pdflatex main
cd ..
git add .
git commit -m "Stage 3: validation benchmarks, grid convergence, measured run costs and checks"
git push
```

* The `wsl ... s3_run_benchmarks.sh` line takes **about 20–30 minutes** and keeps 6 cores
  busy; leave the laptop plugged in and awake. It prints one line per finished case.
  To use fewer cores: `wsl -d Ubuntu-24.04 bash -c "N=3 bash wsl/s3_run_benchmarks.sh"`
  (then about 25–35 min).
* To re-run only some cases, add part of their name, e.g.
  `wsl -d Ubuntu-24.04 bash wsl/s3_run_benchmarks.sh heated`.
* To look at a benchmark in ParaView, open
  `\\wsl.localhost\Ubuntu-24.04\home\<your-linux-user>\dc_cfd_runs\s3_heated_Ra1e5_n128\case.foam`.

Stage 2 commands (for reference; already done):

```
python scripts\s2_01_boundary_conditions.py
python scripts\s2_02_boussinesq_check.py
python scripts\s2_03_yplus_estimate.py
python scripts\s2_04_make_rack_bc_test.py
wsl -d Ubuntu-24.04 bash wsl/s2_run_rack_bc_test.sh
python scripts\s2_05_check_rack_bc_test.py
python checks\check_stage2.py
```

Stage 1 commands (first time on a new machine):

```
cd "C:\Users\Bernard Frimpong\Desktop\PUBLICATIONS ARTICLES\datacentre-cooling-cfd"
py -3.13 -m venv .venv
.venv\Scripts\activate
python -m pip install --upgrade pip
pip install -r requirements.txt
python scripts\s1_01_laptop_specs.py
python scripts\s1_02_problem_setup.py
python scripts\s1_03_metrics_worked_example.py
wsl -d Ubuntu-24.04 bash wsl/install_openfoam.sh
wsl -d Ubuntu-24.04 bash wsl/s1_openfoam_smoke_test.sh
python scripts\s1_04_computer_table.py
python checks\check_stage1.py
python checks\check_stage1.py --demo-broken
```

Notes:
* `wsl -d Ubuntu-24.04 bash wsl/...` runs the script inside Ubuntu, starting in
  this same folder. The install line asks for your **Linux** password.
* The install step is needed only once.
* The GitHub repository `datacentre-cooling-cfd` (private) already exists and is
  linked, so each stage only needs `git add .`, `git commit -m "..."` and `git push`.
* To look at the rack test in ParaView, open
  `\\wsl.localhost\Ubuntu-24.04\home\<your-linux-user>\dc_cfd_runs\s2_rack_bc_test\case.foam`.
* `paper/` is in `.gitignore`, so the paper never goes to GitHub.

---

## Checks

`python checks\check_stage1.py` must end with `ALL 8 CHECKS PASSED`:

* C1 the room file is complete and adds up (aisles + racks = room width, etc.)
* C2 metric code equals the hand working in the paper
* C3 metric code refuses bad inputs (empty lists, NaN, outlet colder than inlet)
* C4 energy balance: heat removed by cooling units = IT power; RTI = 1/airflow ratio
* C5 all Stage 1 output files exist
* C6 every citation is in the bib file, and every bib entry has a `% VERIFIED via` line and a
  DOI/ISBN/URL (skipped on a GitHub copy, which has no `paper/` folder)
* C7 the OpenFOAM smoke test ran stably (Courant number < 1) with a believable speed, on OpenFOAM v26xx
* C8 the laptop-specs file is complete and comes from Windows

The zip does NOT contain `results/stage1/laptop_specs.json` or `openfoam_speed.txt`:
they must come from YOUR laptop, so C7 and C8 fail until you run `s1_01` and the
smoke test. The PDF's computer table (Table 4) shows the development machine until
you run `s1_04`.

`python checks\check_stage1.py --demo-broken` must end with
`ALL CHECKS CAUGHT THE FAULT (8/8 failed as intended)`: each check is handed a
deliberately broken file from `checks/broken_inputs/` (a wrong RCI formula,
a room that does not add up, a fake citation, an unstable run, ...).

---

### Stage 2 checks

`python checks\check_stage2.py` must end with `ALL 8 CHECKS PASSED`:

* C1 all 12 patches have a known OpenFOAM condition for all 9 fields
* C2 tiles supply 1.10 x the air of both rack rows; each rack returns what it takes
* C3 the rack heat Q gives exactly the 12 K rise; each rack back is mapped to its own front
* C4 inlet k, epsilon, omega follow their formulas; nu_t/nu is sensible
* C5 Boussinesq error formulas match the numbers; errors are small (< 0.14 % density, < 3.7 % buoyancy)
* C6 the wall function suits the estimated y+ (Spalding wherever y+ < 30)
* C7 your OpenFOAM v26xx knows every name we use, and the rack/tile test passed
* C8 all Stage 2 outputs exist, all references verified, and Stage 1 checks still pass

### Stage 3 checks

`python checks\check_stage3.py` must end with `ALL 8 CHECKS PASSED`:

* C1 the typed-in benchmark tables are complete and agree with 9 spot values typed a second time
* C2 all 15 runs converged with OpenFOAM v26xx; OpenFOAM's cell counts match the Python reader
* C3 lid-driven cavity within 0.01 (RMS, units of lid speed) of Ghia et al. on the finest meshes
* C4 heated cavity within 1 % of de Vahl Davis (2 % at Ra 10⁶); hot and cold walls balance;
  hot-side speed-up no larger than twice the Stage 2 estimate; ideal gas = Boussinesq
* C5 step: realizable k-epsilon (fine mesh) within 5 % of the measured 6.26 step heights
* C6 every grid convergence index recomputed independently and matches; convergence monotonic, 0.5 ≤ p ≤ 4, GCI below 5 %
* C7 the analysis tools give exact answers on made-up test inputs
* C8 all Stage 3 outputs exist, all references verified, Stage 1 and 2 checks still pass

## Target journal (free route, no fees)

* **Primary:** Applied Thermal Engineering (Elsevier) — subscription route has
  no publication charge; accepts supplementary MP4 video; elsarticle LaTeX.
* **Backup 1:** ASME Journal of Electronic Packaging — no fees for a standard
  paper; recent data-centre thermal-management special issues; accepts video.
* **Backup 2:** Energy and Buildings (Elsevier) — scope names data centres;
  prefers work linked to measurements, so our published-data comparison matters.

---

## Reproducibility and honesty rules for this project

* Every reference is checked before it is cited: on the publisher page where it could
  be opened, otherwise on bibliographic index records; the source of each check and the
  entries still to re-check before submission are in `paper/reference_check_log.md`.
  Check C6 enforces that nothing unchecked is cited.
* Every figure and video comes from our own simulations and scripts.
* AI assistance (Claude, Anthropic) is declared in the paper's AI-use statement.
