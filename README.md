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
| 1 | Literature check, problem set-up, metrics, OpenFOAM installation | **done (this release)** |
| 2 | Theory: governing equations, Boussinesq, turbulence, boundary conditions | next |
| 3 | Validation benchmarks (lid-driven cavity, heated square cavity, turbulent backward-facing step) | |
| 4 | Baseline 2D and 3D room, first videos | |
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
│   └── room_baseline.json     THE room definition (every script reads it)
├── src/
│   └── dc_metrics.py          RCI, RTI, SHI/RHI, ASHRAE bands, mixing estimates
├── scripts/                   numbered in the order you run them
│   ├── s1_01_laptop_specs.py          reads CPU, cores, RAM, disk, WSL
│   ├── s1_02_problem_setup.py         airflows, Re, Ri, meshes, room figures
│   ├── s1_03_metrics_worked_example.py metrics vs hand working
│   └── s1_04_computer_table.py        laptop + OpenFOAM speed -> run-time table
├── wsl/                       run these INSIDE Ubuntu (WSL)
│   ├── install_openfoam.sh            installs OpenFOAM (ESI v2606)
│   └── s1_openfoam_smoke_test.sh      cavity test, measures laptop speed
├── checks/
│   ├── check_stage1.py                8 automatic checks (+ --demo-broken)
│   └── broken_inputs/                 deliberately broken files for the demo
├── results/stage1/            JSON outputs and figures from the scripts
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

## Full command list (Windows Command Prompt or PowerShell)

```
cd "C:\Users\Bernard Frimpong\Desktop\datacentre-cooling-cfd"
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
cd paper
pdflatex main
bibtex main
pdflatex main
pdflatex main
cd ..
git init
git add .
git commit -m "Stage 1: literature, problem set-up, metrics, OpenFOAM install and checks"
git branch -M main
git remote add origin https://github.com/bernardfrimpong040-pixel/datacentre-cooling-cfd.git
git push -u origin main
```

Notes:
* `wsl -d Ubuntu-24.04 bash wsl/...` runs the script inside Ubuntu, starting in
  this same folder. The install line asks for your **Linux** password.
* The install step is needed only once. Next time skip it.
* Before the first push, create an **empty private** repository called
  `datacentre-cooling-cfd` on github.com (no README, no .gitignore). The
  `git init` and `git remote add` lines are needed only the first time; later
  stages use just `git add .`, `git commit -m "..."` and `git push`.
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
