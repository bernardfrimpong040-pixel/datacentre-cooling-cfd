# Hot Spots and Wasted Air: Tracer-Based CFD of Recirculation and Bypass in a Raised-Floor Data Center

This is the title of the paper (`paper/journal/jep_manuscript_v2.tex`), of its Supplementary Document
(`paper/main.tex`) and of the plain-language guides (`paper/journal/plain_guide.tex`, `plain_language_summary.tex`).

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
| 3 | Validation benchmarks (lid-driven cavity, heated square cavity, turbulent backward-facing step) | done |
| 4 | Baseline 2D and 3D room, first videos | done |
| 4b | Comparison with a measured data centre (Kuzay et al. 2022 open dataset), video V4 | done |
| 5a | Design study, part 1: airflow ratio, containment, blanking panels, a hot rack; tracer-measured recirculation and bypass; videos V5-V6 | done |
| 5b | Design study, part 2: tile layouts and jets, cooling-unit failure (transient, video V7), three cases with the SST model, lumped racks in the measured room | done |
| 6 | Fast model of the rack inlets from the CFD's averaged flows, sensitivity (Sobol') and uncertainty; laptop results of Stages 4-5a in the paper, compared with the development machine | done |
| 7 | Gap statement re-checked, every DOI re-checked, discussion; manuscript for the ASME Journal of Electronic Packaging (asmejour class, numbers written from the results), cover letter, TIFF figures | **done (this release)** |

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
│   ├── bc_assumptions.json    Stage 2 modelling assumptions (turbulence, thermo, wall treatment)
│   └── kuzay_room.json        Stage 4b: our simplified model of the measured room (each number's source)
├── data/benchmarks/           published benchmark values, each file says where it was checked
│   ├── ghia1982_u_vertical_centreline.csv, ghia1982_v_horizontal_centreline.csv
│   ├── devahldavis1983_table5.csv
│   └── driver_seegmiller1985.json
├── data/kuzay2022/            Stage 4b: the measured data centre (CC BY 4.0; see its README.md)
│   ├── raw/                   their sensor logs, layout and cooler files, copied unchanged
│   └── measured_exhaust_rack3.csv, measured_cooler.csv   our 2-hour means (made by s4b_01)
├── src/
│   ├── dc_metrics.py          RCI, RTI, SHI/RHI, ASHRAE bands, mixing estimates
│   ├── foam_case.py           writes 2D and 3D OpenFOAM cases from Python (mesh, fields, settings), reads results
│   ├── room_frames.py         reads the saved room frames; rack inlet bands, return temperature, flows
│   └── polymesh.py            cell centres of the mesh OpenFOAM built (to check our cell order)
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
│   ├── s3_02_analyse_benchmarks.py    compares them with the published data, GCI, cost
│   ├── s4_01_make_room_cases.py       writes the 12 room cases (2D and 3D), prints their run times
│   ├── s4_02_analyse_room.py          time averages, metrics, checks, mesh study, figures, tables
│   ├── s4_03_make_videos.py           videos V1-V3 (MP4) with caption files
│   ├── s4b_01_kuzay_measurements.py   2-hour means of the measured exhaust and cooler logs
│   ├── s4b_02_kuzay_geometry.py       (optional) re-reads the room geometry from their 118 MB mesh archive
│   ├── s4b_03_make_kuzay_cases.py     writes the 6 cases of the measured room, prints their run times
│   ├── s4b_04_analyse_kuzay.py        model vs measurement, door, mesh, model; figures, tables
│   ├── s4b_05_make_video.py           video V4 (door open vs closed) with caption file
│   ├── s5a_01_make_design_cases.py    writes the 11 design-study cases, prints their run times
│   ├── s5a_02_tracer.py               recirculation and bypass measured with a tracer on the averaged flow
│   ├── s5a_03_analyse_design.py       metrics, checks, repeatability; figures and tables
│   ├── s5a_04_make_videos.py          videos V5 (containment) and V6 (blanking panels) with captions
│   ├── s5b_01_make_cases.py           writes the 11 Stage 5b cases (tiles, SST, failure, lumped racks)
│   ├── s5b_02_tracer.py               the Stage 5a tracer for the steady Stage 5b room cases
│   ├── s5b_03_analyse.py              tiles, SST, failure time series, lumped racks; figures and tables
│   ├── s5b_04_make_video.py           video V7 (cooling-unit failure) with caption
│   ├── s5b_05_compare_machines.py     your results against the development machine's (table tab_repro)
│   ├── s6_01_influence.py             one tracer per rack: the influence tables of every steady case
│   ├── s6_02_surrogate.py             the fast model; reproduction, leave-one-out and hot-rack tests
│   ├── s6_03_uncertainty.py           Sobol' indices and the chance of an inlet above 27 C
│   ├── s7_01_journal_numbers.py       every number of the journal manuscript, written from the results
│   └── s7_02_export_figures.py        the manuscript's figures as TIFF (ASME production format)
├── wsl/                       run these INSIDE Ubuntu (WSL)
│   ├── install_openfoam.sh            installs OpenFOAM (ESI v2606)
│   ├── s1_openfoam_smoke_test.sh      cavity test, measures laptop speed
│   ├── s2_run_rack_bc_test.sh         lists OpenFOAM's names, runs the rack/tile test
│   ├── s3_run_benchmarks.sh           runs all Stage 3 cases, 6 at a time
│   ├── s3_run_one_case.sh             runs one case, records time, iterations, memory
│   ├── s4_run_room.sh                 runs one room case (serial or parallel), saves frames
│   ├── s4_run_room_cases.sh           runs all 2D room cases, 6 at a time
│   ├── s4_speedup.sh                  times the 3D room on 1, 2, 4, 6, 8 cores
│   ├── s4b_run_kuzay_cases.sh         runs the 6 Stage 4b cases, 2 at a time
│   ├── s5a_run_design_cases.sh        runs the 11 Stage 5a cases, 2 at a time
│   ├── s5b_run_cases.sh               runs the 11 Stage 5b cases (failure cases last, from Stage 5a end states)
│   ├── s5b_start_from_run.py          copies the final fields of a Stage 5a run into a failure case
│   └── s4_collect_frames.py           runs beside the solver: keeps T, U every 0.5-2 s, deletes the rest
├── checks/
│   ├── check_stage1.py                8 automatic checks (+ --demo-broken)
│   ├── check_stage2.py                8 more checks (+ --demo-broken)
│   ├── check_stage3.py                8 more checks (+ --demo-broken)
│   ├── check_stage4.py                8 more checks (+ --demo-broken)
│   ├── check_stage4b.py               8 more checks (+ --demo-broken)
│   ├── check_stage5a.py               8 more checks (+ --demo-broken)
│   ├── check_stage5b.py               8 more checks (+ --demo-broken)
│   ├── check_stage6.py                8 more checks (+ --demo-broken)
│   ├── check_stage7.py                8 more checks on the manuscript (+ --demo-broken)
│   └── broken_inputs/                 deliberately broken files (stage2/ ... stage7/)
├── cases/
│   ├── s2_rack_bc_test/               OpenFOAM input files written by s2_04
│   ├── s3_*/                          the 15 benchmark cases written by s3_01
│   ├── s4_*/                          the 12 room cases written by s4_01
│   ├── s4b_*/                         the 6 cases of the measured room written by s4b_03
│   ├── s5a_*/                         the 11 design-study cases written by s5a_01
│   └── s5b_*/                         the 11 Stage 5b cases written by s5b_01
├── results/stage1/, stage2/, stage3/  JSON outputs, figures and test results
│   ├── stage3/runs/<case>/            final fields + run_stats.txt of each benchmark run
│   ├── stage4/runs/<case>/frames/     saved time frames of each room run (large; not in git)
│   ├── stage4b/runs/<case>/frames/    the same for the measured room
│   ├── stage5a/runs/<case>/           frames, window averages of phi and nut, OpenFOAM mesh copy; tracer/ results
│   └── stage5b/runs/<case>/           the same for Stage 5b (failure runs: one frame per second, no averages)
├── notes/                     development notes (evidence for statements in the paper; stage4b: expectations written before the runs)
├── supplementary/videos/      V1-V6: MP4 videos + caption files (what we wanted / expected / got)
└── paper/                     LaTeX (NOT pushed to GitHub)
    ├── main.tex, references.bib, reference_check_log.md   the Supplementary Document (technical appendix of the paper)
    ├── figures/  tables/      written by the scripts
    ├── main.pdf
    └── journal/               the submission to the ASME Journal of Electronic Packaging
        ├── jep_manuscript_v2.tex  manuscript TO SUBMIT (asmejour class, line numbers); every result is a \n... command
        ├── jep_manuscript.tex     version 1 (also says which computer produced which results)
        ├── numbers.tex, tab_j_*.tex   written by scripts/s7_01_journal_numbers.py -- never edit by hand
        ├── cover_letter_v2.tex    cover letter for version 2 (cover_letter.tex goes with version 1)
        └── figures_tiff/          written by scripts/s7_02_export_figures.py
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

## What each Stage 4 script does (and how long it takes)

| Script | What it does | Run time |
|---|---|---|
| `scripts/s4_01_make_room_cases.py` | Writes the 12 room cases into `cases/`: the 2D cross-section on 5, 2.5 and 1.25 cm meshes, three other turbulence models, two inlet-turbulence variants, two averaging-window tests, the 3D room (10 cm) and a short 3D speed-up case. **Prints the estimated run time of every case on your laptop.** | ~2 s |
| `wsl/s4_speedup.sh` | Runs the same 10-second 3D case on 1, 2, 4, 6 and 8 cores, one after the other, to measure the parallel speed-up. Close other heavy programs first. | **about 4 min** |
| `wsl/s4_run_room_cases.sh` | Runs the 10 2D cases, 6 at a time (the 1.25 cm mesh on 4 cores, the rest on 1), longest first. Beside each solver, `s4_collect_frames.py` keeps T and U every 0.5-2 s of simulated time and deletes OpenFOAM's big folders. | **about 80-100 min** (the 1.25 cm case sets the pace) |
| `wsl/s4_run_room.sh` | Runs ONE case; used above, and directly for the 3D room on 6 cores. | 3D room: **about 15 min** |
| `scripts/s4_02_analyse_room.py` | Time averages over 250-500 s with batch-means uncertainty; conservation checks; RCI, RTI, SHI, bypass, recirculation; first-cell y+; mesh study (GCI); speed-up; 6 figures, 3 LaTeX tables and `results/stage4/room_summary.json`. | ~1-2 min |
| `scripts/s4_03_make_videos.py` | Videos V1 (2D tiles), V2 (3D end racks), V3 (3D row ends) as MP4 in `supplementary/videos/`, each with a caption file: what we wanted to see, what we expected and why, what we got. | ~2-5 min |
| `checks/check_stage4.py` | 8 checks, all must PASS (C8 also re-runs Stage 1-3 checks). With `--demo-broken` each must FAIL with the expected message. | ~10 s |

## What each Stage 5a script does (and how long it takes)

| Script | What it does | Run time |
|---|---|---|
| `scripts/s5a_01_make_design_cases.py` | Writes the 11 design-study cases (the Stage 4 3D room with one change each: airflow ratio 0.8-1.3, cold- and hot-aisle containment at 1.10 and 0.9, missing blanking panels, one 15 kW rack). **Prints the estimated run time of every case on your laptop.** | ~2 s |
| `wsl/s5a_run_design_cases.sh` | Runs the 11 cases, 2 at a time on 6 cores each. Beside each solver the collector keeps the frames AND adds up the window averages of the face mass fluxes and the turbulent viscosity (for the tracer). | **about 2-2.5 hours** |
| `scripts/s5a_02_tracer.py` | Solves the exhaust tracer on each run's averaged flow (scipy): recirculation at every rack inlet, bypass at the grilles, and a check that the averaged flow carries heat correctly. | ~1-2 min per run (~15-20 min in all) |
| `scripts/s5a_03_analyse_design.py` | Time averages, metrics, conservation, settling and repeatability checks; 6 figures, 3 LaTeX tables and `results/stage5a/design_summary.json`. | ~2-4 min |
| `scripts/s5a_04_make_videos.py` | Videos V5 (containment at 10 % too little air) and V6 (missing blanking panels) with caption files. | ~2-4 min |
| `checks/check_stage5a.py` | 8 checks, all must PASS (C8 also re-runs Stage 4b checks C1 and C8). With `--demo-broken` each must FAIL with the expected message. | ~30 s |

## What each Stage 4b script does (and how long it takes)

| Script | What it does | Run time |
|---|---|---|
| `scripts/s4b_01_kuzay_measurements.py` | Reads the raw sensor logs of Kuzay et al. (2022) in `data/kuzay2022/raw/` and writes the 2-hour means, standard deviations and batch-means errors of the 12 exhaust sensors and the cooler's readings, for the door open and closed. | ~1 s |
| `scripts/s4b_02_kuzay_geometry.py` | **Optional.** Re-reads the room geometry from the authors' 118 MB mesh archive (download `experimentalScenarios.tar.xz` from Zenodo 10.5281/zenodo.7035829 and extract it first). Its result is already in `results/stage4b/kuzay_geometry_extracted.json`, so you can skip it. | ~2-3 min |
| `scripts/s4b_03_make_kuzay_cases.py` | Writes the 6 cases of the measured room into `cases/`: door open and closed on 10 cm and 5 cm meshes, SST on 10 cm, and an 800 s window test. **Prints the estimated run time of every case on your laptop.** | ~2 s |
| `wsl/s4b_run_kuzay_cases.sh` | Runs the 6 cases, 2 at a time (the 5 cm cases on 6 cores each, the rest on 2), longest first, with the Stage 4 run script. | **about 1.5-2 hours** |
| `scripts/s4b_04_analyse_kuzay.py` | Samples the model where the sensors are, averages over 150-300 s, checks conservation, compares with the measurements (bias, RMS, shape, relative to the return), the door, the meshes and the turbulence models; 3 figures, 3 LaTeX tables and `results/stage4b/kuzay_summary.json`. | ~10-30 s |
| `scripts/s4b_05_make_video.py` | Video V4 (section through rack 3, door open and closed side by side) with its caption file. | ~1 min |
| `checks/check_stage4b.py` | 8 checks, all must PASS (C8 also re-runs Stage 4 checks C1 and C8). With `--demo-broken` each must FAIL with the expected message. | ~20 s |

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

## What each Stage 5b script does (and how long it takes)

| Script | What it does | Run time |
|---|---|---|
| `scripts/s5b_01_make_cases.py` | Writes the 11 Stage 5b cases: tile strips 0.6 m and 0.4 m wide (faster jets), tiles at racks 2-4 only, 20 % of the tiles in the hot aisles; baseline, phi 0.9 and cold-aisle containment at phi 0.9 with the k-omega SST model; failure of one of the two cooling units in the open room and with cold-aisle containment (300 s); the measured room of Stage 4b with lumped racks. **Prints the estimated run time of every case.** | ~5 s |
| `wsl/s5b_run_cases.sh` | Runs the steady cases 2 at a time, then the two failure cases: each starts from the final fields of a Stage 5a run (`s5a_base`, `s5a_cac`, still in `~/dc_cfd_runs` from Stage 5a), copied in by `wsl/s5b_start_from_run.py`. | **about 3.5-4.5 hours** (`s5b_01` prints each case; four cases run to 1000 s and two to 1500 s because they settle slowly, and fast air from the tile strips and through the door gaps of the containment failure case forces small time steps) |
| `scripts/s5b_02_tracer.py` | The Stage 5a tracer for the 7 steady room cases. | ~10-15 min |
| `scripts/s5b_03_analyse.py` | Steady cases with the Stage 5a analysis and comparison with the Stage 5a runs; failure runs frame by frame (time to pass 27 C and 32 C); lumped racks against the measurements and the Stage 4b runs; 5 figures, 3 LaTeX tables, `results/stage5b/stage5b_summary.json`. | ~2-4 min |
| `scripts/s5b_04_make_video.py` | Video V7 (cooling-unit failure, open room vs cold-aisle containment) with caption file. | ~3-5 min |
| `checks/check_stage5b.py` | 8 checks, all must PASS (C8 also re-runs Stage 5a checks C1 and C8). With `--demo-broken` each must FAIL with the expected message. | ~30 s |

## What each Stage 6 script does (and how long it takes)

| Script | What it does | Run time |
|---|---|---|
| `scripts/s5b_05_compare_machines.py` | Compares your Stage 4, 4b and 5a results with the development machine's (`data/dev_machine/reference_results.json`), allowing for mirror-image flows; writes `paper/tables/tab_repro.tex`. | ~1 s |
| `scripts/s6_01_influence.py` | For every steady Stage 5 case, solves one tracer per rack on the averaged flow (one matrix factorisation, ten solutions) and saves the influence tables. Needs the frames and window averages of Stages 5a/5b. | **~1-2 min per case (~20-30 min)** |
| `scripts/s6_02_surrogate.py` | The fast model; tests: each case reproduced, energy balance, leave-one-out along phi, the 15 kW rack; figure and table. | ~5 s |
| `scripts/s6_03_uncertainty.py` | Sobol' indices of the hottest inlet (checked on the Ishigami function) and the probability of an inlet above 27 C against the airflow ratio; figure and table. | ~10 s |
| `checks/check_stage6.py` | 8 checks, all must PASS (C8 also re-runs Stage 5b checks C1 and C8). With `--demo-broken` each must FAIL. | ~1 min |

---

## What each Stage 7 script does (and how long it takes)

| Script | What it does | Run time |
|---|---|---|
| `scripts/s7_01_journal_numbers.py` | Reads the results of Stages 3-6 and the machine comparison and writes `paper/journal/numbers.tex` (113 numbers, e.g. `\nBaseHot`), the manuscript tables `tab_j_design.tex` and `tab_j_validation.tex`, and `results/stage7/journal_numbers.json`. Run it AFTER Stages 5b and 6, so the manuscript shows your laptop's results. | ~1 s |
| `scripts/s7_02_export_figures.py` | The nine manuscript figures as `Fig1.tif` ... `Fig9.tif` (LZW, 300 dpi tag) in `paper/journal/figures_tiff/`, for ASME production. | ~2 s |
| `checks/check_stage7.py` | 8 checks on the manuscript, all must PASS; compile the three documents first (C4 reads their logs). With `--demo-broken` each must FAIL. | ~30 s |

The LaTeX class `asmejour` (ASME's journal preprint class, on CTAN) is installed by MiKTeX automatically the
first time `pdflatex jep_manuscript` runs (answer "Install" if MiKTeX asks). The manuscript reads the section
numbers of the Supplementary Document from `paper/main.aux`, so compile `paper/main.tex` first.

---

## Full command list (Windows PowerShell or Command Prompt)

Stages 6 and 7, and the two things left from your Stage 5a results (do these first):

1. Your Stage 5a baseline failed check C3 (its room mean was still falling at 500 s), so `s5a_base` is now a
   1000 s case. Re-run it alone (about 25 min), then redo the Stage 5a analysis.
2. Run Stage 5b (block further below), then Stage 6, then Stage 7.

```
cd "C:\Users\Bernard Frimpong\Desktop\PUBLICATIONS ARTICLES\datacentre-cooling-cfd"
.venv\Scripts\activate
python scripts\s5a_01_make_design_cases.py
wsl -d Ubuntu-24.04 bash wsl/s5a_run_design_cases.sh base
python scripts\s5a_02_tracer.py
python scripts\s5a_03_analyse_design.py
python scripts\s5a_04_make_videos.py
python scripts\s5b_05_compare_machines.py
python checks\check_stage5a.py
```

then the Stage 5b block below, then:

```
python scripts\s6_01_influence.py
python scripts\s6_02_surrogate.py
python scripts\s6_03_uncertainty.py
python checks\check_stage6.py
python checks\check_stage6.py --demo-broken
cd paper
pdflatex main
bibtex main
pdflatex main
pdflatex main
cd ..
git add .
git commit -m "Stage 6: fast model of the rack inlets, Sobol' sensitivity and uncertainty; laptop results in the paper"
git push
```

then Stage 7 (after Stage 6; the documents must be compiled before the check):

```
cd "C:\Users\Bernard Frimpong\Desktop\PUBLICATIONS ARTICLES\datacentre-cooling-cfd"
.venv\Scripts\activate
pip install -r requirements.txt
python scripts\s7_01_journal_numbers.py
python scripts\s7_02_export_figures.py
cd paper
pdflatex main
bibtex main
pdflatex main
pdflatex main
cd journal
pdflatex jep_manuscript_v2
bibtex jep_manuscript_v2
pdflatex jep_manuscript_v2
pdflatex jep_manuscript_v2
pdflatex cover_letter_v2
cd ..\..
python checks\check_stage7.py
python checks\check_stage7.py --demo-broken
git add .
git commit -m "Stage 7: discussion, references re-checked, JEP manuscript and cover letter"
git push
```

* `wsl/s5a_run_design_cases.sh base` runs only the cases whose name contains `base` (just `s5a_base`).
* The Stage 5b failure cases start from the end of your `s5a_base` run, so re-run `s5a_base` BEFORE Stage 5b.

Stage 5b (after Stage 5a, and Stage 4b for the lumped-rack comparison, have been run on this laptop):

```
cd "C:\Users\Bernard Frimpong\Desktop\PUBLICATIONS ARTICLES\datacentre-cooling-cfd"
.venv\Scripts\activate
python scripts\s5b_01_make_cases.py
wsl -d Ubuntu-24.04 bash wsl/s5b_run_cases.sh
python scripts\s5b_02_tracer.py
python scripts\s5b_03_analyse.py
python scripts\s5b_04_make_video.py
python checks\check_stage5b.py
python checks\check_stage5b.py --demo-broken
cd paper
pdflatex main
bibtex main
pdflatex main
pdflatex main
cd ..
git add .
git commit -m "Stage 5b: design study part 2 (tile layouts and jets, cooling-unit failure, SST repeats, lumped racks), video V7"
git push
```

* The failure cases restart from the end of your Stage 5a runs `s5a_base` and `s5a_cac`, which stay in
  `~/dc_cfd_runs` inside Ubuntu after Stage 5a. If you have deleted them, the script says so; run them again
  with `wsl -d Ubuntu-24.04 bash wsl/s4_run_room.sh cases/s5a_base` (and `cases/s5a_cac`) and then repeat the
  `s5b_run_cases.sh` line.
* The `wsl ... s5b_run_cases.sh` line takes **about 3.5-4.5 hours**. Keep the laptop plugged in and awake.
* The frames of Stage 5b (about 3 GB) are not pushed to GitHub; make sure about 4 GB of disk is free.

Stage 5a (after Stage 4 has been run on this laptop; Stage 4b can run before or after):

```
cd "C:\Users\Bernard Frimpong\Desktop\PUBLICATIONS ARTICLES\datacentre-cooling-cfd"
.venv\Scripts\activate
pip install -r requirements.txt
python scripts\s5a_01_make_design_cases.py
wsl -d Ubuntu-24.04 bash wsl/s5a_run_design_cases.sh
python scripts\s5a_02_tracer.py
python scripts\s5a_03_analyse_design.py
python scripts\s5a_04_make_videos.py
python checks\check_stage5a.py
python checks\check_stage5a.py --demo-broken
cd paper
pdflatex main
bibtex main
pdflatex main
pdflatex main
cd ..
git add .
git commit -m "Stage 5a: design study part 1 (airflow ratio, containment, blanking panels, hot rack), tracer, videos V5-V6"
git push
```

* `pip install -r requirements.txt` adds `scipy` (the tracer's sparse solver).
* The `wsl ... s5a_run_design_cases.sh` line takes **about 2-2.5 hours** (seven cases of about 17 min and
  four of about 33 min, on 6 cores, two at a time; the four longer ones run to 1000 s because they had not
  settled by 500 s on the development machine). Keep the laptop plugged in and awake.
* Check C6 compares the repeated baseline with your Stage 4 3D room, so run Stage 4 first.
* The frames and window averages (`results/stage5a/runs/*/`, about 3 GB) are not pushed to GitHub; make sure about 4 GB of disk is free.

Stage 4b (after Stage 4 has been run on this laptop):

```
cd "C:\Users\Bernard Frimpong\Desktop\PUBLICATIONS ARTICLES\datacentre-cooling-cfd"
.venv\Scripts\activate
python scripts\s4b_01_kuzay_measurements.py
python scripts\s4b_03_make_kuzay_cases.py
wsl -d Ubuntu-24.04 bash wsl/s4b_run_kuzay_cases.sh
python scripts\s4b_04_analyse_kuzay.py
python scripts\s4b_05_make_video.py
python checks\check_stage4b.py
python checks\check_stage4b.py --demo-broken
cd paper
pdflatex main
bibtex main
pdflatex main
pdflatex main
cd ..
git add .
git commit -m "Stage 4b: comparison with the measured data centre of Kuzay et al. (2022), video V4"
git push
```

* The `wsl ... s4b_run_kuzay_cases.sh` line takes **about 1.5-2 hours** (the two 5 cm cases, about
  70 min each on 6 cores, run side by side; the four 10 cm cases take 7-18 min each). Keep the laptop
  plugged in and awake. Each finished case prints one line.
* `s4b_02_kuzay_geometry.py` is optional and is not in the list (see the table above).
* If a case is stopped, run the same line again with part of its name to re-run only that case, e.g.
  `wsl -d Ubuntu-24.04 bash wsl/s4b_run_kuzay_cases.sh h5cm`.
* The saved frames (`results/stage4b/runs/*/frames/`, about 0.7 GB) are not pushed to GitHub.
* The raw Kuzay et al. files in `data/kuzay2022/raw/` (1.7 MB) ARE pushed: their licence (CC BY 4.0)
  allows it, with the credit given in `data/kuzay2022/README.md`.

Stage 4 commands (for reference; run these first if you have not yet):

```
cd "C:\Users\Bernard Frimpong\Desktop\PUBLICATIONS ARTICLES\datacentre-cooling-cfd"
.venv\Scripts\activate
pip install -r requirements.txt
python scripts\s4_01_make_room_cases.py
wsl -d Ubuntu-24.04 bash wsl/s4_speedup.sh
wsl -d Ubuntu-24.04 bash wsl/s4_run_room_cases.sh
wsl -d Ubuntu-24.04 bash wsl/s4_run_room.sh cases/s4_3d_h10cm_realizableKE 6
python scripts\s4_02_analyse_room.py
python scripts\s4_03_make_videos.py
python checks\check_stage4.py
python checks\check_stage4.py --demo-broken
cd paper
pdflatex main
bibtex main
pdflatex main
pdflatex main
cd ..
git add .
git commit -m "Stage 4: baseline 2D and 3D room, metrics, mesh study, speed-up and videos V1-V3"
git push
```

* Total computing time is about **1.5-2 hours**, almost all in the two `wsl ... s4_run_room...`
  lines (about 80-100 min and 15 min). Keep the laptop plugged in and awake. Each finished case
  prints one line. Run the three `wsl` lines one after the other, not at the same time, so the
  speed-up timing is not disturbed.
* `pip install -r requirements.txt` adds `imageio-ffmpeg`, which contains the MP4 encoder for
  the videos (nothing else to install on Windows).
* If you stop a run with Ctrl-C, run the same line again: each case starts afresh.
* To re-run some 2D cases only, add part of their name, e.g.
  `wsl -d Ubuntu-24.04 bash wsl/s4_run_room_cases.sh h2.5cm`.
* The saved frames (`results/stage4/runs/*/frames/`, about 1 GB in total) are not pushed to GitHub.
* To look at the 3D room in ParaView, open
  `\\wsl.localhost\Ubuntu-24.04\home\<your-linux-user>\dc_cfd_runs\s4_3d_h10cm_realizableKE\case.foam`
  (only the last time step is kept; the averaged fields are in the paper's figures).

Stage 3 commands (for reference; already done):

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

### Stage 4 checks

`python checks\check_stage4.py` must end with `ALL 8 CHECKS PASSED`:

* C1 every room case: tiles supply 1.10 x the rack air, each rack heats its air by 12 K, each rack
  back is mapped to its own front, cell counts match the cell size
* C2 all room runs reached their end time with OpenFOAM v26xx and saved every frame
* C3 every run had settled: the two halves of the averaging window agree
* C4 conservation: tiles = vents, rack front = back, 12 K rise, heat out = rack heat - lifting work
* C5 RCI, RTI and the share of inlets above 27 C recomputed with separate code
* C6 the rack inlets agree on the three 2D meshes to 0.25 K; upper-room quantities that do not
  converge are reported without a GCI
* C7 the cell order of our Python mesher equals OpenFOAM's (2D and 3D meshes)
* C8 figures, tables, videos with full captions, references; Stage 1-3 checks still pass

### Stage 4b checks

`python checks\check_stage4b.py` must end with `ALL 8 CHECKS PASSED`:

* C1 every loaded server of the layout file has its own patches with its listed power and air flow;
  cooler 0.812 m3/s; door only in the "closed" cases; our geometry agrees with their mesh to 2 cm
* C2 all 6 runs reached their end time with OpenFOAM v26xx and saved every frame
* C3 every run had settled; the 800 s window run shows that averaging from 150 s is late enough
* C4 conservation: cooler supply = return, server front = back, server rise = power/(m cp), heat balance
* C5 the 24 measured means recomputed from the raw logs with separate code; error measures recomputed
* C6 the 10 cm and 5 cm meshes differ less than the model differs from the measurements
* C7 the cell order of our Python mesher equals OpenFOAM's (measured room)
* C8 figures, tables, video V4 with full caption, references; Stage 4 checks C1 and C8 still pass

### Stage 5a checks

`python checks\check_stage5a.py` must end with `ALL 8 CHECKS PASSED`:

* C1 tiles = phi x baseline rack flow, 12 K rise per rack, backs mapped to fronts, cell counts match the geometry
* C2 all 11 runs reached their end time with OpenFOAM v26xx, every frame and the window averages saved
* C3 the two halves of every window agree to 0.15 K, or within twice the standard error of their difference (room mean, hottest inlet; revised in Stage 5b)
* C4 conservation: tiles = grilles, rack front = back, 12 K rise, heat balance
* C5 the tracer stays in 0-1, is conserved, satisfies b = 1 - (1 - r)/phi, and r >= 1 - phi when phi < 1
* C6 the repeated baseline matches your Stage 4 3D room to 0.5 K RMS
* C7 the cell order of our mesher equals OpenFOAM's (containment and blanking-gap meshes)
* C8 figures, tables, videos V5 and V6 with full captions, references; Stage 4b checks C1 and C8 still pass

### Stage 5b checks

`python checks\check_stage5b.py` must end with `ALL 8 CHECKS PASSED`:

* C1 tile flows (and the 80/20 split) and tile areas as stated, 12 K rise, failed unit closed at phi 0.55, lumped racks carry their servers' power and airflow, cell counts match
* C2 all 11 runs reached their end time with OpenFOAM v26xx, every frame saved, window averages for the steady room cases
* C3 the steady room cases settled: halves of each window within 0.15 K, or within twice the standard error of their difference (estimated around a straight-line fit, so a drift is caught)
  (on the development machine C3 FAILED for one case, `s5b_sst_cac_phi0.9`, by 0.003 K at 1500 s; the paper, Section 11.2, explains why the case is kept. Your laptop runs give slightly different numbers, so C3 may pass or fail there; send me the output either way)
* C4 conservation in the steady cases; in the failure cases the tiles deliver half the baseline airflow and the grilles match it at the end
* C5 the tracer of the steady room cases is bounded, conserved and obeys the bypass identity
* C6 each failure run starts from the end state of its Stage 5a run
* C7 the cell order of our mesher equals OpenFOAM's (tile-strip mesh, containment failure case)
* C8 figures, tables, video V7 with a full caption, references; Stage 5a checks C1 and C8 still pass

### Stage 6 checks

`python checks\check_stage6.py` must end with `ALL 8 CHECKS PASSED`:

* C1 every rack tracer in 0-1; the ten add up to the Stage 5 tracer; bypass agrees
* C2 superposition of the ten tracers gives the Stage 5 closure error (two independent calculations)
* C3 energy: tile airflow x return rise = sum of rack airflow x rise
* C4 the interpolation returns each CFD case's own tables; leave-one-out errors recomputed
* C5 the Sobol' code gives the exact indices of the Ishigami function
* C6 the room's Sobol' indices converged (N = 8192 vs 16384)
* C7 the fast model's solution equals the step-by-step sum of exhaust passing from rack to rack
* C8 figures, tables, references; Stage 5b checks C1 and C8 still pass

### Stage 7 checks

Compile `paper/main.tex`, `paper/journal/jep_manuscript_v2.tex` and `paper/journal/cover_letter_v2.tex` first (the checks use version 2 when it exists).
`python checks\check_stage7.py` must end with `ALL 8 CHECKS PASSED`:

* C1 `numbers.tex` and both manuscript tables are what `s7_01` makes from the results now
* C2 every number command is defined and no result is typed by hand
* C3 abstract at most 250 words; the paper at most 12,000 words (ASME's counting of figures and tables)
* C4 the three documents compiled with no errors, undefined references (also into the report) or overfull lines
* C5 every cited reference verified, with a DOI unless the reason none exists is listed
* C6 every figure exists and prints at 300 dpi at its journal width
* C7 asmejour with line numbers; ASME's required parts in ASME's order
* C8 the cover letter names the journal and the exact title; Stage 6 checks C1 and C8 still pass

C2 also fails if version 2's statement "every result comes from one complete run of the workflow, which the
author ran in full" is not true, i.e. if any run in `results/` was made with OpenFOAM v1912 (the development
machine) instead of your v2606.

## Target journal (free route, no fees)

* **Chosen: Applied Thermal Engineering (Elsevier).** No charge on the standard (subscription) route; open
  access is optional and paid. Elsevier allows AI assistance when it is declared: the use in the research is
  described in the Methods ("Use of AI tools in the research") and the writing use in the "Declaration of
  generative AI and AI-assisted technologies in the writing process", directly above the references.
  Files: `paper/journal/ate_manuscript.tex` (elsarticle class), `ate_highlights.tex`, `ate_cover_letter.tex`;
  checks: `checks/check_ate.py`; upload set: `scripts/s7_03_ate_bundle.py`.
* **Not used: ASME Journal of Electronic Packaging.** ASME's AI Position Statement prohibits generative AI in
  the creation of content for journal submissions and asks authors to confirm that AI was not used, which this
  project cannot confirm. The ASME files (`jep_manuscript*.tex`, `cover_letter*.tex`, `check_stage7.py`
  checks C3, C7, C8) are kept for the record.

### Submitting to Applied Thermal Engineering (Windows PowerShell, from the project folder)

```powershell
cd "C:\Users\Bernard Frimpong\Desktop\PUBLICATIONS ARTICLES\datacentre-cooling-cfd"
.\.venv\Scripts\Activate.ps1
python scripts\s7_01_journal_numbers.py
cd paper
pdflatex main; bibtex main; pdflatex main; pdflatex main
cd journal
pdflatex ate_manuscript; bibtex ate_manuscript; pdflatex ate_manuscript; pdflatex ate_manuscript
pdflatex ate_cover_letter
pdflatex ate_highlights
cd ..\..
python checks\check_ate.py                 # all 9 must PASS (writes ate_highlights.txt)
python checks\check_ate.py --demo-broken   # all 8 must FAIL on purpose
python scripts\s7_03_ate_bundle.py         # writes paper\journal\ate_submission\
cd paper\journal\ate_submission
pdflatex ate_manuscript; pdflatex ate_manuscript   # test: must compile with no errors
cd ..\..\..
```
Run time: about 1 minute for all compiles; the checks and the bundle take seconds.

Upload in Editorial Manager (article type "Research article"), all from `paper/journal/ate_submission/`
(not the `.aux/.log/.out/.pdf` files that the test compile makes):

| File | Item type in Editorial Manager |
|---|---|
| `ate_cover_letter.pdf` | Cover Letter |
| `ate_highlights.txt` | Highlights |
| `ate_manuscript.tex` | Manuscript (LaTeX source; it contains the bibliography and all numbers) |
| `fig_*.png` (9 files) | Figure |
| `Supplementary_Document.pdf` | Supplementary Material |

Videos V1-V7 stay in the repository (`supplementary/videos`); offer them to the editor if asked.

---

## Reproducibility and honesty rules for this project

* Every reference is checked before it is cited: on the publisher page where it could
  be opened, otherwise on bibliographic index records; the source of each check and the
  entries still to re-check before submission are in `paper/reference_check_log.md`.
  Check C6 enforces that nothing unchecked is cited.
* Every figure and video comes from our own simulations and scripts.
* AI assistance (Claude, Anthropic) is declared in the paper's AI-use statement.
