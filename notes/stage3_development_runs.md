# Stage 3 development runs (development machine, OpenFOAM v1912, 30 Oct 2026)

These runs were made while the Stage 3 settings were being fixed. Their results
are not used in the paper's tables, but three statements in the paper rest on
them, so the numbers are recorded here (all printed by
`scripts/s3_02_analyse_benchmarks.py` at the time).

## 1. Closed-cavity stopping rule (paper, Section 7.7, item ii)

Heated cavity, Ra = 1e5, 128 x 128 mesh, error of the symmetric average u_max
against de Vahl Davis (34.73):

| Stopping rule | Iterations | u_max error | Nu error |
|---|---|---|---|
| U, h residual 1e-6, p_rgh 1e-5 | 18,469 | +0.88 % | +0.11 % |
| U, h residual 1e-6, p_rgh 1e-6 (reached by chance, 200 GAMG sweeps) | 27,044 | +0.19 % | +0.27 % |
| U, h residual 1e-7, p_rgh 1e-5 (final setting) | 25,897 | +0.19 % | +0.27 % |

So stopping at 1e-6 left a drift of 0.69 percentage points in u_max; the final
rule reproduces the fully converged value.

## 2. Inflow length of the backward-facing step (paper, Section 7.5)

| Inflow at | Meshes (cells) | delta_99 at x = -4H (realizable k-eps) | x_r/H coarse / medium / fine | SST medium | k-eps medium |
|---|---|---|---|---|---|
| -80H | 8,380 / 18,750 / 42,300 | 1.06-1.07 H | 6.25 / 6.37 / 6.43 | 6.08 | 5.39 |
| -120H (final) | 9,700 / 21,750 / 49,050 | 1.51-1.54 H | 6.26 / 6.39 / 6.44 | 6.10 | 5.39 |

The longer inflow also adds cells upstream (same cell sizes near the step), so
the comparison mixes inflow length and mesh; the largest change is 0.02H (SST).

## 3. Speed of the icoFoam smoke test on the development machine

`wsl/s1_openfoam_smoke_test.sh` run on a copy of the project: 3.118 us per cell
per step (the author's laptop: 3.146 us).
