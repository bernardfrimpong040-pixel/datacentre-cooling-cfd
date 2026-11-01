# Stage 4 development runs (development machine, OpenFOAM v1912, 30 Oct 2026)

Runs made while developing Stage 4. Their results are not in the paper's tables, but
statements in the paper rest on them, so the numbers are recorded here.

## 1. First test runs of the room (paper, Section 8.1)

* With the steady-benchmark schemes `bounded Gauss linearUpwind`, the first transient
  test of the 2D room (5 cm cells) reached temperatures of 251.7 K (-21.5 C) and
  419.6 K (146.4 C) in cells at the rack corners and failed after 0.35 s of simulated
  time. Without `bounded` (same schemes otherwise) the same case runs, with
  temperatures between 17.99 and 32.4 C after 5 s.

## 2. Is the 2.5 cm "mixing" state a slow transient? (paper, Section 8.4, mesh study)

The 2.5 cm and 5 cm baseline runs (realizable k-epsilon) were continued from 500 s to
1000 s, saving T every 2 s, and averaged in 125 s blocks:

| Mesh | Block (s) | Cold aisle at 2.0 m (C) | Room mean (C) | Highest inlet (C) |
|---|---|---|---|---|
| 2.5 cm | 500-625 | 18.63 | 24.92 | 18.26 |
| 2.5 cm | 625-750 | 18.51 | 24.78 | 18.23 |
| 2.5 cm | 750-875 | 18.44 | 24.79 | 18.19 |
| 2.5 cm | 875-1000 | 18.46 | 24.82 | 18.22 |
| 5 cm | each block | 18.15 | 24.10 | 18.06 |

The 2.5 cm run stays in its unsteady mixing state (the 250-500 s average used in the
paper is 18.52 C / 24.81 C), and the 5 cm run in its steadier state, for the whole
extra 500 s: the different states are not slow transients.
