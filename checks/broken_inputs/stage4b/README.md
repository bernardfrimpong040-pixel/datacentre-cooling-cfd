# Broken inputs for `python checks/check_stage4b.py --demo-broken`

Each file is a copy of a real result with ONE deliberate mistake (stated in its `_BROKEN_INPUT` field or
first line). Each check must FAIL on its file, with the expected message.

| check | file | mistake |
|---|---|---|
| C1 | `cases/s4b_open_h10cm_realizableKE/` | heat of rack 3 slots 27-28 doubled |
| C2 | `summary_crashed.json` + `runs/` | the door-closed 5 cm run crashed |
| C3 | `summary_unsettled.json` | window run 0.6 K warmer after 400 s |
| C4 | `summary_bad_energy.json` | heat balance without one 468 W server |
| C5 | `summary_swapped_designs.json` | door-open run compared with the door-closed measurements |
| C6 | `summary_bad_mesh.json` | 10 cm runs 3 K too warm |
| C7 | (made in the check) | cells numbered z-fastest |
| C8 | `videos/` | V4 caption without 'What we got' |
