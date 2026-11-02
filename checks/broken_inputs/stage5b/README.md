# Broken inputs for `python checks/check_stage5b.py --demo-broken`

Each file is a copy of a real result with ONE deliberate mistake. Each check must FAIL on it, with the
expected message.

| check | file | mistake |
|---|---|---|
| C1 | `cases/s5b_tiles_hot/` | hot-aisle tiles carry 30 % of the air, not 20 % |
| C2 | `summary.json` + `runs/` | the failure run with containment crashed |
| C3 | `summary_unsettled.json` | room mean still rising by 1 K over the window |
| C4 | `summary_full_tiles.json` | failure run with the tiles still at full flow |
| C5 | `summary_bad_tracer.json` | bypass 0.05 too high (one grille only) |
| C6 | `runs/s5b_fail/case_info.json` | failure run started from the wrong Stage 5a run |
| C7 | (made in the check) | cells numbered z-fastest |
| C8 | `videos/` | V7 caption without 'What we got' |
