# Broken inputs for `python checks/check_stage5a.py --demo-broken`

Each file is a copy of a real result with ONE deliberate mistake. Each check must FAIL on it, with the
expected message.

| check | file | mistake |
|---|---|---|
| C1 | `cases/s5a_cac/` | tiles at phi = 1.0 instead of 1.1 |
| C2 | `summary_crashed.json` + `runs/` | the HAC phi 0.9 run crashed |
| C3 | `summary_unsettled.json` | room mean still falling by 1 K over the window |
| C4 | `summary_bad_energy.json` | one rack's heat missing from the balance |
| C5 | `summary_bad_tracer.json` | bypass 0.05 too high (one grille only) |
| C6 | `summary_bad_repeat.json` | baseline 1 K RMS off the Stage 4 room |
| C7 | (made in the check) | cells numbered z-fastest |
| C8 | `videos/` | V5 caption without 'What we got' |
