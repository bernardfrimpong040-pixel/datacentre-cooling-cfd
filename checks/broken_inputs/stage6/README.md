# Broken inputs for `python checks/check_stage6.py --demo-broken`

| check | input | mistake |
|---|---|---|
| C1 | `influence_c1/` | a tracer value above 1 |
| C2 | `influence_c2/` | CFD inlet bands shifted by 1 K |
| C3 | `influence_c3/` | return-grille fractions 10 % too small |
| C4 | `surrogate_summary_bad.json` | a leave-one-out error changed by +0.2 K |
| C5 | (made in the check) | Sobol' estimator with f(A) where f(B) belongs |
| C6 | `uq_summary_bad.json` | an index changed between the two sample sizes |
| C7 | (made in the check) | the fast model solved with F transposed |
| C8 | (this folder) | the output figures are missing |
