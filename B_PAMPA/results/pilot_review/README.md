# Two-pair pilot results from B79–B85

The local core and post-readout audit completed. The overall status was REVIEW because one of 15 workbooks triggered the retrieval size or response check. The [inventory](inventory_status_84.json) reports 69 matched manifests from 85 leads, 14 workbooks scanned and no validated external panels. The mixed-series workbook jm4c01956_si_002.xlsx requires a separate retry.

Mean regret across eight budgets, in log10 permeability units, is smaller for better site decisions. B81 reproduced all 192 reference values.

| Development study | Conditional pilot | Blind | Greedy D-opt | Exchange D-opt |
|---|---:|---:|---:|---:|
| Townsend | 0.145471 | 0.145000 | 0.141146 | 0.144368 |
| Kelly | 0.213968 | 0.211517 | 0.209559 | 0.203343 |

The pilot changed 64 of 200 orders compared with the blind rule. A second Sobol scramble agreed with the first selection in 194 folds. The differences from the blind control were +0.000471 and +0.002452. Paired protocol reweighting intervals were [−0.000498, +0.001555] and [−0.000665, +0.006651]. This experiment did not establish a benefit of conditioning on four assays. Neither original D-opt comparison passed in both studies.

Given observed outcomes, a pilot-compatible plan beat both D-opt orders in 84/100 and 95/100 folds. The policy actually did so in 32/100 and 28/100. Fixing the pilot cost 0.008525 and 0.008686 in hindsight. The additional gap from the best compatible plan was 0.016108 and 0.027349. Hindsight uses test outcomes and cannot serve as measured policy performance. Folds share data.

See the [protocol](../../PILOT_DESIGN.md), [effects](pilot_effects.csv), [intervals](pilot_intervals.csv), [costs](pilot_costs.csv), [status](pilot_status.json) and [retrospective decomposition](pilot_ceiling_summary.csv). Files are selected original summaries with LF line endings. Archived hashes refer to local report bytes.
