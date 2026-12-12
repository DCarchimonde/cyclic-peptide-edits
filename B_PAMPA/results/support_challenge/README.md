# B_15 fixed-budget sublibrary holdouts

The [returned comparison](challenge.csv) comes from the B_15 implementation at [c1e57ec](https://github.com/DCarchimonde/cyclic-peptide-edits/commit/c1e57ec8c9ff800b2a7c94d99766aa938c08cf38). All 12 B_14 replay checks passed. Each calibration budget was 16 binary panels, equivalent to 32 variant measurements. Each held-out experimental sublibrary contributed all of its query parents. Calibration excluded any backbone represented in the query.

| Source | Query parents | Sublibraries | Coverage regret | Parent MaxMin | Contrast D-optimal | Random | Coverage hit | MaxMin hit |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Townsend | 636 | 36 | 0.15097 | 0.14442 | 0.13172 | 0.15106 | 55.24% | 56.58% |
| Kelly | 458 | 19 | 0.19225 | 0.21824 | 0.20563 | 0.21347 | 55.60% | 52.16% |

The planned coverage-minus-MaxMin regret difference was +0.00655 for Townsend and −0.02599 for Kelly. Positive values indicate greater loss. Omitting any one query sublibrary from the evaluation average preserved the sign in each source. The 20 repetitions reuse the same measured parents. These results evaluate within-source calibration and the chemical site model on measured candidate panels.
