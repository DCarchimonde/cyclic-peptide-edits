# B_16 query-aware panel selection

The returned [comparison](query_design.csv) and [24 replay checks](challenge_replay.csv) correspond to [commit 2a1529a](https://github.com/DCarchimonde/cyclic-peptide-edits/commit/2a1529abf977eeb266e82d5e630c3cb01b995d36). One simulated budget covered 16 measured two-option panels per held-out experimental sublibrary. Each target parent received equal weight.

| Source | Parents | Sublibraries | Query trace regret | Coverage | D-optimal | Query nearest | Query trace hit |
|---|---:|---:|---:|---:|---:|---:|---:|
| Townsend | 636 | 36 | 0.12890 | 0.15097 | 0.13172 | 0.12793 | 57.94% |
| Kelly | 458 | 19 | 0.16632 | 0.19225 | 0.20563 | 0.17383 | 60.15% |

The prespecified mean-regret comparisons favored query trace over coverage and D-optimal selection in both sources. Kelly favored query trace against D-optimal selection in all 20 support draws. Townsend did so in 12 of 20 draws, and its leave-one-query-sublibrary-out differences ranged from −0.00676 to +0.00044 at fixed predictions. The simple query-nearest policy had slightly lower average regret in Townsend. These sources and parents were also used in earlier analyses. The comparison estimates within-source calibration performance under known target structures.
