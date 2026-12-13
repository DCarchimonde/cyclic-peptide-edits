# B86–B92 development results

The [B86 protocol](../../TRANSPORT_DESIGN.md) ran on 636 Townsend parents and 458 Kelly parents. The internal readout reproduced 192 archived quantities. The post-readout first-pair audit reproduced 2,000 choices. The grouped uncertainty summaries refer to repeated layouts on these two studies.

| Study | Mean regret of transport_dp | Greedy D-opt | Exchange D-opt | Primary comparisons passing |
| --- | ---: | ---: | ---: | ---: |
| Townsend | 0.177091 | 0.141146 | 0.144368 | 0 of 2 |
| Kelly | 0.205209 | 0.209559 | 0.203343 | 0 of 2 |

Lower regret is better. The Kelly advantage over greedy D-opt averaged 0.004349, with a protocol reweighting interval for the signed difference spanning zero. At 16 measurements Kelly favored transport_dp against both controls, while the primary endpoint averaged all eight budgets. Neither study cleared both controls.

The [first-pair audit](moment_audit.csv) shows why an improved whole-pool ranking need not yield a strong recommendation at its extreme. The top one-pair score selected the same opening as the full schedule in 89 Townsend and 86 Kelly folds out of 100 each. These two selectors must be distinguished.

The external technical review remained open. Three files passed download checks. One workbook triggered the previous archive limit. No independent validation set was confirmed.

These files preserve aggregate B88, B89 and B92 output with LF line endings. Original hashes in status files refer to the original local byte streams. The [next analysis](../../PATH_DESIGN.md) accepts the two documented encodings of the replay CSV. No per-parent outcome ledgers, models, structures or third-party supplements are distributed here.
