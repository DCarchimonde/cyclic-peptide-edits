# Held-out selection within two PAMPA studies

The archived B28–B31 summaries come from a local run using [the batch 28 source](https://github.com/DCarchimonde/cyclic-peptide-edits/commit/37faece33c37e0faabb83e7540ea0ef6858442f7). The scripts split each study by whole sublibraries. Each test fold has its own purchase budget. The design sees the test structures and withholds their measured outcomes. No pair purchased for a fold shares a sublibrary, backbone, endpoint identifier or endpoint molecular graph with its test set. This is a retrospective, within-study evaluation. The two studies and repeated layouts have already informed method development.

Regret is the difference between the best measured site value and the value at the selected site, in log10 permeability units. Smaller values are better. The primary contrast uses eight pairs (16 measurements) per fold, with 20 five-fold layouts.

| Study | Parents | Cold | Gap coverage | Trace | Coverage minus trace | Conditional sublibrary interval |
|---|---:|---:|---:|---:|---:|---:|
| Townsend | 636 | 0.148695 | 0.136388 | 0.134683 | +0.001704 | [−0.002529, +0.005868] |
| Kelly | 458 | 0.237424 | 0.205352 | 0.209860 | −0.004509 | [−0.015340, +0.007549] |

Neither interval separates the two policies from zero on the primary difference. The curves include other comparators, some with lower loss. The intervals reweight evaluation groups while holding recorded predictions and purchases fixed. The repeated layouts reuse parents. They do not constitute 20 independent replications.

B31 holds the eight purchased pairs fixed per fold. For both policies and in both studies, the actual assignment of the two outcomes to their respective sites gives lower mean regret than the average across all 256 possible within-pair assignments, including the observed assignment. This check addresses information in the observed orientation. It does not compare selection rules or yield a significance test.

## Archive

- heldout_summary.csv is the replay target for B32. heldout_feasibility.csv describes the available calibration pools.
- cluster_replay.csv and the cluster tables provide paired checks and conditional summaries. direction_summary.csv and direction_folds.csv record the assignment check.
- batch_status.json is the original run manifest. The three optional source-inventory files referenced by its hashes are omitted. Source documents, local caches and per-parent predictions are excluded.
- Recreate the evaluation with the batch 28 entry point described in [LOCAL_RUN.md](../../LOCAL_RUN.md). B32 uses the same folds and reads the archived table directly.
