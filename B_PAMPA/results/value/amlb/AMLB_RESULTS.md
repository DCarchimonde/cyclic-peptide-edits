# Where a shared comparison panel lost to exchange D-optimal design

## Main finding

On the 35 target datasets, the panel using agreement between two kernels improved on greedy D-optimal allocation and lost to its exchange variant. Always choosing the first framework also incurred less loss than the agreement panel. The first framework won on 29 of the 35 targets. A single decision based on the sign of the panel's average observed gap matched the first framework at every budget. Transferring a different decision to each target added errors in this comparison.

| Choice for each target | Mean regret in accuracy points ↓ | Chose a measured maximum | Mean acquired run-hours |
|---|---:|---:|---:|
| Agreement panel with ridge decoder | 0.02624 | 79.64% | 46.66 |
| Greedy D-optimal with ridge decoder | 0.28255 | 65.00% | 46.70 |
| Exchange D-optimal with ridge decoder | 0.01881 | 83.21% | 45.79 |
| Agreement panel with one mean-gap decision | 0.01630 | 82.86% | 46.66 |
| Always AutoGluon | 0.01630 | 82.86% | 0 |
| Always autosklearn2 | 1.03477 | 17.14% | 0 |
| Uniform random choice | 0.52554 | 50.00% | 0 |
| Purchase random targets directly | 0.47013 | 54.22% | 44.71 |

The primary task compares archived AutoGluon 0.3.1 against autosklearn2 0.14.0 in the AMLB 2021Q3 release. We report the equally weighted mean across budgets 1 through 8. For each budget, loss is the mean across datasets of 100 times the difference between the best and selected accuracies on scoring folds. One purchase reveals the five-fold mean of each option on a single task. We sum the recorded duration of the ten runs for each purchased pair. These are run-hours, with no conversion to parallel elapsed time or CPU-hours. Zero cost means no comparative measurements. It excludes training the deployed choice. The direct comparator can observe individual targets. Its inclusion probability for each target at budget k is k/35.

The eight-purchase endpoint cost 83.33, 82.22 and 79.08 run-hours for agreement, greedy and exchange respectively. Their endpoint regrets were 0.04299, 0.04411 and 0.00969 points. The comparison holds purchase counts fixed. The three costs differ.

## What transfers

The test uses the published archive of [Gijsbers et al., JMLR 25(101), 2024](https://www.jmlr.org/papers/v25/22-0493.html) through [the benchmark results page](https://openml.github.io/automlbenchmark/results.html). It probes whether the design and decoder transfer to software selection. It supplies no new permeability measurements. Framework versions, the accuracy endpoint and the dataset split restrict interpretation to the specified replay.

All 71 OpenML dataset IDs are unique. The 36 references and 35 targets have disjoint uploader IDs. Target group sizes are 3, 19, 1, 1, 6 and 5. Uploader IDs group submissions, and different IDs need not identify independent sources. The task covariates come from dataset-level metadata including the number of classes. They describe known classification problems. Only references determine the rescaling. Four targets fall outside the reference range on at least one covariate. The largest standardized log class count is 6.02 in targets and 3.49 in references. All policies except the explicit direct comparator are denied target acquisition outcomes. The reported measurements use separate fold indices from the scorer, with overlap among training examples inherent in cross-validation.

## Sensitivity under the locked protocol

- Equal weighting of the six target uploader groups yielded regret 0.02589 for agreement and 0.01979 for exchange. With one uploader group omitted from scoring at a time, the paired difference between agreement and exchange ranged from +0.00208 to +0.01254 points. Omitting the largest group gave +0.01254.
- Reversing acquisition and scoring folds yielded 0.36118 for agreement, 0.52632 for greedy, 0.14663 for exchange and 0.08514 for always AutoGluon. Fold choice affected the magnitude of the comparison.
- Across the six framework pairs from 2021Q3 and one from 2023Q2, each in both fold directions, agreement improved on greedy in 10 of 14 settings and on both D-optimal orders in 6 of 14. In no setting did it improve on the better fixed choice identified after scoring. That last comparison describes the available improvement over a strong default. The identity of the better default would be unknown in deployment. All 14 settings reuse the same tasks.

## Additional order checks

All initial D-optimal pivots tie because the kernel has a unit diagonal. The main run uses the first row in the stated ordering. A separate diagnostic moved each of the 36 possible first rows to the front once, retaining the original order of all others. Exchange can subsequently replace that first row. Mean regret across initializations was 0.12776 for greedy and 0.13164 for exchange, with respective ranges 0.01465–0.81916 and 0.01465–0.86427. The exchange comparison changes sign under this averaging. Across 1,024 random orders of distinct references with seed 68231, mean regret was 0.32378. These summaries diagnose order sensitivity. They do not change the fixed primary result.

## Reproduction

Place the scripts next to `panel_allocation.py` or put its directory on `PYTHONPATH`. Versions used were Python 3.12.16, NumPy 2.3.5 and pandas 2.2.3. With the working directory set to the directory of the two replay scripts, run

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python amlb_transfer.py --cache temp --download --out results
python check_amlb.py --cache temp --out results
```

The cache can be populated manually from the three pinned URLs in AMLB_INPUTS.md. Missing inputs require the download flag. All files are checked against SHA-256 hashes when opened. The original scores and optional local NPZ are excluded from the distributed files. A new cache reproduced all four tables and the audit record byte for byte in the reported environment.

- AMLB_PROTOCOL.md records the internal specification fixed before computation. This was a retrospective evaluation.
- audit.json gives the input digests, framework versions, scaling, ordered reference indices, selected OpenML dataset IDs and environment.
- summary.csv contains all ten methods across the fourteen overlapping settings. The global suffix denotes a common decision using the reference order of the corresponding selector.
- primary_by_budget.csv and primary_by_uploader.csv break down the primary result. The latter averages each group over the eight budgets. Its hours refer to the shared panel and should be counted once per method.
- supplementary_orders.csv contains the additional order checks. The two endpoints of each range summarize observed orders.
- run.log lists hashes and verification results. check_amlb.py independently recomputes D-optimal prefix utilities with direct determinants and checks the 24 primary design-by-budget scores with a task-level ridge solver.

For further computations, `load_amlb(cache, download=False, release="2021Q3", frameworks=None, reverse=False)` returns raw accuracy fractions, paired acquisition durations in seconds, and all three zero-based order arrays. Use only purchased entries of `y` in any predictor. Restrict `y_eval` to scoring. The array `y_all` combines both halves and must be excluded from prediction. The recorded time of an unpurchased task is unknown to the design.
