# Deciding when to choose the next measurement pair

Batch 32 uses the [original implementation](https://github.com/DCarchimonde/cyclic-peptide-edits/commit/2664572edd8b10927dcaf9bfad0de8aa91b14ce9) with the same two studies, evaluation groups and eligibility rules as [batch 28](../heldout_transfer/README.md). Within each of 20 layouts per study, five folds reserve entire sublibraries for evaluation. Each fold has its own acquisition budget. The primary comparison at 16 measurements uses eight pairs with distinct calibration backbones. The test structures are visible. No test response enters acquisition.

For the same initial choice, the fixed plan sets future innovations to zero when choosing its remaining purchases. The adaptive plan uses each purchased outcome difference before selecting another pair. Both use the actual responses of their selected pairs when predicting sites. This is a comparison with one specific advance plan. The kernel scale and noise variance are working assumptions.

| Study | Parents | No extra measurements | Mean of 32 random streams | Fixed | Adaptive | Adaptive minus fixed | Conditional sublibrary interval |
|---|---:|---:|---:|---:|---:|---:|---:|
| Townsend | 636 | 0.148695 | 0.152804 | 0.142341 | 0.146800 | +0.004458 | [−0.000281, +0.008884] |
| Kelly | 458 | 0.237424 | 0.223534 | 0.215433 | 0.207563 | −0.007870 | [−0.016332, −0.000393] |

The entries are mean site-choice regret in log10 permeability units. Lower values are better. Adaptive selection reduced mean regret relative to the fixed plan in 6 of 20 Townsend layouts and 14 of 20 Kelly layouts. It beat the mean random control in both studies. At this budget the other benchmark methods included lower losses of 0.134683 (trace on Townsend) and 0.199166 (nearest on Kelly). These within-study minima were identified after looking at all arms.

The sublibrary intervals condition on the observed predictions and purchases. They reweight evaluation groups, with parents first averaged over layouts. The 20 layouts reuse parents. The 32 random streams estimate variability due to random acquisition on those same layouts.

## Files

The local run reproduced 288 of 288 historical summary values and 262,560 of 262,560 random and cold parent metrics. See kg_replay.csv and random_status.json. The main tables are kg_summary.csv, kg_clusters.csv, kg_curves.csv and random_summary.csv. kg_overlap.csv records how much the two purchase orders differ. Batch 36 reads the frozen kg_curves.csv.

The original manifest includes optional source-index hashes. Those index files, source documents, local caches, per-parent labels and forecasts are excluded. In particular, B35 was marked REVIEW. It did not confirm an external panel. The B32/B33 completion result describes the computational benchmark only. See [local instructions](../../LOCAL_RUN.md).
