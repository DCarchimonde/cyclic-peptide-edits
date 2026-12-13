# B110 · How widely do the B108 gains extend across query sublibraries and budgets?

Hold the B108 exchange purchases and quantitative differences fixed. At 32 available backbones and separately with the intact pool, compare the direction-averaged ring mixture against the original structural decoder. Average the 16 pool draws at 32 and the 20 layouts within each query parent. Each parent contributes equally. The intact pool has one availability condition per fold. Negative differences indicate lower regret with the mixture.

For each query sublibrary report integrated mean losses over all eight budgets, the paired difference and the change in the remaining population after excluding its queries. Keep the selected references and all fits fixed. The omission calculation measures sensitivity to the weight of the query sublibrary. It leaves donor availability unchanged. Count improvements and deteriorations beyond 1e−7 and report ties separately.

Use the 5,000 paired B57 sublibrary reweighting draws to calculate a pointwise 95% interval for each budget. For a simultaneous band take the 95th percentile of the maximum absolute difference from the observed estimate across the eight budget estimates in each draw. The family covers the eight budgets for a single study and pool size. The integrated contrast uses its own interval.

## Results

**At 32 available backbones, most query sublibraries improved in each study.** Omitting the queries from any one sublibrary left the overall contrast negative. Townsend and Kelly had similar parent-weighted improvements, but the reduction in Kelly was smaller when each sublibrary had equal weight.

| Study | Pool | Improved | Did not improve | Parent-weighted difference | Equal sublibrary weights | Range after omitting one query sublibrary |
|---|---|---:|---:|---:|---:|---:|
| Townsend | 32 | 29/36 | 7/36 | −0.01328 | −0.01303 | [−0.01423, −0.01167] |
| Kelly | 32 | 13/19 | 6/19 | −0.01327 | −0.00939 | [−0.01499, −0.00914] |
| Townsend | Full | 28/36 | 8/36 | −0.01603 | −0.01494 | [−0.01752, −0.01389] |
| Kelly | Full | 12/19 | 7/19 | −0.01829 | −0.00691 | [−0.02372, −0.00906] |

Averaged over query parents, the mixture yielded lower loss at every budget in every row above. At 32 available backbones the pointwise upper limits were negative at all eight budgets in both studies. The joint bands distinguish where the evidence is strongest.

| Study | Pool | Budgets with the entire simultaneous band below zero |
|---|---|---|
| Townsend | 32 | 2, 4, 6, 8, 10, 12, 14 |
| Kelly | 32 | 2 |
| Townsend | Full | 2, 4 |
| Kelly | Full | 2 |

At two measurements with 32 backbones, the decreases in mean regret were 0.02825 and 0.01889 in Townsend and Kelly. At sixteen, the decreases were 0.00870 and 0.01053. The first pair shows the clearest benefit across both studies. The 16-measurement estimate in each study remains compatible with zero under simultaneous coverage.

The full-pool Kelly estimate is particularly sensitive to weighting. Its B108 interval for the integrated difference spans zero even though no individual omission reverses the sign. Deleting one sublibrary explores a smaller set of weight changes than joint resampling.

## Reproduction

Run from B_PAMPA using a fresh output directory.

```sh
python scripts/query_heterogeneity.py --out runs/b110 --threads 1
```

[Per-sublibrary aggregates](results/query_heterogeneity/protocols.csv) · [All budgets and simultaneous bands](results/query_heterogeneity/budgets.csv) · [Summary](results/query_heterogeneity/summary.csv) · [B108 replay](results/query_heterogeneity/replay.csv) · [Checks](results/query_heterogeneity/status.json)
