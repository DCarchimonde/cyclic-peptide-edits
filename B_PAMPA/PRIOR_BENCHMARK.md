# B106 · How much does a trained starting score add?

The B103 sign decoder with zero starting scores achieved the lowest mean regret among the tested methods in both studies. The paired comparison met the full criterion in **one of four** cases. The remaining three intervals include zero. The more consistent pattern emerged when the starting scores and measurements were held fixed and only the kernel changed.

## Same measurements, different starting scores

Every method used the exchange D-opt order from B103, with two through sixteen measured variants per held-out fold. A cold forecast uses the archived prediction before calibration. A warm forecast applies the B43 residual update. Let $p$ be the vector of initial option scores, $A$ the matrix that takes the left-minus-right difference of each paid pair, $y$ the observed differences, $K$ the structural kernel and $Q$ the query rows. The scores after calibration are

$$
p_Q+K_{Q,:}A^\top(AKA^\top+0.25 I)^{-1}(y-Ap).
$$

The zero-prior sign rule uses $p=0$ and $\mathrm{sign}(y)$, with zero for measured ties. The original kernel describes the site and molecular change. The undirected kernel gives equal weight to that kernel and a site-centered ring-state representation averaged over both traversal directions. Every warm comparison uses identical reference molecules. The primary comparison varies both the starting score and the use of measured magnitudes. The separate kernel contrast holds both fixed.

| Initial model or rule | Townsend cold | Original | Undirected | Kelly cold | Original | Undirected |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Zero with measured signs | — | 0.13910 | **0.12419** | — | 0.19427 | **0.17855** |
| Zero with measured values | 0.20244 | 0.14437 | 0.12834 | 0.24008 | 0.20334 | 0.18506 |
| Training median | 0.20244 | 0.14437 | 0.12834 | 0.24008 | 0.20334 | 0.18506 |
| CycDelta matched refit | 0.17283 | 0.14283 | 0.12836 | 0.22000 | 0.21184 | 0.18639 |
| ncAA-RepDistill matched readout | 0.23810 | 0.15420 | 0.13347 | 0.20264 | 0.20365 | 0.19988 |
| chem_only | 0.20162 | 0.17312 | 0.15739 | 0.21022 | 0.19649 | 0.18139 |
| chem_site | 0.14869 | 0.14206 | 0.12864 | 0.23742 | 0.22259 | 0.20229 |
| explicit_edit | 0.19020 | 0.13958 | 0.13203 | 0.24832 | 0.22446 | 0.19687 |
| extratrees_abs_diff | 0.23084 | 0.15189 | 0.13235 | 0.22060 | 0.21333 | 0.20321 |
| plain_fusion | 0.20954 | 0.16485 | 0.14528 | 0.23245 | 0.20280 | 0.18762 |
| v01_predict_pair | 0.22102 | 0.15732 | 0.13333 | 0.24170 | 0.20735 | 0.18776 |

Each warm entry is the average log10 PAMPA regret across the eight budgets and 20 layouts, then across parents. Lower values mean less loss against the best available site. The two zero-prior methods share the same unmeasured starting point. A constant offset cancels in a within-pair contrast. The zero and median controls therefore yield identical decisions.

## Primary comparisons

Both matched model controls received the quantitative update with the undirected kernel. The difference is B103 sign regret minus the calibrated model's regret.

| Study | Matched reference | Difference | 95% protocol reweighting interval |
| --- | --- | ---: | ---: |
| Townsend | CycDelta | −0.00417 | [−0.01012, +0.00189] |
| Townsend | ncAA-RepDistill | −0.00928 | [−0.01788, −0.00060] |
| Kelly | CycDelta | −0.00784 | [−0.02554, +0.00897] |
| Kelly | ncAA-RepDistill | −0.02133 | [−0.04887, +0.00610] |

The decision rule requires a difference below −0.0000001, a negative upper protocol limit, and negative averages under equal protocol and equal backbone weighting in all four rows. The 5,000 paired reweightings condition on the archived fits and schedules in these two development studies.

## Kernel comparison after the primary readout

With the quantitative residual update, replacing the original kernel with the undirected kernel reduced mean regret in all 16 study-by-model cells for the eight nonconstant models. The individual protocol intervals excluded zero in seven of eight Townsend comparisons and six of eight Kelly comparisons. These measurements share parents, outcomes and schedules.

For a single summary per study, first average the eight models' paired differences within each parent. Then reweight entire protocols or backbones. This estimates the mean change for a uniformly selected model from this fixed set. Each model makes its own recommendation before averaging losses.

| Study | Original | Undirected | Paired change | 95% protocol interval | 95% backbone interval |
| --- | ---: | ---: | ---: | ---: | ---: |
| Townsend | 0.15323 | 0.13636 | −0.01688 | [−0.02325, −0.01058] | [−0.02112, −0.01263] |
| Kelly | 0.21031 | 0.19318 | −0.01714 | [−0.02838, −0.00334] | [−0.02674, −0.00756] |

Mean hit rates rose by 3.20 and 2.31 percentage points, respectively. The share of decisions with regret at least $\log_{10}(2)$ fell by 2.17 and 2.58 percentage points.

## What training data entered the comparison?

The [archived predictions](results/references_series/README.md) used eight outer chemical-series splits. The matched references had access to additional historical labels from five training series, with two further series for validation and the remaining series held out. CycDelta refit its prediction network on quantitative differences. ncAA-RepDistill fit a new readout on frozen structural embeddings. The original archive identifies 3,709 of 4,272 option pairs with at least one endpoint represented in the known unlabeled Phase 2 adaptation set. Excluding exposed menus left 56 rankable parents in that audit. B106 uses the full development population. Its matched budget counts new within-study measurements. It excludes the costs of historical model fitting.

## Reproduce

From the B_PAMPA directory, use a fresh output folder.

```bash
python scripts/prior_benchmark.py --out runs/b106 --threads 1
```

The run checks five Git input blobs, both B103 schedule digests, 22,060 parent-level values for ten cold arms across all 1,103 rankable parents and 192 B103 reference values. The calibration experiment includes 636 Townsend and 458 Kelly parents.

[Plan](results/prior_benchmark/plan.json) · [Schedules](results/prior_benchmark/schedules.json) · [Cold replay](results/prior_benchmark/cold_replay.csv) · [B103 replay](results/prior_benchmark/replay.csv) · [Means by budget](results/prior_benchmark/means.csv) · [Paired contrasts](results/prior_benchmark/contrasts.csv) · [Kernel summary](results/prior_benchmark/kernel_summary.csv) · [Checks](results/prior_benchmark/status.json)
