# Transfer of reference selection to formula-isomer decisions

The archived query-aware order and both D-opt orders picked **the same reference pairs in the same order** for all six publications at each radius. All 96 source, radius and prefix comparisons therefore tie regardless of the outcome values. This agreement was visible when the structural orders were frozen. The experiment provides no evidence that the original order improves on D-opt.

The study covers 40 target products in 16 within-publication formula groups. The reference bank had 19 binary menus on 15 distinct stereochemical backbones and 34 distinct products. Its parent and product structures had no exact matches to targets on either full or demethylated graphs with or without stereochemistry. The bank came from the original eight-cluster pool. Only seven clusters supplied eligible binary menus. The new groups contain formula isomers and do not establish replication of single-edit site selection.

Regret is averaged equally over menus within each source, then equally over sources. Prefix means weight the budgets of one through eight pairs equally. The final prefix used 16 distinct reference products per publication. Uniform selection cost zero and gave regret 0.218596 with hit probability 0.437963.

| Kernel and panel | Mean prefix regret | Final regret | Mean hit | Final hit |
|---|---:|---:|---:|---:|
| Radius 2, all three original orders | 0.226213 | 0.218901 | 0.447222 | 0.411111 |
| Radius 2, diagnostic variance reduction | 0.335763 | 0.323491 | 0.223611 | 0.244444 |
| Radius 3, all three original orders | 0.200482 | 0.213929 | 0.384722 | 0.461111 |
| Radius 3, diagnostic variance reduction | 0.262369 | 0.264499 | 0.340972 | 0.344444 |

The pooled 19-pair model gave regret 0.260840 at radius two and 0.268943 at radius three. The main radius-two prefix comparison with uniform favored the common panel in the three LiteFold sources (0.190972 against 0.199537) and favored uniform in the three SWE sources (0.261455 against 0.237655). Omitting Cooper gave 0.237029 against 0.218460. The separate radius-three sensitivity had lower overall regret than uniform, yet the original order and both D-opt controls remained tied.

The variance-only diagnostic was introduced after observing structural agreement and before target scoring. Omitting the volume term changed 46 of 48 radius-two and all 48 radius-three prefix sets relative to greedy D-opt. The alternative orders increased mean regret at both radii. This comparison concerns reference acquisition for new formula-isomer tasks. Directly measuring target products uses a different budget and information set.

The independent reader reconstructed the reference data and recomputed 1,088 menu predictions using set-based Tanimoto similarities and Cholesky solves. The selected IDs matched throughout and the maximum score discrepancy was below 3.4 × 10⁻¹⁴. The scoring outputs also matched a second replay using a cached copy of the earlier reference structures. See FORMULA_REPLAY.md for the reproduction commands and the required integer conversion at the RDKit interface.
