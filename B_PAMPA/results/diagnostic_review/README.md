# Paired measurement design and site scoring

These are the B45–B49 summary reports for the frozen single-site PAMPA benchmark. The original batch manifest lists hashes for the returned reports. The large local prediction and purchase ledgers stay with the run. Reproduce with the B_45_Diagnostics configuration described in [LOCAL_RUN.md](../../LOCAL_RUN.md).

## What changes when we choose the reference measurements?

Regret is the difference between the best observed log permeability available for a parent and the value at the selected site. Smaller values are better. The B46 budget counts measured variants in each held-out fold. A budget of 16 buys eight pairs, each on a distinct donor backbone. All arms begin with zero scores and use a common structural kernel. The random reference averages losses from 32 orders after making the decision in each order.

| Study | Parents | Random 16 | Trace 16 | Trace 8 | Trace 16 minus random 16, 95% protocol reweighting interval | Layouts favoring Trace 16 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Townsend | 636 | 0.16039 | 0.13699 | 0.14591 | −0.02340 [−0.03273, −0.01515] | 18/20 |
| Kelly | 458 | 0.21980 | 0.20203 | 0.22763 | −0.01776 [−0.03159, +0.00091] | 16/20 |

See [budget effects](budget_effects.csv) for the complete comparisons and [cluster results](budget_clusters.csv) for protocol and backbone reweighting. Both studies favor Trace over random on average at 16. At 8 the contrast against random at 16 changes sign between studies. The nearest-query policy at 16 also achieves lower mean regret than Trace in Kelly. These data do not establish a general saving of half the measurements or a consistently best strategy.

The 20 layouts reuse parents. Reweighting conditions on fixed decisions after averaging layouts within parent. It cannot capture changes to the purchase order after excluding a sublibrary. B50–B53 investigate query substitution, budget curves, previously inspected literature cases and re-selection following omission of each protocol.

## Other diagnostics

- B45 uses the measured directions of eight paired differences and compares with all 256 sign assignments. See [sign effects](signs_effects.csv).
- B47 holds acquisition fixed and changes scoring features. Product-only scoring has lower mean regret in Townsend and higher mean regret in Kelly. See [feature effects](feature_effects.csv).
- B48 varies a hypothetical bound on measurement error. This is a sensitivity analysis under fixed acquisition. See [sensitivity curves](sensitivity_curves.csv).
- B49 finds no ambiguous eligible mappings in the 1,103-parent census. The separate Thorpe 4.5 example has a mapping-sensitive ordering. See [mapping summary](map_summary.csv) and [Thorpe report](map_thorpe.csv).

The 1,103-parent mapping census includes smaller series outside the 1,094-parent two-study experiment. The two studies have been used in earlier analyses. The diagnostic results are retrospective.
