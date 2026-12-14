# B121 · Hold out one complete protocol at a time

## Design fixed before B121 scoring

Test the frozen B114e acquisition rule in a different deployment layout using the same two historical development studies. Hold out each protocol exactly once, with 36 Townsend folds and 19 Kelly folds. Every measured menu in the held-out protocol is a query. Eligible references come from the other protocols. Keep only binary menus and remove shared backbones, molecule IDs and canonical isomeric graphs across parent and variant roles. Require eight different reference backbones and sixteen distinct measured variants for every method.

Use B114e unchanged. Calculate its alignment coefficient once per study from the full set of unlabeled structures. Recompute the spectral objective for each new query list and eligible pool. Compare with the original greedy and exchange D-opt under the same quantitative decoder, ridge 0.25, and costs 2 through 16 in steps of two. As a sensitivity analysis estimate the coefficient from the eligible binary reference pool in each fold. Fix every purchase order before scoring.

Average regret over the eight costs for each query parent. Reweight paired parent losses by protocol using 5,000 bootstrap draws and the B57 seed. Report the central 95% interval, equal-protocol and equal-backbone means, and the worst leave-one-protocol-out mean after scoring. Apply the original four-comparison criterion. Every mean difference must be below −1e−7, with the upper protocol reweighting limit and both equal-cluster means below zero. This is an additional development stress test on previously used outcomes.

## Result

B114e passed both Kelly comparisons. Neither Townsend comparison passed. In Townsend, the average against greedy D-opt was near zero. The mean against exchange D-opt favored B114e, but its upper protocol bootstrap limit was positive. The effect on Townsend depends on which protocols are evaluated together and which references are available.

| Study | B114e regret | Greedy D-opt regret | Exchange D-opt regret |
| --- | ---: | ---: | ---: |
| Townsend | 0.130434 | 0.130285 | 0.155403 |
| Kelly | 0.165615 | 0.208910 | 0.202952 |

All differences below are B114e minus the corresponding D-opt policy. A negative difference favors B114e. The intervals reflect resampling of the scored protocols with their original schedules held fixed.

| Coefficient source | Study | Comparator | Mean change | 95% paired protocol interval | Protocols improved |
| --- | --- | --- | ---: | ---: | ---: |
| Full collection | Townsend | Greedy | +0.000149 | [−0.013347, +0.015926] | 18/36 |
| Full collection | Townsend | Exchange | −0.024969 | [−0.051035, +0.001882] | 22/36 |
| Full collection | Kelly | Greedy | −0.043294 | [−0.078732, −0.006890] | 14/19 |
| Full collection | Kelly | Exchange | −0.037336 | [−0.066537, −0.005459] | 13/19 |
| Eligible pool | Townsend | Greedy | +0.000149 | [−0.013347, +0.015926] | 18/36 |
| Eligible pool | Townsend | Exchange | −0.024969 | [−0.051035, +0.001882] | 22/36 |
| Eligible pool | Kelly | Greedy | −0.039719 | [−0.073764, −0.003984] | 13/19 |
| Eligible pool | Kelly | Exchange | −0.033761 | [−0.062359, −0.001919] | 13/19 |

In Townsend the primary rule performed worse than greedy at costs 4, 6 and 8 and better at the other five costs. It outperformed exchange at all eight costs. In Kelly the primary rule gave lower mean regret than both controls at each cost.

The reference pool contained 512–546 binary menus across 280–294 backbones in Townsend and 313–393 menus across 162–172 backbones in Kelly. The full-collection coefficient was zero in Townsend and 0.38281 in Kelly. Re-estimation on the eligible pool left all Townsend schedules unchanged. In Kelly it gave coefficients from 0.31080 to 0.44495 and changed 16 of 19 schedules.

## Reproduction

From `B_PAMPA`, specify a fresh output directory. The script fixes one computational thread and verifies the B114e selector's digest.

```sh
python scripts/protocol_generalization.py --out "$(mktemp -d)"
```

The [schedule ledger](results/protocol_generalization/schedules.csv) records each fold’s eligibility counts, coefficients and order digests. [Curves](results/protocol_generalization/means.csv) use cost zero for the mean over all eight positive costs. See [paired results](results/protocol_generalization/comparisons.csv) and [individual protocols](results/protocol_generalization/protocols.csv). The [numerical audit](results/protocol_generalization/status.json) checked 1,760 forecast vectors against direct linear solves. The largest absolute discrepancy was 5.55 × 10⁻¹⁶.
