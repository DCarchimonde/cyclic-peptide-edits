# Structural sources of the B114e acquisition effect

In both studies, the mean regret for B114e was lower than for both D-opt references at every budget. The benefit depended on the reference library. When only six-unit Townsend structures were available for both queries and measurements, the mean effect reversed against both baselines.

## Effects by query family

All changes below subtract control regret from B114e regret. A negative change favors B114e. Shares use the signed, parent-weighted contribution relative to exchange D-opt. Each parent contributes its mean over 20 layouts and eight budgets.

| Study and family | Parents | Protocols | Change vs greedy | Change vs exchange | Share vs exchange |
|---|---:|---:|---:|---:|---:|
| Townsend, six-unit | 231 | 12 | −0.01071 | −0.01132 | 25.9% |
| Townsend, seven-unit | 405 | 24 | −0.01378 | −0.01849 | 74.1% |
| Kelly, L1 | 335 | 16 | −0.02564 | −0.02226 | 50.5% |
| Kelly, L2 | 39 | 1 | −0.00728 | −0.00308 | 0.8% |
| Kelly, L3 | 62 | 1 | −0.13430 | −0.11009 | 46.2% |
| Kelly, L4 | 22 | 1 | −0.01911 | −0.01681 | 2.5% |

Against exchange D-opt, 24 of 36 Townsend protocols and 16 of 19 Kelly protocols had lower integrated regret. Townsend's largest individual contribution came from the 22 parents in `hepta:P:Me_dA:dP` (−0.0032 of the study's −0.0159). In Kelly, L3 provided 46.2% of the gain from 13.5% of the parents. L1 and L3 together provided 96.7%. Removing L3 queries but keeping all purchases fixed left a change of −0.02007 (95% protocol interval −0.03414 to −0.00315). No single query family was necessary for the direction of the difference against either baseline.

## Budget profile

| Paid measurements | Townsend vs greedy | Townsend vs exchange | Kelly vs greedy | Kelly vs exchange |
|---:|---:|---:|---:|---:|
| 2 | −0.00432 | −0.00515 | −0.04084 | −0.04084 |
| 4 | −0.01425 | −0.02253 | −0.05097 | −0.04543 |
| 6 | −0.01395 | −0.01829 | −0.04020 | −0.04215 |
| 8 | −0.01188 | −0.01614 | −0.03442 | −0.03060 |
| 10 | −0.01364 | −0.01804 | −0.03851 | −0.02019 |
| 12 | −0.01396 | −0.01667 | −0.03759 | −0.02476 |
| 14 | −0.01508 | −0.01752 | −0.03641 | −0.02721 |
| 16 | −0.01422 | −0.01274 | −0.02880 | −0.02685 |
| Mean | −0.01266 | −0.01588 | −0.03847 | −0.03225 |

The largest observed reduction relative to exchange occurred at four measurements in both studies. The 95% pointwise protocol intervals excluded zero for 31 of the 32 budget comparisons. The exception was Kelly at ten measurements against exchange (−0.03996 to +0.00456). These estimates share parents and nested schedules. Only the integrated effects enter the original comparison rule.

## Joint removal and reacquisition

The following stress test removes the named family from both the target population and the reference pool. Each method reselects its eight pairs. The B114e coefficient stays fixed at the value estimated from the complete library of unlabeled structures. Intervals describe protocol resampling of the remaining target parents.

| Family removed | Retained parents | Change vs greedy [95%] | Change vs exchange [95%] |
|---|---:|---:|---:|
| Townsend, six-unit | 405 | −0.01209 [−0.02649, +0.00372] | −0.00256 [−0.01347, +0.00947] |
| Townsend, seven-unit | 231 | +0.01116 [+0.00400, +0.01901] | +0.00846 [+0.00096, +0.01625] |
| Kelly, L1 | 123 | Infeasible | Infeasible |
| Kelly, L2 | 419 | −0.03980 [−0.06973, −0.01120] | −0.03196 [−0.05595, −0.00628] |
| Kelly, L3 | 396 | −0.03252 [−0.05772, −0.00949] | −0.03043 [−0.05494, −0.00778] |
| Kelly, L4 | 436 | −0.03425 [−0.05251, −0.01508] | −0.02911 [−0.04181, −0.01362] |

With L1 removed, five of 54 nonempty layouts had fewer than eight eligible backbones. These layouts covered 374 parent-by-layout evaluations. Omitting them would change the repeated-query estimand, so the joint-deletion comparison is unavailable. With purchases fixed, dropping L1 queries gave −0.05948 versus exchange based on only three remaining protocols.

The reversal in the six-unit Townsend subset limits the interpretation to settings with a reference collection like the one tested. Removing a family changes pool size and structural mix together, so this analysis cannot isolate a specific cause of the reversal.

## Which terms explain the observed selections?

The full-library structural coefficients were 0 in Townsend and 0.382808 in Kelly. In Townsend the main method exactly reproduced B115 positive spectral exchange. The change relative to the signed B115 version was +0.00101 (95% protocol interval −0.00005 to +0.00214). In Kelly the main change relative to positive spectral exchange was −0.03393 (−0.05201 to −0.01538). Relative to the distance-normalized NH ranking B117, Kelly changed by −0.00238 (−0.01336 to +0.00834). In these data the latter comparison does not distinguish the continuous rule from NH ranking alone. The B118 schedule matched B115 signed exchange in all 100 Townsend layouts and B117 NH ranking in all 100 Kelly layouts.

## Reproduction

Run `python scripts/structure_strata.py --out results/structure_strata_replay` from the B_PAMPA directory with the four archived result folders present. This implementation reconstructs cyclic neighbor counts and the structural coefficient directly, and uses the existing eligibility and D-opt utilities. For the full pools the 14 study-by-method schedule digests matched their recorded values. The largest discrepancy in 822 archived and additive checks was 1.11 × 10⁻¹⁶.

In `results/structure_strata`, `means.csv` and `effects.csv` contain complete budget curves and paired comparisons. Cost zero denotes the budget mean. The `scope` field distinguishes pooled, family, protocol, query-only omission, and joint omission analyses. The `level` field names the omitted family for either omission scope. `availability.csv` records eligibility failures, `certificates.csv` holds the structural coefficients, and `layouts.csv` tracks B118 branch choices. The two overlap indicators in that file compare B118 with B117 binary and B115 signed exchange.

## Initial analysis plan

Reconstruct the four acquisition rules on both archived study layouts and compare their schedule digests with their original records. Use the original quantitative readout at all eight measurement budgets. The four rules are exchange D-opt, B115 signed exchange, B117 unfiltered NH contrast divided by regularized structural contrast, and B118 requiring eight distinct backbones with the same maximal redistribution before switching from B115. For each held-out parent, average first-choice regret, hit and large-loss indicators over the 20 layouts, then average over parents. The integrated result averages the eight budgets. Report each protocol and the following prespecified groupings.

- Townsend contains the hexa and hepta protocol families.
- Kelly contains L1, L2, L3 and L4. Keep all 16 L1 protocols distinct for protocol resampling.

Use the paired change in regret, with negative indicating improvement. A stratum's signed contribution is its mean change times its fraction of the study's query parents. Average these contributions over budgets to recover the integrated effect. Quantify both the B115 correction to exchange and the incremental B118 effect relative to B115. Record which branch is used on each layout. Check each decision against the unstratified archive.

First remove each stratum from the analysis of query parents while holding purchases and predictions fixed. This isolates the effect of the population mixture. As a distinct stress test, remove the same stratum from both query and reference pools and rerun all four schedules. Preserve the archived eligibility restrictions. If any nonempty query layout cannot supply eight distinct eligible backbones, report that joint deletion as infeasible. Intervals use paired protocol resampling within each retained population, with the original seed and 5,000 draws. A single protocol provides no estimate of between-protocol uncertainty. These post hoc diagnostics examine within-study heterogeneity.

## Extension before scoring strata

The paper's primary comparison uses B114e leading exchange against both D-opt controls. Add this method, greedy D-opt and positive spectral exchange to the original four rules. Compute the alignment coefficient once on each complete unlabeled catalogue. Hold it fixed even during joint deletion. Keep the original eligibility rules and query assignments. Thus joint deletion tests the absence of measurements and query targets from one family given the original structural information.
