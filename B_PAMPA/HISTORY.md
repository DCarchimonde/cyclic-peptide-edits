# B36–B92 · Which choices helped site selection?

The two development studies contain 636 Townsend and 458 Kelly parents. Each decision recommends one of the measured sites for adding a backbone N-methyl group. Regret is the shortfall from the best measured site in log10 PAMPA. Lower is better. The 20 layouts repeatedly partition the same parents into five protocol-blocked folds. Intervals reweight protocols after averaging layouts within parent.

## What helped at 16 measurements?

[Requiring agreement after each single-pair deletion](results/switch_review/guard_effects.csv) increased regret relative to the full update with a chem_site prior. With the same Trace purchases, [all four starting models](results/reference_review/prior_effects.csv) improved after updating in each study. The zero prior starts with uniform choices.

| Study | Deletion guard − full update | Zero prior before | Zero prior after |
| --- | ---: | ---: | ---: |
| Townsend | +0.00740 | 0.20244 | 0.13699 |
| Kelly | +0.02091 | 0.24008 | 0.20203 |

The [B45 label check](results/diagnostic_review/signs_clusters.csv) holds the eight measured pairs fixed and averages losses over all 256 assignments of the two measured values within each pair. The [B50 query swap](results/transfer_review/swap_clusters.csv) holds out two folds at once and uses the same eligible pool to design each order for either the intended query structures or the partner fold. The [B51 comparison](results/transfer_review/curve_integrated.csv) averages eight budgets from 2 to 16 measured variants. Each cell shows a paired difference and its conditional 95% interval.

| Study | Observed − reassigned labels at 16 | Matched − swapped at 16 | Trace − random across budgets |
| --- | ---: | ---: | ---: |
| Townsend | −0.06442 [−0.08252, −0.04670] | −0.00835 [−0.01443, −0.00228] | −0.02507 [−0.03618, −0.01466] |
| Kelly | −0.03798 [−0.05385, −0.02039] | −0.01909 [−0.03302, −0.00273] | −0.00672 [−0.01775, +0.00565] |

### Exploratory decomposition of B50

In most [fold pairs](results/transfer_review/swap_pairs.csv), one of the two schedules had lower regret on both query folds. The matched strategy still helped on average. A coin chooses one of the two schedules with equal probability, making its expected difference from matching half the swap contrast. The hindsight rule picks whichever common schedule has smaller total regret over the two folds using the observed outcomes. It measures how much a perfect selector could gain. Each evaluated fold has a 16-measurement allowance. Counts describe the 200 fold pairs per study. Differences weight parents equally over the full analysis.

| Study | Each prefers its own | Same schedule wins both | Each prefers the other's | Matched − coin | Matched − hindsight |
| --- | ---: | ---: | ---: | ---: | ---: |
| Townsend | 57 | 120 | 23 | −0.00417 | +0.01178 |
| Kelly | 69 | 118 | 13 | −0.00955 | +0.01048 |

## Which acquisition objective performed best across budgets?

Among the listed methods, greedy D-opt minimized mean regret in Townsend and exchange D-opt in Kelly. Each of the six subsequent designs missed at least one required comparison. The final column counts contrasts passing all four conditions, a difference below −0.0000001, a negative upper 95% protocol limit and negative differences under equal protocol and equal backbone weights. B55 compared with greedy D-opt alone, B73 also required the matched volume-panel control, and the remaining designs required both D-opt controls in both studies.

| Archive | Method | Townsend | Kelly | Passed |
| --- | --- | ---: | ---: | ---: |
| [B55](results/choice_review/decision_effects.csv) | `random_binary` | 0.171009 | 0.226804 | — |
| [B55](results/choice_review/decision_effects.csv) | `d_opt_binary` | 0.141146 | 0.209559 | — |
| [B55](results/choice_review/decision_effects.csv) | `d_opt_exchange` | 0.144368 | 0.203343 | — |
| [B55](results/choice_review/decision_intervals.csv) | `robust_choice` | 0.164215 | 0.215058 | 0/2 |
| [B62](results/exchange_review/exchange_intervals.csv) | `protocol_exchange` | 0.145828 | 0.207903 | 0/4 |
| [B68](results/policy_review/policy_intervals.csv) | `learned_swap` | 0.146169 | 0.209598 | 0/4 |
| [B73](results/panel_review/panel_intervals.csv) | `projected_panels` | 0.178228 | 0.234983 | 1/6 |
| [B79](results/pilot_review/pilot_intervals.csv) | `conditional_swap` | 0.145471 | 0.213968 | 0/4 |
| [B86](results/transport_review/transport_intervals.csv) | `transport_dp` | 0.177091 | 0.205209 | 0/4 |

## Could transferred scores select the first measurement?

The [B92 audit](results/transport_review/moment_audit.csv) ranked eligible pairs by predicted utility and compared ranks with negative realized regret. Both median within-fold correlations were positive. Yet choosing the highest score incurred more regret than greedy D-opt. The optimizer of the full eight-budget schedule sometimes chose another opening.

| Study | Median Spearman correlation | Top score regret | Greedy regret | Same opening as full schedule |
| --- | ---: | ---: | ---: | ---: |
| Townsend | +0.129 | 0.21280 | 0.15739 | 89/100 |
| Kelly | +0.059 | 0.23591 | 0.21039 | 86/100 |

These results describe reuse of two development studies. The literature review through B92 supplied no independent validation of the full purchase design. The [B98 factorial analysis](VALUE_FACTORIAL.md) separates reference selection from the way the measured contrasts enter the decoder.

Regenerate from B_PAMPA with `python scripts/history.py --results results --out HISTORY.md`.
