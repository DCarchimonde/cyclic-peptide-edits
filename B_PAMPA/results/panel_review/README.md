# B73–B78 development results

These are selected summaries from the completed local run. The score is integrated opportunity loss in log10 PAMPA units. Smaller is better. Both studies were used in development.

| Study | Query parents | Projected panels | Matched volume panels | Greedy D-opt | Exchange D-opt |
|---|---:|---:|---:|---:|---:|
| Townsend | 636 | 0.178228 | 0.197979 | 0.141146 | 0.144368 |
| Kelly | 458 | 0.234983 | 0.242586 | 0.209559 | 0.203343 |

All 192 control quantities replayed. The new selector used extensions in 200 of 200 folds. Its paired loss differences against matched volume panels were −0.019752 and −0.007603, with protocol reweighting intervals [−0.034178, −0.006048] and [−0.024268, 0.008103]. Neither study improved on either original D-opt comparator. The joint criterion failed.

The corresponding no-extension search yielded 0.152570 and 0.214707. Allowing extensions changed early choices too, so this comparison cannot isolate the marginal value of adding another site after a fixed start.

The retrospective B73 audit of 6,110 B68 orders found a plan beating both anchors in 99/100 and 100/100 folds. The B68 learned selector achieved this in 20/100 and 40/100. These are repeated folds on the same two studies. The hindsight best plans used test outcomes and are excluded from method performance. B77 and B78 did not validate any new study.

See the [protocol](../../PANEL_DESIGN.md), [effects](panel_effects.csv), [cluster intervals](panel_intervals.csv), [gains and costs](panel_costs.csv), [status](panel_status.json) and [retrospective audit](audit_summary.csv). Original report hashes describe local bytes before line ending normalization. Raw inputs, order files and supplementary workbooks remain outside this summary.
