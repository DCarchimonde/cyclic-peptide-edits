# B111 · Can one sublibrary account for the local calibration gain?

After removing any one sublibrary from **both** the query batch and the reference pool, using the mixed ring-state kernel still reduced mean regret in all four study-by-pool combinations. The largest remaining difference in Kelly at 32 available backbones was −0.00458. This was about one third of the original reduction.

| Study | Pool | Intact difference | Range after joint omission | Lower regret with ring context | Largest absolute shift from reselection |
|---|---|---:|---:|---:|---:|
| Townsend | 32 | −0.01328 | [−0.01482, −0.01150] | 36/36 | 0.00113 |
| Kelly | 32 | −0.01327 | [−0.01715, −0.00458] | 19/19 | 0.00456 |
| Townsend | Full | −0.01603 | [−0.02572, −0.00504] | 36/36 | 0.01125 |
| Kelly | Full | −0.01829 | [−0.02496, −0.01287] | 19/19 | 0.00744 |

The contrast is the quantitative ring mixture minus the original quantitative decoder, in log₁₀ PAMPA regret. The intervals above are extrema over the specified omissions. The same query parents occur in many omissions.

## How a deletion affects the design

[B110](QUERY_HETEROGENEITY.md) measures how the query composition affects the overall mean at fixed purchases. Here a sublibrary also disappears as a source of paid references. Use the original B108 layouts and eligibility exclusions. Keep intact the exclusion of any compound, graph or backbone that overlapped the original query set. Remove the designated protocol's reference options. In the 32-backbone setting retain the first 32 surviving backbones from each of the same 16 random permutations, allowing replacements from lower positions. The full setting uses all remaining eligible backbones. Recompute exchange D-opt and supply the same quantitative outcomes to both decoders.

Average eight budgets and the pool draws over 20 visits per parent. Exclude queries from the designated sublibrary before taking the parent mean. The difference between this result and the query-only omission isolates the contribution of reference reselection on the retained set. In a fold containing that sublibrary as a query, it could never supply a reference. Thus the shift from reselection times the retained fraction must equal the donor-only shift computed over the whole population. The program checks this identity for every omission.

All 34 intact draw-level contrasts matched B108. The omission index is zero-based in sorted protocol order within study. [Protocol names and query-only effects](results/query_heterogeneity/protocols.csv) use this order within each study and pool.

## Reproduction

```sh
python scripts/paired_omission.py --out runs/b111 --threads 1
```

[Plan](results/paired_omission/plan.json) · [Orders](results/paired_omission/schedules.json) · [All 110 omissions](results/paired_omission/omissions.csv) · [Ranges](results/paired_omission/summary.csv) · [Replay](results/paired_omission/replay.csv) · [Checks](results/paired_omission/status.json)
