# B103 follow-up · Does shared prediction coverage change the result?

The historical model comparison requires predictions for every measured option of a parent from all three archived models. The structural decoders use no pretrained scores. We can therefore evaluate them on every rankable parent in the frozen two-study table.

| Population | Townsend | Kelly | Other studies | Total |
| --- | ---: | ---: | ---: | ---: |
| Historical model comparison | 636 | 458 | 9 | 1,103 |
| Historical two-study experiment | 636 | 458 | 0 | 1,094 |
| Expanded two-study experiment | 645 | 458 | 0 | 1,103 |

The two 1,103-parent populations differ. The expansion adds nine Townsend parents with two measured options each. All lie in five existing protocol groups. They supply nine distinct stripped backbones with no shared ID or stereospecific graph with the historical Townsend menus. All 18 additional options pass the ring parsing and atom-numbering check.

## Separate the effects of changing queries, references and folds

1. **Fixed purchases.** Preserve every historical protocol assignment and reference order. Each added query joins the held-out fold of its own protocol. Existing queries have the same measurements as before. This isolates the effect of adding queries.
2. **Reselected purchases.** Keep all protocol assignments fixed. The nine added menus can now serve as references when their protocols are outside the query fold. We added this intermediate comparison after the first run showed a change in exchange D-opt performance.
3. **Rebuilt layouts.** Rebalance protocol folds by the expanded parent counts and select references afresh. Kelly has the same panels and assignments throughout.

The comparison uses the original kernel with measured differences under greedy D-opt, exchange D-opt and the B46 random scheme. A second comparison uses the B103 direction-averaged state kernel with the signs of measured differences and exchange D-opt orders. Its corresponding random comparator uses the same decoder. The primary unit is a query parent. Each entry averages eight prefixes and 20 layouts. Random loss averages decisions across 32 independently scored schedules. Lower log10 PAMPA regret is better.

## Results

Adding the nine queries changed mean B103 regret by only +0.00019 in Townsend. **Making the nine menus available for purchase cut the B103 advantage over the original exchange decoder approximately in half.** The original decoder improved when it gained access to those references. B103 changed little.

| Query set | Random, original | Greedy, original | Exchange, original | Exchange, B103 | Random, B103 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Townsend 636, historical | 0.17101 | 0.14115 | 0.14437 | 0.12419 | 0.16720 |
| Townsend 645, fixed | 0.17027 | 0.14137 | 0.14445 | 0.12439 | 0.16638 |
| Townsend 645, reselected | 0.17122 | 0.13773 | 0.13493 | 0.12468 | 0.16674 |
| Townsend 645, rebuilt | 0.17121 | 0.13488 | 0.13401 | 0.12398 | 0.16647 |
| Kelly 458, unchanged | 0.22680 | 0.20956 | 0.20334 | 0.17855 | 0.22612 |

On the same 645 parents, B103 minus the original exchange decoder changed from −0.02007 with fixed orders to −0.01025 after reselecting references. The change was +0.00982 [95% protocol interval +0.00402, +0.01592]. Rebuilding layouts moved the contrast by a further +0.00022 [−0.00235, +0.00249]. The final contrast was −0.01003 [−0.01805, −0.00062] in Townsend and −0.02479 [−0.04582, +0.00142] in Kelly. Intervals use 5,000 paired reweightings of protocols conditional on each design.

Three of the nine added reference menus appeared in reselected exchange orders. At least one appeared in 88 of the 100 folds, with the most frequent in 70. Under rebuilt layouts those counts were 85 and 67. This concentration helps explain why eligibility can matter even when few query parents are added.

### The nine additional queries

| Townsend additions only | Random, original | Greedy, original | Exchange, original | Exchange, B103 | Random, B103 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fixed | 0.11834 | 0.15704 | 0.15057 | 0.13817 | 0.10827 |
| Reselected | 0.11799 | 0.14665 | 0.14313 | 0.13663 | 0.10922 |
| Rebuilt | 0.11959 | 0.14427 | 0.14360 | 0.13540 | 0.11101 |

The nine added parents had lower mean regret with random references under both decoders. The average advantage of D-opt on the full population therefore conceals a reversal in this small subgroup. These nine parents belong to the existing Townsend study and the subgroup comparison is descriptive.

## Reproduction

Run from B_PAMPA with the archived B98 and B103 summaries in place.

```bash
python scripts/expanded_census.py --out runs/expanded_census --threads 1
```

All 288 B98 budget-specific endpoints and 48 B103 integrated endpoints reproduced. The runner checks purchase-order hashes and disjointness, then writes the [schedule commitments](results/expanded_census/plan.json), [coverage](results/expanded_census/coverage.csv), [mean outcomes](results/expanded_census/means.csv), [paired contrasts](results/expanded_census/contrasts.csv), [changes between designs](results/expanded_census/changes.csv) and [checksums](results/expanded_census/status.json).
