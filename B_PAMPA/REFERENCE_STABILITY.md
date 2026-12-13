# B100 · Do a few recurring donor backbones explain the D-opt advantage?

## Protocol fixed before scoring

The primary comparison removes one donor sublibrary at a time and keeps **every query**. For each study and each of greedy and exchange D-opt, report the range of integrated regret minus random over all sublibraries with any eligible reference. A gain survives every single deletion if the maximum is below −1e−7. Also record how often the answer changes, which purchases are concentrated, and how much both D-opt and the random comparator move. The baseline is the intact pool. Each study is evaluated separately.

The two archived B55 D-opt policies start from the structural contrast kernel. Greedy maximizes conditional variance. Exchange follows this with a forward coordinate pass optimizing the cumulative log determinant. Each fold uses the B28 protocol partition, backbone, molecule and graph exclusions, then removes the unavailable donors. Reselect eight reference pairs on distinct remaining backbones. Filtering the same 32 B46 random permutations by availability before taking one pair per backbone matches the changed pool. A budget of 2k pays for k pairs. The unchanged zero-prior kernel ridge rule uses only these paid differences. Score each random order separately. Average first-choice loss across all eight even budgets from 2 to 16 and all 20 layouts within each parent, then across parents. A negative D-opt minus random difference favors D-opt.

Secondary tests remove each eligible backbone singly, then the most reused 1, 2, 4 and 8 backbones jointly. Rank backbones using only intact D-opt schedules, counting a purchase at position j once for each of the 9−j prefixes containing it. Sum across folds and both policies, resolving ties by backbone ID. Both policies and random lose the same set. Compare with 128 nested removal draws matched on the number of eligible binary reference menus per backbone across the study. Within each such stratum, randomly permute the available backbones and match the strata of the ranked list in order. Use seed 20261214100 with source index and draw. These matches hold the number of removed menus fixed study-wide. Exclusions can still change the effective counts per fold.

This intervention changes only what can be measured. B53 instead omitted sublibraries from both query and donor sets and compared Trace with other policies at 16 measurements. Here a high-use donor's removal tests dependence on the donor even if its own query outcomes are average. Ranges describe finite availability scenarios on two development studies. Across-stream standard errors quantify Monte Carlo error from random purchase orders only.

A secondary analysis motivated by B98 uses only the sign of each paid difference. It uses the same schedules, costs and tie rule. Each contrast compares D-opt with random using the same decoder.

## Findings

All 144 intact B57 quantities replayed. Both D-opt rules had lower average regret than random after every individual removal across 36 Townsend and 19 Kelly donor sublibraries. The same held for the 295 Townsend and 177 Kelly donor backbones considered individually. The table shows integrated regret differences in log₁₀ PAMPA units. The two endpoints in each range are observed extremes over the indicated removals.

| Study | D-opt | Label | Intact | Remove one donor sublibrary | Remove top eight backbones |
|---|---|---|---:|---:|---:|
| Townsend | Greedy | Raw | −0.02986 | [−0.03768, −0.02445] | −0.04448 |
| Townsend | Exchange | Raw | −0.02664 | [−0.03689, −0.02403] | −0.04628 |
| Kelly | Greedy | Raw | −0.01725 | [−0.02217, −0.00974] | −0.00370 |
| Kelly | Exchange | Raw | −0.02346 | [−0.02598, −0.01483] | −0.00381 |
| Townsend | Greedy | Sign | −0.03628 | [−0.04652, −0.02879] | −0.04057 |
| Townsend | Exchange | Sign | −0.03607 | [−0.04400, −0.03335] | −0.04193 |
| Kelly | Greedy | Sign | −0.02683 | [−0.03722, −0.00809] | +0.00757 |
| Kelly | Exchange | Sign | −0.03447 | [−0.03840, −0.01369] | +0.00575 |

**Reference concentration mattered most in Kelly.** Eight backbones accounted for 57.8% of all greedy purchases and 56.1% of exchange purchases in Kelly at 16 measurements. Their joint removal raised sign-only exchange regret from 0.19427 to 0.23525. Random changed from 0.22873 to 0.22950. In 128 menu-count-matched draws removing eight backbones, sign-only exchange always had lower mean loss than random, with a median difference of −0.03038. A matched draw can reuse a high-frequency backbone. Kelly's most reused backbone is the only one with ten eligible menus, so matching that single removal gives the same deletion each time.

The comparison of sign-only with raw magnitudes on identical D-opt orders changes direction under some single removals in both studies. The more consistent finding is the value of D-opt selection at fixed decoder under single removals.

[Finite ranges](results/reference_stability/ranges.csv) · [Removal details](results/reference_stability/omissions.csv) · [Reuse](results/reference_stability/concentration.csv) · [Matched draws](results/reference_stability/targeted.csv) · [Checks](results/reference_stability/status.json)

Removal indices for sublibraries and backbones are zero-based ranks among all sorted study identifiers of the given type. Effective counts use the reciprocal of the sum of squared shares. The code reuses an earlier result for a further pool restriction only when every greedy and exchange winner survives. A single forward exchange pass visits each coordinate exactly once, so these two schedules contain all intermediate winners.

## Which combinations matter?

The Kelly result motivated an exploratory evaluation of **all 256 availability patterns** for the eight high-use backbones in each study. D-opt using raw differences retained lower mean loss than random in every pattern for both studies and both policies. Sign-only D-opt retained lower loss throughout Townsend. In Kelly, sign-only D-opt had higher losses than sign-only random in 20 patterns for greedy and 13 for exchange. Four or more backbones were absent in every reversal, always including the eighth by reuse. These counts describe an exhaustive list with a finite 32-stream comparator. Some margins are small relative to Monte Carlo error.

For Kelly's sign-only exchange rule, removing the eighth backbone alone increased the difference against random by 0.00749. Removing it after the other seven increased that difference by 0.01627. In this setting the order of removal matters for attribution. The marginal report gives each backbone's Shapley value, its mean contribution across all possible removal orders. Their sum equals the change from intact to all eight absent. A positive value means the removal increased D-opt regret relative to random.

[Subset summaries](results/reference_stability/subsets/summary.csv) · [All combinations](results/reference_stability/subsets/subsets.csv) · [Marginal contributions](results/reference_stability/subsets/marginals.csv)

## Reproduction

Run from B_PAMPA. The second command checks its results against the archived B100 omission table.

```sh
python scripts/reference_stability.py --out runs/b100
python scripts/reference_stability_subsets.py --out runs/b100_subsets
```
