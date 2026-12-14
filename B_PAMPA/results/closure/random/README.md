# What would random purchases have achieved at the same spend?

This post hoc audit uses the frozen 40-option, 16-menu formula task. It holds the prior, error radius, menu weights and protected update fixed. It answers a different question from sampling uniformly among allocations tied for a particular optimization objective. No formula, structure or additional label is used to choose the random purchases.

## Findings

The original comparisons give all strategies a common cap. They can consume different numbers of readings. For example, the source-specific kernel plans consume 14 readings for the Gaussian bound, 14 for exposure and 13 for completion. Under the shared cap of ten, the figures are 10, 10 and 9. We matched the actual number used by each method, including its source quotas whenever they apply.

The table uses the archived kernel prior, zero error radius and forward ordering. Unmeasured mean regret is 0.242141. Lower regret is better. Each source has equal weight, split equally among its menus. A hit is the probability assigned to a measured maximum in the full outcome table, allowing the original tolerance of 10⁻⁷. Each randomized row averages over all possible purchase sets under the stated law.

| Allocation | Reads | Sets | Mean regret | Improvement | Hit |
|---|---:|---:|---:|---:|---:|
| Source-specific Gaussian bound | 14 | 1 | 0.099944 | 0.142197 | 0.744444 |
| Same quotas, uniform subsets | 14 | 2,827,440 | 0.088332 | 0.153810 | 0.709410 |
| Same quotas, exclude singleton reads | 14 | 5,670 | 0.063342 | 0.178799 | 0.751455 |
| Pooled Gaussian bound | 10 | 1 | 0.036864 | 0.205278 | 0.827778 |
| Pooled uniform subsets | 10 | 847,660,528 | 0.227729 | 0.014413 | 0.445085 |
| Pooled, exclude singleton reads | 10 | 125,748 | 0.197339 | 0.044802 | 0.512162 |

**With source quotas, both lotteries have lower mean regret than the Gaussian-bound plan.** The source-specific purchases are 2, 2, 4, 2, 2 and 2 in the order of the six sources listed in the original report. All sets fully measure the two binary sources Wang and Hekking. This guarantees some improvement on this outcome table even with random selection. The ordinary lottery has a lower hit rate than the fixed plan despite its lower regret. Under the second lottery, 4,878 of 5,670 sets yield lower regret and 264 tie.

**Under a pooled budget, the direction reverses.** A uniform ten-subset spends an average of 6.599 readings on menus where no second option was purchased. Such readings cannot change the protected recommendation. After conditioning them away, 182 of 125,748 sets have lower regret than the Gaussian-bound plan and 18 tie. Exposure gives the same fixed-plan regret at the same ten readings. This comparison cannot establish an advantage over exposure. The set fractions describe this finite retrospective population. They do not estimate a probability of success on future sources.

The dependence on the prior matters. With a uniform prior the archived local Gaussian-bound plan spent 15 readings and gave 0.071068 regret. The two random means at that spend were 0.093609 and 0.073574. These are sensitivity results on the same targets.

## Calculation

The first law gives every size-k subset equal probability. The second conditions this draw on the event that each menu contributes either zero or at least two readings. A chosen menu of size three can contribute two readings. Each admissible subset still has equal probability. Local lotteries draw independently across sources at the corresponding exact quotas. The pooled lottery fixes only the total. Matching local spend tests the identities bought within each source and leaves the choice of source quotas unchanged.

For every binary or ternary menu we enumerate every local subset, hide the other readings and call the original protected update. At each exact count the dynamic program retains multiplicity and the first two moments of weighted regret and hit. Combining menus multiplies counts and adds their scores. A loss histogram supplies exact win and tie counts at the matched spends. Regret uses integer units of 1/(1,080 × 10⁹), accounting for archived decimal precision, source and menu weights, and prior ties. The reported standard deviations are variation among purchase sets for the same fixed outcomes.

As a check on the first law, any particular local subset of size s from a menu of size m occurs in exactly C(N−m, k−s) global sets of size k. Inclusion–exclusion independently checks the size of the second sample space. A separate standard-library verifier removes all singleton contributions, enumerates the remaining purchases and counts extensions by singleton selections from untouched menus. For b binary and t ternary untouched menus the number adding j such reads is the coefficient of xʲ in (1+2x)ᵇ(1+3x)ᵗ. All 12 primary rows matched with exact integer counts and maximum floating-point discrepancy below 5 × 10⁻¹⁴.

## Reproduction

Run from B_PAMPA with the original formula replay inputs. Use a new replay directory or reuse its locally reconstructed outcomes file. The scripts check the earlier archive without altering it.

~~~sh
python scripts/replay_formula.py --out runs/isomers_01
python scripts/formula_random.py --outcomes runs/isomers_01/formula/work/outcomes.csv --out runs/random
python scripts/verify_formula_random.py --outcomes runs/isomers_01/formula/work/outcomes.csv --results runs/random --out runs/random/independent.json
~~~

* primary.csv compares the historical kernel plans with both lotteries at equal actual spend.
* comparisons.csv covers both priors, all three error radii and all three control policies. Rows with basis actual match purchased counts. Rows with basis cap spend the entire original allowance on the random draw even if the archived plan spent less. The allocation column gives the lottery's source quotas or pooled total.
* pooled_curves.csv includes every feasible pooled count from zero to forty. One read is infeasible when singleton purchases are excluded.
* checks.json and independent.json summarize the arithmetic checks. The column random_minus_plan_regret is positive when the archived plan incurs lower regret. The column random_better counts the fraction of lottery sets with strictly lower regret than that plan.
