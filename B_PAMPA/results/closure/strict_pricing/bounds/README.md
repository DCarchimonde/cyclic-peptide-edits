# Repeat uncertainty and the cost of a target

We keep the point-read recommendations of [four policies at eight caps](../results/cells.csv) on the 21 time-screened menus. The evaluation is a hypothetical new reading of **every** product. Each of the 42 distinct products can change by up to r in log units. A product that appears in two menus must change by the same amount in both. A common additive offset within a source has no effect on regret. Simultaneous inclusion in this box is an assumption. We have no empirical coverage probability for it.

## Computing worst repeat regret

Take one connected component of products joined by shared menus. A joint action chooses one product per menu. Its vector gives each product the sum of the original within-team weights of menus that selected it. Collect these vectors as columns of W. For an evaluation vector y and a probability vector p over the joint actions, expected regret is

$$R(p,y)=\max_j (y^\top W)_j - y^\top Wp.$$

This is convex and piecewise linear in y. A maximum over a box is attained at a corner. We enumerate the product signs at all corners. For fixed recommendations the product distribution of menu choices reproduces the original marginal probabilities and therefore the same expected loss. At zero width, all 256 team-level values match the earlier calculation to within 1e-10.

The ideal lower bound grants the policy all 42 first readings and allows its probability vector to depend on r. A matrix L records regret for each corner and each joint action. Minimize t subject to nonnegative p summing to one and every element of Lp at most t. The dual chooses a distribution over corners. The best response to that distribution cannot have larger regret than the minimax value. The program checks both bounds. An action with zero regret at every corner certifies optimality directly since regret is nonnegative. The adversary sees the policy, without observing the sampled action. Components and teams have disjoint evaluation variables, so their worst cases can coincide. Each team's minimum can also be achieved simultaneously.

We report the mean across eight teams and the largest seven-team mean after omitting any one. The latter drops the smallest of the eight worst-case team losses. All cost calculations retain eight teams. For each policy the admissible boxes are nested, so the optimum worst loss cannot decrease as r increases. We use 29 bisections on [0, 0.25] to locate the transition at a retrospective target of 0.02. Bounds are numerical and subject to solver tolerance.

| First readings and recommendation | Limiting r for eight-team mean | Limiting r for every deletion |
|---|---:|---:|
| 26, fixed direct model | 0.01516 | 0.00507 |
| 31, fixed direct model or protected plan | 0.03848 | 0.03331 |
| All 42, best randomized choice at each r | 0.05926 | 0.05648 |

The two first rows concern existing plans. Failure of one plan does not exclude another allocation of the same size. The final row gives a limit on any policy using only the first readings under this uncertainty set. At r = 0.05, full information still permits worst seven-team mean 0.01290. Among the 32 fixed policies, the smallest qualifying panel uses 39 products. The [earlier width analysis](../README.md) instead changes the decision rules and evaluates them on unchanged values. The two questions lead to different results.

## Files

- [396 evaluations](repeat_profiles.csv) cover 32 fixed policies plus the full-information benchmark at 12 widths.
- [66 threshold checks](repeat_thresholds.csv) record both criteria. Blank bounds indicate failure already at width zero.
- [Service scenarios](fee_scenarios.csv) select the least expensive qualifying plan among the 32 tested at each width and criterion. Ties use the smaller worst loss, then cap, then policy name. A missing count means no fixed plan qualified. Multiply distinct measurements by the [listed CNY 800 fee](../../pricing/evidence/schedules.csv). These amounts exclude synthesis, repeat runs, failures and evaluation. No saving is claimed.
- [Code](../repeat_bound.py) uses the archived choice weights, covariance and first reads. Run from B_PAMPA with the pinned Python dependencies.

~~~sh
python -B results/closure/strict_pricing/repeat_bound.py --out runs/repeat_bound
~~~
