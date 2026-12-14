# Lock a purchase plan and score the decisions

This two-stage command works on anonymous numeric menus. The example is fictitious. No prospective outcomes have been collected by this tool.

## 1. Commit the allocation before seeing outcomes

Run from B_PAMPA with the repository dependencies and Python assertions enabled. The plan needs only the inventory and settings.

~~~sh
example=examples/sealed_policy
sha=$(python scripts/sealed_policy.py plan \
  --menus "$example/menus.csv" --budget 3 --price 1 \
  --pair-sd 0.5 --radius 0.05 --out runs/example/plan.json)
printf '%s\n' "$sha"
~~~

Preserve the printed SHA-256 digest independently of the plan, together with the declared inventory, prior provenance, budget, radius, score direction and evaluation protocol. A separate custodian can retain or timestamp the digest before releasing any values. The digest detects later changes relative to that copy. Alone it establishes neither timing nor blindness. The software cannot detect outcomes encoded in a prior or concealed in identifiers.

Use exactly the UTF-8 CSV headers in the example. Leading and trailing spaces, blank fields, extra columns, repeated option or product IDs within a menu and nonfinite numbers are rejected.

- **menu_id, option_id, product_id** identify a choice set, an option local to that set and a reusable item. IDs begin with an ASCII letter or digit and may also contain dots, underscores and hyphens. Reuse a product ID across menus only for the same read and the same evaluation value. Reuse costs one purchase total.
- **weight** is a positive menu weight repeated on every row of that menu. Distinct menu weights sum to one.
- **prior** is a fixed score, centered to sum to zero within each menu. Higher is better throughout. Scores within 10⁻⁷ of the largest receive equal probability. For a flat prior enter zeros. For a quantity to minimize, negate the prior, reads and outcomes consistently before both stages.
- **pair-sd** is the positive working standard deviation of a difference between distinct products. The planning covariance has diagonal 0.5, covariance 0.5 for duplicate slots and zero otherwise, scaled by the squared pair SD. **radius** is a separate nonnegative absolute error allowance for each purchased value. Both scales use the same units as the prior and outcomes.
- **budget** and **price** are integer units. Price is positive. The budget may allow zero through 16 distinct purchases. Even one affordable purchase can yield zero spend when no comparison is possible. The command limits connected groups of overlapping menus to 12 distinct products because the planner enumerates subsets. It builds a dense covariance matrix for the full inventory.

The command sorts rows by menu and option ID. It calls the original safe objective in `direct_guarantee.design` and the exact component knapsack in `budget_joint`. The working Gaussian objective estimates a lower bound on expected protected improvement. The plan lists the selected product IDs, spend, objective and hashes of the inventory and three source files. Use the same code and numeric environment for scoring. Reordering the inventory changes its raw hash.

## 2. Score the sealed choices

Only the listed purchases enter **reads.csv**, one row per unique ID with columns `product_id,read`. Use just the header for an empty purchase. A separate evaluator supplies **outcomes.csv** with columns `product_id,outcome` and exactly one row per unique product in the entire inventory, including purchased products. Full evaluation outcomes are needed to measure regret and are excluded from the decision budget. Account separately for their cost if they are unavailable.

~~~sh
python scripts/sealed_policy.py score \
  --menus "$example/menus.csv" --lock runs/example/plan.json --sha256 "$sha" \
  --reads "$example/reads.csv" --outcomes "$example/outcomes.csv" \
  --out runs/example/score.json
python -m unittest discover -s tests -p test_sealed_policy.py -v
~~~

Use the original retained digest in place of the shell variable in a new session. Both commands refuse to overwrite an existing output. The score command checks the digest, regenerates the allocation, checks exact purchased IDs, calls `direct_guarantee.protected` and hashes the resulting decisions before opening the outcome file. It preserves the probability of each unmeasured option. Prior mass on a measured option moves only when its upper endpoint falls strictly below the largest measured lower endpoint.

The report includes per-menu and weighted regret and hit probabilities under the fixed prior and protected choices. Gain equals prior regret minus protected regret. The conditional bound applies to gain when all purchased outcomes are within their intervals. If a value lies outside, the report lists its ID, marks affected menus and keeps the realized results, including losses. The bound does not concern hit probability.

In the example, P2 is shared across A and B. The planner buys P1, P2 and P3. Weighted regret falls from 0.32625 to 0.01500, a gain of 0.31125 against a conditional bound of 0.25500. Menu C retains its prior. These numbers check the calculation only.
