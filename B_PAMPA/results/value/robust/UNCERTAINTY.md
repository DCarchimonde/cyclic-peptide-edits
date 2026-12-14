# How large a perturbation erases the archived comparison?

The cross-team analysis reuses 46 source-specific measured values across 52 slots, 23 menus and eight held-out teams. Each value gets one shift, shared wherever it enters a reference, a query or a repeated product. The archived fingerprint decoder and all acquisition orders are fixed. The primary loss is the gap from the highest query value, averaged equally over eight budgets, then menus within backbone, backbones within source, sources within team and teams. Positive differences below favor the leading order.

| Historical loss | Leading | Greedy D-opt | Exchange D-opt |
|---|---:|---:|---:|
| Eight-budget mean | 0.080625 | 0.107943 | 0.108099 |
| First pair only | 0.021146 | 0.095972 | 0.095972 |

## Main result

We minimized the size of a shared shift vector that would let **both** controls match or beat leading in the same replay. The lower bound comes from a mixed-integer optimization. The upper bound comes from a saved vector that strictly reversed both comparisons under the original decoder. The brackets below round outwards.

| Allowed changes | Metric | Lower | Replayed upper |
|---|---|---:|---:|
| All 46 products, maximum absolute log shift | Eight-budget mean | 0.0100209 | 0.0100213 |
| All 46 products, maximum absolute log shift | First pair | 0.0099930 | 0.0099931 |
| Thorpe only, maximum shift in multiples of each reported SD | Eight-budget mean | 1.18407 | 1.18409 |
| Thorpe only, maximum shift in multiples of each reported SD | First pair | 0.22237 | 0.22238 |

For the all-product mean, losing the first of the two comparisons requires at least 0.0100142 by the numerical lower bounds for the individual controls. The common witness at 0.0100213 already overturns both. The scale is an adversarial sensitivity measure for this archive. The 0.01 neighborhood has no universal experimental interpretation.

The Thorpe calculation fixes all other products. Each of the six Thorpe shifts has its own scale from [Table 1, log Papp](https://pmc.ncbi.nlm.nih.gov/articles/PMC11348715/#tab1). The mean advantage survives variation within one such SD per product against either comparator under this model. A shift of approximately 0.22238 SD suffices to reverse both first-pair results. The reported SDs describe dispersion. They do not identify the sampling error of the means or the covariance of their differences.

## What drives a reversal?

We applied two changes separately to each binary menu, replacing its values with their midpoint or exchanging them. The results propagate to other menus sharing a product. Each experiment changes reference inputs, target values, or both. The latter uses one consistent archive. With both roles changed the leading order retained both mean wins under 19 of 19 midpoint substitutions and 17 of 19 exchanges. The two failures involved the starred Marelli comparison and Thorpe 1.2 versus 1.3. These 19 checks are dependent sensitivity scenarios. Swapping a 0.63-unit contrast is a severe intervention.

Thorpe 5.4 versus 5.3 has a 0.02-unit gap and starts six of eight leading orders. Exchanging the two values changes first-pair leading loss from 0.021146 to 0.146354, against 0.096597 for either control. The eight-budget mean remains favorable at 0.098854 versus 0.108568 and 0.108724. When the exchange is confined to references, first-pair leading loss rises to 0.146979. Confined to targets it is 0.020521.

## Bounding the loss

For a given policy, menu and prefix, write option scores as linear forms in the unique reference values. The coefficient vectors include the original ridge 0.25 and add terms for each reused product. Held-out product coefficients are zero. For option pair i,j with coefficient difference d and absolute radii h, the attainable score margin runs from dᵀy − |d|ᵀh to dᵀy + |d|ᵀh. An option cannot tie for best if a competitor always beats it by more than 10⁻⁷. The best-query term cancels in each paired loss difference. Among remaining possible leading and comparator selections, bound every query-value difference using the two product radii, with exact cancellation for the same product. Weighted sums of the cellwise minima and maxima give conservative bounds. At ±0.005 per product, the eight-budget gains are at least 0.019670 against greedy and 0.019618 against exchange. Independent cellwise bounds become loose when the same product affects many cells.

The joint optimization addresses this dependence. For each cell, binary variables select a top scorer and the full set within 10⁻⁷ of its score. Conditional linear constraints require it to be top and all members to satisfy the tie rule. Outside this set an option must fall more than 10⁻⁷ below the top. Replacing the strict inequality by a closed one enlarges the feasible set, giving a lower bound on the radius. Each branch contributes the average perturbed query value over its tied options. For a selected branch z and its normalized average shift a in [−1,1], enforce |v| ≤ z and |v − a| ≤ 1 − z. Then v = za. We minimize the common radius subject to the weighted leading payoff being at most the specified comparator payoff for every requested comparator. The tie sets and candidate winners are screened using the outer search box, which contains the replayed witness.

For a witness, move tie thresholds inward by 10⁻⁹ and require both gains to be at most −10⁻⁸. We replay the shifts from disk with the original Cholesky implementation and a separate linear-coefficient implementation. The dual bounds use floating-point HiGHS tolerances. They provide numerical evidence, without a formal exact-arithmetic certificate. Replaying a boundary solution of the relaxed problem can give a different winner.

## Two diagnostics

An exploratory rule keeps the original choice only if its lower pairwise margin against every alternative exceeds the tie tolerance. Otherwise it uses equal probabilities over the menu. Its decisions depend only on available reference values, structural coefficients and the specified radii. For the Thorpe SD box, this certifies 25% of the first-pair leading weight and 80.34% over budgets. On the archived target values the resulting losses are 0.087521 and 0.091053, respectively. At a common radius of 0.1 the mean fallback loss is 0.125270 against 0.106929 for both controls. No radius is promoted to a fitted recommendation.

For each scale we also use 8,192 common random draws with independent product shifts, either uniform within the box or unbounded zero-mean Gaussian with the same numerical scales as standard deviations. Under the Gaussian scenario confined to six Thorpe products the leading loss beats both controls in 97.02% of draws for the mean and 62.06% for the first pair. These are frequencies under specified hypothetical distributions. All draws reuse the same eight teams and give no independent validation.

## Reproduction

From B_PAMPA with the documented archive inputs restored and assertions enabled, run

~~~sh
python scripts/paired_uncertainty.py --out runs/uncertainty
~~~

The script checks all 24 original budget losses against the published replay. Cost 0 denotes the eight-budget mean throughout. Cost 2 denotes one reference pair.

- **checks.json** records sample sizes and reconstruction discrepancies.
- **individual.csv** contains all 114 role-specific checks. Columns ending in _n and _first count the order appearances and first slots.
- **bounds.csv** reports weighted certified mass, fallback losses at archived truths and conservative paired bounds for the original hard rule.
- **stress.csv** reports hypothetical frequencies and quantiles of the smaller of the two paired gains. The uniform simulations also check the cellwise bounds.
- **threshold.csv** reports individual and joint solves. Use dual_units from relaxation rows for lower bounds and solution_units from witness rows for upper bounds. Units are log shifts in the absolute scenario and multiples of each product SD in the Thorpe scenario.
- **witness.csv** gives additive log shifts for the four joint reversals. The SD scale is zero for products held fixed in the Thorpe scenario.
