# Exact protection when menus share products

This is a follow-up on archived data. It targets a single **static** purchase distribution usable with any prior. This robustness requirement is stronger than fixing the initial prediction first. The comparator on each menu is its full-read certified gain, even at small budgets where that menu alone may cost more than the cap. The adaptive upper bound and its equality cases when each menu fits are discussed in [the technical supplement](../../../manuscript/protection.pdf).

## Reduction to a graph

A vertex is a product, reused once across all compatible decisions. Join two distinct vertices if they appear in any one menu. Product costs are positive and additive, and every draw obeys the cap. Denote by G the per-menu improvement that can be guaranteed given all intervals. In formulas, each measured incumbent i contributes its prior probability times the positive part of the best measured lower endpoint minus its own upper endpoint.

**Claim.** A distribution on affordable panels secures at least fraction r of G in expectation for every menu, prior and table of intervals if and only if every edge is measured jointly with probability at least r.

For necessity choose any edge ij, put the entire prior on i, give j value one, give every other product zero and use point intervals. In that menu, only measuring both i and j gives improvement. For sufficiency fix a menu and a highest lower endpoint j. Each positive term of G is secured in full when its incumbent i and j are both bought. Take expectations and sum. At no point is a draw promised a positive gain. A statement about physical outcomes also needs simultaneous interval coverage.

Write C for the total price of the union of products and B for the cap. Every vertex is incident to an edge. Its inclusion probability is at least r, so r ≤ min(1, B/C). For 0 < B ≤ C, equality forces every product to have this marginal. Equal pair and endpoint probabilities force both endpoints of every edge to appear together almost surely. Hence the panel consists of whole connected components. Conversely, whole components with these marginals suffice. With fixed priors and point readings, edge coverage remains sufficient but can be stronger than necessary.

## Computation and verification

Give each feasible panel a probability and maximize the smallest edge coverage. This is a fractional covering problem on a hypergraph whose elements are the edges of the original graph. The general optimization principle is known, see [Hojny, Spieksma & Wessel, Discrete Applied Mathematics 375, 178–192 (2025)](https://doi.org/10.1016/j.dam.2025.05.026). The application here identifies the entities to cover from the protected decision objective and tests the consequences of reusing molecular products.

The dual puts unit total weight on edges to minimize the maximum weight induced by an affordable panel. We add columns by enumerating subsets *within* components and combining them by an integer cost knapsack. For any proposed lower bound the released panel probabilities give a feasible witness. For its matching upper bound, no panel may capture more dual weight. We convert numerical LP solutions to fractions and check both certificates exactly. The independent checker uses the positive dual support only, exhausts every local subset, and joins all achievable pairs of cost and integer payoff. The code assumes small components for pricing and uses an LP oracle, with no claim of polynomial complexity on arbitrary graphs.

## Applying the result

The 1,094 original development choices share products. Townsend has 389 components of size two and 139 of size three. Kelly has 206, 88, 19, 3 and 1 components of sizes two through six. In each source exact equal-marginal designs exist at every tested cap. Conditional on a count vector, choose components uniformly without replacement within each size class. All probabilities are rational. At point readings mean loss equals the prior loss times (1 − B/C). The following numbers average over random purchases, with the observed table fixed.

| Source | Selections | Distinct products | Half cap | Prior loss | Component lottery | Original model-guided allocation |
|---|---:|---:|---:|---:|---:|---:|
| Townsend | 636 | 1,195 | 597 | 0.146221 | 0.073172 | 0.052060 |
| Kelly | 458 | 773 | 386 | 0.175819 | 0.088023 | 0.073614 |

At half budget the model-guided allocation gave lower loss. At 59 Townsend reads the order reverses (0.139002 for the lottery and 0.140404 for the model-guided allocation). Optimizing the smallest guaranteed fraction does not maximize average observed gain. Repeated draws are not independent studies.

The small panels use the archived three-feature ranking for scoring only. The design treats every possible ranking equally. We solve eight publication-team budgets from 2 to 16 under three inventories. The primary sensitivity excludes Ly menus 14 and 18 with mixed reported durations. At a two-read cap the five-candidate Lee menu has ten edges. A draw can cover only one. The optimum is 1/10, below the marginal bound 2/5. For Sherbrooke the time-screened inventory has 17 products. The optimum is 1/13 at two, 6/17 at six and 15/17 at sixteen. Equal-team loss at a common cap of six is 0.013207, compared with 0.037203 with no new measurements. These are retrospective predictions, using the archived numeric precision. The cap is a maximum, not the cost of a fully repeated study.

## Replay

Run from B_PAMPA with the pinned environment and the development inputs. The independent verifier takes only the released tables and the Python standard library.

~~~sh
python scripts/shared_budget.py --out runs/games
python scripts/verify_shared_budget.py --base runs/games
python scripts/verify_shared_budget.py
~~~

The 192 games comprise 8 teams × 8 caps × 3 inventories. In team_certificates.json the integer keys identify products in the grouped source and variant order in protected_sensitivity.load. A law entry contains a panel and its draw probability, and each dual triple identifies the endpoints of a positive-weight edge and its weight. In component_laws.json counts start at size two. The development SD measures variation between draws. Different LP bases can give different optimal mixtures and different observed gains while preserving the certified ratio. Inspect the released mixtures when comparing these gains.
