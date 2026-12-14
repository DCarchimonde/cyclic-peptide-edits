# Reference-only comparisons with six decision designs

## What changed

These additional analyses use the corrected eight-team archive, the separate Golosov example and historical publication splits described in EXTERNAL_VALIDATION.md and the frontier replay. All results are retrospective. The earlier outcomes were known when we chose these comparisons. We reused the original fingerprint kernel, ridge 0.25, group eligibility, menu weights and hard final decision throughout. The six additional acquisition rules have no fitted parameters. None uses query outcomes.

An order contains eight binary, within-source reference pairs, with at most one per stereospecific backbone. At prefix $k$ the observations comprise the first $k$ signed differences, costing $2k$ records. A single order serves the full query population in a split. All methods see the query structures. Five new rules choose the full order from structure alone. KG observes each purchased difference before deciding on its next purchase. Its acquisition function receives only design arrays, groups, the horizon and a callback enforcing the purchase limit and backbone restriction.

Regret is the difference between the highest recorded log₁₀ permeability in a menu and the recorded value of the recommendation. Equal probabilities resolve predicted ties within $10^{-7}$. A hit means the recorded outcome is within $10^{-7}$ of the best. We average over the eight prefixes, menus per backbone, backbones per source, sources per team and teams, with equal weight at each level.

## Eight-team results

| Acquisition | Mean regret ↓ | Hit ↑ | Teams won / tied / lost by leading |
|---|---:|---:|---:|
| Original leading | 0.080625 | 0.564236 | — |
| G, nested optimum | 0.093546 | 0.510417 | 4 / 1 / 3 |
| G, greedy | 0.094327 | 0.502604 | 4 / 1 / 3 |
| Adaptive one-step KG | 0.096150 | 0.488281 | 5 / 1 / 2 |
| V, nested optimum | 0.096593 | 0.466146 | 5 / 1 / 2 |
| Pair gain, nested optimum | 0.097253 | 0.468750 | 5 / 1 / 2 |
| V, greedy | 0.098676 | 0.450521 | 5 / 1 / 2 |
| D, greedy | 0.107943 | 0.447049 | 4 / 1 / 3 |
| D, exchange | 0.108099 | 0.452257 | 4 / 1 / 3 |

Leading has 13.81% lower average regret than nested G, the lowest-regret new comparison on this archive. Nested G beats leading at costs 4 and 12. Removing any one team from scoring preserves the direction against each additional rule, with the smallest remaining margin only 0.001354. Removing Sherbrooke and Thorpe together reverses all six comparisons. Across all 28 pairs of deleted teams, leading beats nested G in 25. These checks keep orders fixed. Shared reference pools and repeated menus limit inference from counts of wins.

| Historical replay | Leading | Nested G | Adaptive KG | Uniform choice |
|---|---:|---:|---:|---:|
| Separate Golosov decision | 0.250000 | 0.062500 | 0.062500 | 0.250000 |
| First appearances, two teams | 0.217500 | 0.415313 | 0.395938 | 0.223125 |
| End of 2020 | 0.301406 | 0.443750 | 0.439219 | 0.223125 |
| End of 2021 | 0.274375 | 0.330625 | 0.291875 | 0.196250 |
| End of 2023 | 0.225313 | 0.330625 | 0.292500 | 0.196250 |

All six new rules beat leading on the separate Golosov decision. Uniform choice beats leading at all three calendar cutoffs. First appearances use one reference pool per incoming team. The 2020 cutoff uses a common pool for both teams. Thorpe supplies the only query team in the later two cutoffs. These are overlapping analyses. Uniform scores come from results/frontier/transfer/primary.csv.

## Criteria and computation

Let $R$ contain the signed reference differences as rows, $K$ the option kernel, $X=KR^T$ and $A=RKR^T+0.25I$. The working Gaussian model has zero mean with covariance $K$ and independent noise of variance 0.25 on differences. This scale reproduces the existing ridge predictor. Its use here does not establish noise calibration.

For every unordered pair $q=(i,j)$ in a query menu, set $D_q=X_{i,:}-X_{j,:}$, $v_q=K_{ii}+K_{jj}-2K_{ij}$ and $p_q(S)=D_{qS}A_{SS}^{-1}D_{qS}^T$. Write $r_q=v_q-p_q$ and assign each pair the menu weight divided by the number of pairs in that menu. The following utilities reward a reference set $S$.

* G uses $-\max_q r_q$, targeting the worst residual contrast variance over the finite query set.
* V uses $-\sum_q w_q r_q$, targeting integrated residual contrast variance.
* Pair gain uses $\sum_q w_q\sqrt{p_q/(2\pi)}$. Under the working prior a posterior mean difference has marginal distribution $N(0,p_q)$ before measurements. Its expected positive part equals the value of deciding between two options. This pairwise criterion is a surrogate for menus containing more than two options.

For G and V we also report myopic maximization of the next utility. The three nested optima maximize the total utility of prefixes 1 through 8 over admissible orders. Every nonempty feasible subset of size at most eight enters the recurrence

$$
B(\varnothing)=0,\qquad B(S)=U(S)+\max_{j\in S} B(S\setminus\{j\}).
$$

Each possible last element leaves a feasible predecessor. Backtracking the best size-eight state therefore gives a global optimum for the stated discrete objective. Greedy utility ties after 14 decimal places use inventory order. The recurrence takes the first floating-point maximum in enumeration order. These design objectives differ from observed regret.

The adaptive rule implements the [correlated normal knowledge gradient](https://doi.org/10.1287/ijoc.1080.0314) for linear observations and a weighted sum of menu maxima. Given observed differences $y_S$, let $\mu=X_S A_{SS}^{-1}y_S$. For a new reference $j$, the random next posterior mean is $\mu+bZ$ with $Z$ standard normal and

$$
b=\frac{X_j-X_S A_{SS}^{-1}A_{Sj}}
        {\sqrt{A_{jj}-A_{jS}A_{SS}^{-1}A_{Sj}}}.
$$

Here $X_S$ and $X_j$ select columns. KG chooses the first maximizing reference for the weighted sum of $E[\max_{i\in m}(\mu_i+b_iZ)]-\max_{i\in m}\mu_i$ over menus $m$. Sorting lines by slope gives their convex upper envelope. A slope jump $d$ at knot $t$ contributes $d[\phi(t)-|t|\Phi(-|t|)]$. Terms at $|t|\ge38$ are treated as zero. The expectation is analytic up to floating-point precision. The decision uses a one-purchase lookahead.

## Reproduction

From B_PAMPA, install requirements-reference.txt and prepare the six pinned source files listed under Reproduction in EXTERNAL_VALIDATION.md. Keep assertions enabled. The script reads the archived orders for leading and both D controls and regenerates the other six orders.

~~~sh
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python scripts/decision_baselines.py --out runs/reference_baselines
~~~

* estimates.csv, teams.csv and budgets.csv give averages over splits, teams and costs. The experiment and cutoff columns identify each comparison.
* orders.csv gives the pair IDs purchased at each step. The kg column gives the corresponding expected one-step gain for KG. A held value of all denotes a common order for several teams.
* criteria.csv gives average prefix criteria. The subset count repeats for all rules in one split.
* influence.csv reports external comparator minus leading regret. A positive gap favors leading. Numerical differences within $10^{-10}$ count as ties.
* checks.json records numerical agreement. Two input reconstructions matched to $10^{-12}$. All 24 reviewed control budget rows and 144 historical control budget rows matched within $5\times10^{-13}$ for regret and hit. Direct ridge solves reproduced the hard decisions. Sixty numerical quadratures checked the Gaussian envelope, 18 exhaustive small cases checked the recurrence, and independent rank-one updates checked KG at every purchased step. The eight original splits cover 323,299 feasible nonempty subsets. The 14 replay jobs together visit 452,114 subsets, including repetitions across historical analyses.
