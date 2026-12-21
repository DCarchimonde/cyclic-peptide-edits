# Transfer of a fitted acquisition rule

A historical row is a complete score profile for the same products that will be available at deployment. Higher is better. For each historical row, run the **same** fitted adaptive policy and the same static list. Let d be the vector of adaptive paid maxima minus static paid maxima. This is also static regret minus adaptive regret, since the best available score cancels. A positive number favors the adaptive policy. The sign is reversed if the reporting convention is adaptive regret minus static regret.

[Proof and example](bounds.tex) · [Standard-library implementation](transfer.py) · [Exact checks](verify.py)

## Running a sensitivity check

From this directory, run the code below. It uses a three-product example with a common first purchase, two historical profiles, and scores in [0,2]. The adaptive rule departs from the static list only if the first purchase returns at least 1. Its worst possible advantage is therefore −1.

~~~python
from transfer import stress
d = [1, 0]
weights = [3, 2]
for floor in [None, -1, -2]:
    print(stress(d, weights, floor=floor, radius=.2))
~~~

| Setting | Nominal | Lower at .20 | First nonpositive radius |
|---|---:|---:|---:|
| Reweight the two existing profiles | .6 | .4 | .6 |
| Allow new profiles with exact policy floor | .6 | .2 | .3 |
| Allow new profiles with generic range floor | .6 | 0 | .2 |

The function normalizes finite nonnegative weights and drops zero-weight profiles. With no weights, all profiles have uniform mass. The radius is total variation in [0,1], one half the L1 distance between finite probability vectors. The optional outside argument is a fixed upper bound on total mass outside the empirical support. The default permits all shifted probability to move to new profiles if a floor is supplied. Supplying no floor restricts shifts to the empirical support. If nominal advantage is nonpositive, break_even is zero. If the lower envelope is strictly positive even at radius one, break_even is None. Computation uses floating-point sorting, cumulative quantiles and bisection. Avoid interpreting a numerical residual near zero as strict improvement.

For an upper bound negate all paired differences, run stress with a valid lower bound for the negated scores, and negate its lower result. The paired calculation keeps the same distribution for both policies. Separate worst risks can use different adversaries and need not describe the worst contrast on any single population.

## Scope of the guarantee

* The proof uses a shared measured leader, equal budgets, distinct paid products and deterministic choices based only on purchased readings and fixed side information. Both rules choose the best measured product. For randomized rules, first average the gain over private randomness for each complete profile. The total variation expression still applies. The deterministic first-departure formula might then be conservative after averaging over seeds.
* A bound of minus the entire score range applies to any such pair of rules on bounded scores. The tighter first-departure bound uses the smallest running maximum at which any departure is feasible, **including unobserved histories**. Minimizing over only observed histories can understate risk. A departure on the constant low path certifies the whole range is needed.
* Local safeguards compare each proposed suffix with its inherited suffix on all profiles visiting that node, retaining each row's paid scores. Their guarantee holds along the executed policy under conditional ambiguity sets. Under fixed support a global radius times the reciprocal of the node probability bounds conditional drift. A rare branch can therefore break a local guarantee at modest global shift. Final-policy replay evaluates the global contrast directly.
* A positive lower bound is a conditional decision certificate. It does not calibrate the true shift radius or confer independent statistical validation on observations used for fitting. Evaluating a different model on each historical row, for example in leave-one-out training, describes different policies. Do not present that mixture as the same fitted rule. A continuous population and a finite empirical law can have disjoint support. The support-only calculation describes sensitivity to reweighting the archive and is particularly limited in that case.

The total variation optimization builds on classical results, including [Charalambous et al., *Extremum Problems with Total Variation Distance and their Applications*](https://arxiv.org/abs/1301.4763). We make no claim of priority for total variation extremal optimization.

## Verification

From B_PAMPA run

~~~sh
python -B synthesis/general/bounds/verify.py
~~~

The test compares against integer enumeration on three observed profiles with positive weights in fifths, all ternary gain vectors, one extra profile of gain −2, and radius and outside caps in fifths. The extrema at grid points are attained on the grid since the optimal moved masses and all capacity constraints are multiples of one fifth. The comparison covers 5,832 lower bounds and 972 radius curves. It also checks all 13,824 deterministic three-read policies on four products with common initial product and three score levels, totaling 1,119,744 policy–profile pairs. The first-departure proof uses only scores at the candidate history and the availability of extreme completions. It also holds on the three-point grid. These are mathematical checks without new biological data.

## Eight-read kinase diagnostic

[Summary](out/summary.csv) · [Per-target checks](out/departures.csv) · [Computation](paths.py)

This post-fit analysis uses the archived policies from [the panel study](../panel/). For each eight-purchase policy the calculation explores all fitted threshold paths until the first departure from the fixed static list. At a strict right split, the infimum can be approached using the next representable larger number. Each lower and upper endpoint is checked by completing a hypothetical profile, following the same fitted tree and comparing the two measured maxima. The hypothetical profiles are discarded.

Both empirical and unseen-profile calculations use adaptive payoff minus static payoff. Reweighting within the support and allowing any profile in the box are different experiments. The latter admits a separate worst law per target. Here every pair has a nonpositive sharp floor and hence a finite crossing radius. The ten percent diagnostic is global, distinct from any local guard threshold. Crossings are neither experimental error estimates nor confidence intervals.

To rerun in the parent Python environment from B_PAMPA, use the panel data cache as follows. Missing source files are fetched by the panel reader using its original hash checks.

~~~sh
cache=runs/general/data
testout=$(mktemp -d)
python -B synthesis/general/bounds/paths.py --cache "$cache" --out "$testout"
diff -qr synthesis/general/bounds/out "$testout"
~~~

The offline verifier additionally checks all 992 saved rows against the corresponding nominal and perturbed training values in the panel output. Reconstructing the fitted trees requires the full replay above.
