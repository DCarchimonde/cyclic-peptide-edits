# Exact pair moments and the value of an additional measurement

[Two-page derivation](priority.tex) · [Exact arithmetic check](verify.py) · [Expected output](checks.json) · [Underlying forest theorem](../../advance/forest/forest.tex)

## Interpretation for a reader

The robust cost of a measured set is the largest expected regret across joint score distributions obeying the stated limits on expected, positive, directed differences. Scores have unrestricted levels. A group uses its best measured product or a fixed leader on a skip. Selection and scoring use the same reading. If the limits happen to equal the true pairwise moments, the true law is feasible. That inclusion guarantees a valid upper bound. It does not guarantee that ordering designs by the bound also orders their true expected losses.

For any directed ceilings, the reduction in robust cost from adding a candidate equals the **smallest** reduction computed using any one already measured alternative alone. The nested cuts containing the candidate give the identity directly. It concerns the difference of two optimized risks. For an integrable nominal law with exact pair moments, that difference can be compared to nominal gain using two nonnegative terms.

* The best comparison product can change between outcomes. This can raise the robust marginal relative to the nominal gain.
* A path through a third product can strengthen the direct pair bound. This can lower the robust marginal relative to the nominal gain.

Both signs occur with elementary random variables. In the three-triple example the true products are independent Bernoulli variables. Pairwise limits are exact. For a success probability of 3/4 the forest plan gives mean nominal loss 5/64 and the three-pair plan gives 3/64. All 20 feasible count vectors are included. The ambiguity class retains the moment limits alone. Imposing the Bernoulli law on the optimizer would change the problem.

These examples establish a possible mechanism. Determining whether it explains a specific dataset requires separate diagnostics. In particular, the nominal model, a single empirical outcome table and the ambiguity class represent three different objects.

## Prior results and scope of the derivation

This targeted comparison covers directed cut packing, variable-root branching costs, tree diversity, event maxima, robust moments and sequential probes. It is a reading guide, with no claim of exhaustive priority clearance. The mathematical links in the third column are deductions for this model.

| Topic | Prior source and verified result | Relationship to the present argument |
|---|---|---|
| Rooted cut packing | [Fulkerson (1974)](https://doi.org/10.1007/BF01580218) equates a rooted cut packing value with the minimum weight of a rooted arborescence. [Hayashi and Iwata, Section 2](https://www.keisu.t.u-tokyo.ac.jp/data/2017/METR17-07.pdf) describe the tight-component ascent. | Contract a fixed nonempty measured set. This immediately supplies the classical graph dual. A probabilistic interpretation still requires a law attaining the value. |
| Dependence on the roots | [Fukuda, Iwata and Nakagawa (2026)](https://doi.org/10.1007/s10107-026-02393-7) formulate the branching cost for a specified root set and recall its discrete convexity, citing [Takazawa (2012)](https://doi.org/10.1007/s13160-012-0072-2) and later work. | The cost function on root sets is established. The supplement uses the same function as a risk and deduces an identity for a marginal change. |
| Reusing a hierarchy | [Wang et al. (2023), Lemma 1 and Section 5.3](https://doi.org/10.3390/math11092200) index contractions for queries at any single root. [Gan and Cameron, Theorem 2.5](https://arxiv.org/abs/1607.00078) describe weak nesting of optimal directed forests as the number of sinks varies under their assumptions. | A batch of individual root queries differs from a single forest with several prescribed roots. A shared laminar dual here supports one score law for all nonempty prescribed sets, including ties. No priority is claimed for reusable hierarchies. |
| Optimal tree extensions | [Pardi and Goldman (2005)](https://doi.org/10.1371/journal.pgen.0010071) establish greedy maximal-diversity extensions with an existing selection. [Steel (2005)](https://doi.org/10.1080/10635150590947023) establishes greedy optimization of phylogenetic diversity. | Put each cut's weight on its edge in the inclusion tree and give cuts containing the mandatory leader weight zero. A newly covered edge is exactly additional subtree length. This explains the nested order, assuming equal unit costs within the group. |
| From a tree to bottleneck paths | [Gower and Ross (1969)](https://doi.org/10.2307/2346439) recover single-linkage clusters from a spanning tree. | Reversing weight order gives the maximum bottleneck path for a similarity. The exact-moment reduction uses expected pair minima as similarities. This construction requires no assumption that molecular fingerprints are a tree metric. |
| Binary scores and maxima | [Hunter (1976)](https://doi.org/10.2307/3212481) uses trees to bound a union probability. [Boros et al. (2014)](https://doi.org/10.1287/moor.2014.0657) study bounds given event probabilities. See [their technical report, Corollary 2.8](https://citeseerx.ist.psu.edu/document?doi=a867c33033c156f0199d465abed29239526d5756&repid=rep1&type=pdf) for the tree expression. | For a zero anchor and binary nominal scores, means are event probabilities and expected minima are intersection probabilities. The forest expression is the uncapped sum of event probabilities minus the maximum tree sum of intersections. It may exceed one because the adverse scores are unrestricted. |
| Ambiguous expected maxima | [Natarajan, Padmanabhan and Ramachandra, version 2 (2025)](https://arxiv.org/abs/2312.04890v2) study submodular moment sets, with tractability results for finite discrete support and approximation results for bounded continuous support. | Here the response range is unrestricted. Single-root regret is a maximum of affine contrasts. Multi-root regret is a difference of maxima. A joint extremizer for every measured set is the property used for the sequential claim. |
| Sequential information | [Bradac, Singla and Zuzic (2019)](https://doi.org/10.4230/LIPIcs.APPROX-RANDOM.2019.49) give adaptivity-gap bounds for stochastic probing of independent random elements. | The present equality concerns worst expected regret under unrestricted dependence across disjoint groups. A joint adversary concentrates each realization on one cut, so the observations are zero until that cut is hit. The comparison assumes a hard budget on every realization and no extrapolation to an unread winner in an opened group. |

A separate [preprint on packing multiple arborescences](https://arxiv.org/abs/1805.08381) was withdrawn by its author in March 2025 because the proof was incomplete. We do not use that preprint. The argument for one branching here is self-contained.

## Recovering the probabilistic interpretation

For a score realization, threshold at each real level and take the set of indices whose scores exceed the threshold. Integrate only the nonempty proper sets. The total length assigned to sets containing product i and excluding j equals the positive part of the score of i minus that of j. The total length of sets missed by the measured set equals regret. Taking expectations therefore gives a feasible fractional packing of directed cuts. The total expected length is finite because the expected range is bounded by the sum of all directed ceilings.

Conversely, a nonnegative cut packing of total weight W gives a score law by sampling a cut proportionally to its weight and setting its members to W and all others to zero. Zero total weight allows a constant law. The laminar construction in Section S16 yields a single packing attaining every prescribed-set bound. This distinguishes ordinary fixed-root duality from the simultaneous decision argument and also explains why score restrictions can invalidate it.

## Verification

Run from B_PAMPA with Python assertions enabled.

~~~sh
python -B synthesis/general/priority/verify.py
~~~

Compare the printed JSON with [checks.json](checks.json). The script uses the Python standard library. It calculates directed forest values by extending the current reached set, independently of the laminar implementation. For coherent moments it uses a separate widest-path recurrence. It covers 35,140 candidate additions for 140 directed matrices and 35,140 additions for 140 finite nominal laws. Test inputs are synthetic with fixed seeds. No molecular outcomes are used.
