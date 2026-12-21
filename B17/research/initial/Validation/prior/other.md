# Mathematical scope and priority review

Research notes for the earlier Supplement S4, S7–S8, S16, S19–S20, S25 and S30. The two extensions at the end concern bounded adversarial outcomes. Extension A was subsequently used for the secondary width-three forecast sensitivity in ADDENDUM.md. Extension B is analytical.

## What has a clear precedent?

This targeted review compared formulations, assumptions and proof mechanisms against the primary works linked below. The comparison covered graph optimization, bounds for maxima, decision theory, stochastic probing, optimal recovery and robust probabilities. Titles and abstracts can establish overlap in scope. Wherever the distinction turns on a specific proof technique, the relevant section or equation is identified. Universal priority would require a wider bibliographic search and expert review.

### S4. Measurements of linear scores and randomized terminal decisions

- [Vayanos et al., Robust Active Preference Elicitation](https://arxiv.org/abs/2003.01899) already connect comparative queries, adaptive or fixed elicitation and robust recommendations. [Mastin, Jaillet and Chin](https://arxiv.org/abs/1401.7043) treat randomized minimax regret as a zero-sum game. [Yata](https://arxiv.org/abs/2111.04926) studies binary treatment decisions under partial identification. [Foucart and Liao](https://doi.org/10.1016/j.jco.2024.101841) give a worst-case radius for recovering linear quantities from linear information in a Hilbert-space model with two centered ellipsoids ([accessible manuscript](https://arxiv.org/abs/2401.11112)).
- With a norm ball, an uninformative transcript leaves a residual ball. At that transcript the optimal mixture places its residual mean at a smallest enclosing center. Projection, minimum-norm inversion, the support-function identity for a directed convex-set distance and a finite zero-sum game are familiar tools. The more specific point to check is the **upper bound for every nonzero transcript** in the finite-action regret problem, proved by a regularized simplex decision. This is a different target from recovering a linear function.
- Narrow candidates for attribution are the strict test based on indistinguishable full-action ties at the farthest options, and the one-random-query cone program with the prescribed multiplicative baseline cap and normalization. The one-half binary threshold is a specialization of that tie test, not a universal sampling threshold. The multipiece example is a construction in this particular program. The sources checked here do not settle priority for those exact formulas. Cite the detailed proofs in the two earlier project manuscripts instead of counting all six results as separate discoveries.

### S7–S8 and S19–S20. Rank reduction and coverage

- [Moran, Snir and Manber, Applications of Ramsey's Theorem to Decision Tree Complexity](https://csaws.cs.technion.ac.il/~moran/r/PS/msm.pdf) is an earlier foundation for restricting order-invariant decision problems to comparison behavior on a suitable input set. [Correa et al.](https://doi.org/10.1287/mnsc.2021.01580) use related ordinal reductions in sampled secretary problems. The reduction technique should be attributed directly.
- The S7 calculation is a two-class symmetrization of joint-inclusion probabilities. The support bound follows from the boundary of a planar convex hull. These are standard methods. S8 identifies which **ordered donor and attainable winner** must both be measured for a stated gain criterion. Its necessity argument combines a Ramsey restriction with widely separated ranks, arbitrary initial masses and finite widths. S19 instead fixes nominated leaders and pays the opening cost. Its count lottery handles a hard realized budget.
- S20 obtains equality of the sequential and pair-coverage values for arbitrary overlaps when at most three products are affordable. The reversal argument only has to symmetrize one observed comparison. The additional exponential-clock certificate uses a known ranking construction. An unrestricted all-budget equality for arbitrary overlaps has not been shown. Avoid an abstract claim that feedback never helps.

### S16. Directed forest cost and one adverse law

1. For fixed nonempty roots, contracting the roots reduces the optimization to [Fulkerson's directed-cut packing theorem](https://doi.org/10.1007/BF01580218). Growing dual weights at tight components and obtaining a laminar family are classical. See [Hayashi and Iwata, Section 2](https://www.keisu.t.u-tokyo.ac.jp/data/2017/METR17-07.pdf). Reusable directed-tree contractions also have precedents. [Wang et al.](https://doi.org/10.3390/math11092200) give an index for many single-root queries. [Gan and Cameron](https://arxiv.org/abs/1607.00078) discuss nested structures in directed graphs as the number of sinks varies. None of these distinctions alone establishes priority for a multi-root construction.
2. There is a useful elementary equivalence. Threshold a score vector and retain proper nonempty upper sets. Integrating the lengths assigned to sets containing j but excluding i gives the positive part of the score difference from i to j. Integrating the lengths of sets missed by S gives its regret. Taking expectations produces a feasible directed-cut packing. Conversely, normalize nonnegative cut weights by their sum W and draw one set with those probabilities. Set scores in the draw to W and all others to zero. This yields the same arc moments and all the corresponding expected regrets. A zero sum uses a constant vector.
3. The specific result to emphasize is the order of quantifiers. The same law is feasible for every nonempty S, and each S attains its individual worst expected regret under that one law. The proof in S16 postpones selection of roots until after constructing the tight hierarchy. A theorem giving a separate dual solution for each root set would establish a weaker conclusion. Once this shared certificate is in hand, the disjoint-group result follows by activating a single cut in a single group and following the zero transcript. The law may use unrestricted levels and arbitrary cross-group dependence. The action must return its measured best or the fixed default on a skip. Standard stochastic probing has other assumptions, including independent random elements in [Bradac, Singla and Zuzic](https://doi.org/10.4230/LIPIcs.APPROX-RANDOM.2019.49). [Natarajan, Padmanabhan and Ramachandra](https://arxiv.org/abs/2312.04890) study a broader family of submodular moment constraints, with separate support and objective assumptions.
4. Greedy extension on the weighted inclusion tree with an existing leader has the structure of maximal phylogenetic diversity. Cite [Pardi and Goldman](https://doi.org/10.1371/journal.pgen.0010071). Budget combination is a multiple-choice knapsack. Attribute those steps as established optimization procedures. The strongest specific research claim here concerns a shared attaining law and its decision consequences under the stated hypotheses.

### S25. Exact pair moments and the marginal value of a measurement

- With a zero reference and binary nominal scores, means are event probabilities and pairwise expected minima are intersection probabilities. The unrestricted adverse expression reduces to the uncapped Hunter–Worsley spanning-tree upper bound. See [Hunter](https://doi.org/10.2307/3212481) and [Boros et al.](https://doi.org/10.1287/moor.2014.0657), especially [technical report, Eq. 3.7](https://citeseerx.ist.psu.edu/document?doi=a867c33033c156f0199d465abed29239526d5756&repid=rep1&type=pdf). A binary support restriction would force the union probability below or equal to one. The unrestricted law need not be binary in the original score units.
- [Gower and Ross](https://doi.org/10.2307/2346439) establish the spanning-tree representation of single linkage. Reversing weight order gives the bottleneck identity for similarities. The marginal identity from nested missed cuts is a short consequence of S16. A useful decision-specific calculation separates a changing comparator from the improvement along indirect paths. The six-measurement example then demonstrates a reversal even with exact nominal pairwise ceilings. It is an explicit explanatory counterexample. It does not attribute observed empirical gaps to a unique cause.

### S30. First departure and distributional shifts

- Extremal expectations over total variation balls are classical. See [Charalambous et al.](https://arxiv.org/abs/1301.4763). Retaining a lower tail, allowing fractional atoms and moving the remaining probability to an extremizer are established techniques. With a second cap on off-support probability, only the smaller of the two caps can earn below the observed minimum. State the convention that total variation is the supremum over events.
- [Wolpert and Macready](https://doi.org/10.1109/4235.585893) study performance averaged over classes of objective functions. S30 concerns worst-case pointwise contrasts for two specified policies instead. For deterministic feedback relative to a static list of equal size, the first out-of-list purchase and its already observed maximum suffice to compute the two extreme differences on a full box. This is a short transcript-completion lemma. Its value is making the off-support bound computable on a fitted tree. Priority for that exact formulation remains open. The symmetric formula need not extend to two adaptive policies or to a randomized plan.

## Additional derivation A. How much can a randomized plan lose to Top two?

This result applies to a fixed, score-independent lottery on whole schedules. The adversary knows the lottery and chooses the table before a private draw. Each effective set is nonempty, including a singleton default on a skip. A realized recommendation achieves the highest score in that set. The analysis uses the same score to choose and evaluate. Assume that all profiles in the box are feasible.

### One group

For lottery L let p_L(H) be the probability that its effective set hits H. For a score vector x, write R_L for the maximum in the group minus the best score in the drawn set. Let D be the width of the score interval in regret units, after any common normalization. For any nondecreasing penalty f on [0,D],

    min_x E[f(R_B) − f(R_A)]
       = (f(D) − f(0)) min_H [p_A(H) − p_B(H)].

The minimum includes the empty set, so the coefficient on the right is nonpositive. To prove the bound, sort all distinct candidate regrets from zero to the largest. On each step, the contribution is the penalty increment times the difference in probabilities of hitting the associated lower-regret set, using the cut immediately before the increment. Every such difference is at least the displayed minimum. The increments sum to at most f(D) − f(0). This proof permits a discontinuity immediately above zero. To attain a strictly negative minimum, give every member of a minimizing H the upper endpoint and every other item the lower endpoint. If the minimum is zero, a constant table attains zero. This is a finite threshold expansion related to the classical [theory of capacities](https://www.numdam.org/item/AIF_1954__5__131_0/).

For a fixed reference set S, the coefficient is exactly

    −q = −(1 − min_{j in S} Pr_A(j belongs to the effective set)).

A set missing S cannot give a negative difference. Any set hitting S contains at least one reference member and therefore has hit probability at least the smallest such inclusion probability. Its singleton attains the bound. For a Top-two reference, the predicted leader is always effective under the study rules. Consequently q is simply the probability of omitting the designated second candidate. On the opposite side, the largest coefficient is the probability of selecting at least one item outside S, realized by making its complement high.

### Independent freedom to assign scores across groups

With disjoint groups and full product support, choose each group's minimizing table at once. The minimum global advantage equals the sum of the minima with nonnegative group weights, even for a lottery coupling the purchases through a shared budget. Each group can use the same worst table for all nondecreasing f. For positive weights and nondegenerate intervals, pointwise protection against Top two under a strictly increasing penalty forces every second candidate to be measured almost surely. As an opened group must include the leader, an exact total of 2G unit costs then forces the Top-two schedule itself. The argument requires the effective-set and budget assumptions. It supplies no population error probability.

### One common penalty under bounded contamination

Let the forecast be P and the evaluation distribution be (1−ε)P + εQ, where Q is any distribution supported on the product of the stated boxes. This is the gross-error mixture convention associated with [Huber](https://doi.org/10.1214/aoms/1177703732), distinct from a total variation ball. The forecast may have wider support. Assume integrable regret. Define C_P(t) as the group-weighted difference in forecast probabilities of regret at most t for A minus B. For group g write D_g for the bound in normalized regret units and q_g for its omission probability. The worst contaminating distribution yields the same minimizing table for every common penalty. Its effective comparison curve is

    C_ε(t) = (1−ε) C_P(t) − ε Σ_g w_g q_g 1{0 ≤ t < D_g}.

Indeed for normalized regrets zero and D_g the contaminating CDF difference equals −q_g up to D_g, and zero thereafter. For a common loss f(r) = h 1{r>0} + ∫₀ʳ s(t)dt with 0 ≤ h ≤ 1 and 1 ≤ s ≤ 3, the exact infimum of the expected advantage over Q and f is

    min(0,C_ε(0)) + ∫₀^∞ [max(C_ε(t),0) + 3 min(C_ε(t),0)] dt.

The same slope must apply to both parts of the mixture. Minimizing the two penalties separately would allow a different adversary. With binwise constant slopes use each signed bin integral before taking its positive and negative parts. For given h and s the contamination debit is additive over groups and linear in the schedule lottery. Thus a cost-constrained dynamic program can use these modified within-group scores. This is a sensitivity extension. The subsequent sensitivity analysis uses D_g = 3 and four fixed values of ε. Neither was estimated from held-out measurements.

## Additional derivation B. Comparing two adaptive policies on a common box

Let A and B be deterministic, use only queried values, and return their largest queried value V. The policies may use different positive numbers of distinct queries. For each feasible complete transcript of B, replay A while supplying the known values. Mark a departure if A asks for an item outside B's final set. Let c(B,A) be the infimum of B's largest observed value among transcripts producing such a departure. Use the upper box endpoint b if no departure occurs. Then

    sup_x [V_A(x) − V_B(x)] = b − c(B,A),
    inf_x [V_A(x) − V_B(x)] = −(b − c(A,B)).

With no departure, A only uses values observed by B. With a departure, the observed B maximum is at least c(B,A). Conversely assign b to the first item queried outside B's transcript. All observed B values remain unchanged and A reaches b. If no departure is possible, a constant table gives equality. Interchanging the two policies gives the second formula. This proof uses no probability law for the scores.

For finite lotteries on trees, condition on compatible complete transcripts of all B components on a common table. Their observed union fixes the B mixture's mean. Replay each A component on that union. Components that stay inside have a fixed value. All departing components can reach b **simultaneously** by assigning b everywhere outside the union. The supremum over compatible B transcripts of this completed A mean minus the known B mean gives the exact upper endpoint. Swap the lotteries for the lower endpoint. Enumerating joint transcripts may be expensive. Summing separately optimized component bounds need not be sharp.

## Synthetic verification

Run python -B check_extensions.py from this directory with Python assertions enabled and compare against check_extensions.json. On four abstract coordinates at three score levels, the code enumerates all 81 profiles. It checks 57,600 static lottery and penalty comparisons, including a jump-only penalty, 65,536 ordered deterministic policy pairs with a first query and a possible second query, and 11,025 pairs of two-atom lotteries from a specified subset of those trees. It uses integer arithmetic, so there is no tie tolerance. These are finite checks of derivations A and B. They do not constitute new molecular outcomes, a test of forecast calibration or proof of mathematical priority.

Run python -B check_contamination.py to reproduce check_contamination.json. Two disjoint groups have three and four abstract items and score ranges [0,1] and [0,2]. All seven allowed four-read schedules and all 28 equally weighted pairs of schedules, including repetitions, were used. The check enumerates 648 adverse tables, eight vertices of the common jump-and-slope box, and five contamination shares from zero to one in steps of one quarter. Direct minimization agreed with the modified-curve expression in all 140 lottery-by-share checks. Choosing a separate penalty for each part of the mixture gave a strictly lower value in 81 checks. This last number describes the constructed finite example only.
