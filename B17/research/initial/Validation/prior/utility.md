# Research note on mathematical priority and the allocation problem

**Scope.** This note compares the argument in Section S33 of *Lower regret can mean fewer exact hits in molecular screening* with established results on utility, transport and robust optimization. It also evaluates the proposed extension from scoring two completed screens to choosing a distribution over affordable screening lists. The literature search was targeted. A close match rules out a broad priority claim. Failure to find a match leaves priority open.

## 1. The decisive comparison

The possible disagreement between exact hits and average regret is an elementary property of different loss functions. He, Chick and Chen [18] distinguish the probability of correct selection from expected opportunity cost when allocating simulation replications. In a molecular panel the analogous decision is which distinct alternatives to measure under a joint budget. The shared-slope robustness test specializes first-degree almost stochastic dominance. The paired threshold has the form of a gain–loss ratio. Randomized robust optimization, linear-programming duality, column generation and multiple-choice knapsack have established literatures.

A narrower research question remains useful. **Which complete assay plans should receive probability when every realized plan must satisfy the same budget, a named baseline remains available, and the same unknown penalty applies to all comparable molecular groups?** A contribution can consist of formulating that decision, exposing the mechanism that makes mixing useful, certifying the numerical solution and measuring performance against strong matched baselines on new records. These are distinct evidence requirements.

## 2. What Section S33 recovers

Write \(A,B\) for nonnegative integrable regrets, with smaller preferred. Set \(C(t)=F_A(t)-F_B(t)\), \(P=\int [C]_+\,dt\) and \(N=\int[-C]_+\,dt\) on the nonnegative line. At zero the difference counts exact hits. Integration gives \(P-N=E[B]-E[A]\) from the tail formula for the mean. For a common absolutely continuous penalty with \(f(0)=0\) and \(1\le f'\le\rho\) almost everywhere,

\[
\inf_f E[f(B)-f(A)]
=\inf_{1\le s\le\rho}\int s(t)C(t)\,dt=P-\rho N.
\]

Choose slope \(\rho\) where \(C<0\) and 1 elsewhere. For finite empirical laws the resulting penalty is continuous and piecewise linear. For \(\rho>1\) and \(P+N>0\), weak preference for \(A\) throughout this class is equivalent to \(N/(P+N)\le 1/(1+\rho)\). This is the loss-oriented parameter mapping to Leshno and Levy's almost first-degree condition, equation (5) and Theorem 1(1) [1]. The normalization fixes the size of the worst-case margin. Rescaling utility preserves the sign of preference but changes the cardinal margin. At \(\rho=1\) only mean regret matters. If the marginal distributions coincide, a common penalty always ties.

Tzeng, Huang and Shih [2] exhibit a counterexample concerning **second-degree** almost dominance. Tsetlin and colleagues [3] develop generalizations at second and higher degrees. Neither warrants dropping the first-degree attribution. The displayed derivation allows any slope in the interval, with no monotonicity constraint on the slope itself. Concavity, convexity or a discontinuous hit penalty would require a different argument.

### Which quantities depend on pairing?

For a given coupling define \(W=E[(B-A)_+]\) and \(H=E[(A-B)_+]\). With a deterministic pair per group and the option to set a different penalty in each group, the sharp bound is \(W-\rho H\). For \(H>0\), \(W/H\) equals the gain–loss ratio of the improvement \(B-A\) [4]. With unresolved outcomes inside a group, a penalty fixed **per group before outcomes** gives the weighted sum of within-group shared bounds. Allowing the slope to be chosen separately for every realized pair would give the generally smaller \(W-\rho H\). Luo, He and Tan [5] allow two different alternative-specific functions agreeing at specified anchors. That form of inconsistency differs from using the same penalty for both plans within each group.

By the one-dimensional Wasserstein identity [6], \(P+N=W_1(F_A,F_B)\). Since \(W-H=P-N\),

\[
J=W-P=H-N=\tfrac12\big(E|B-A|-W_1(F_A,F_B)\big).
\]

Thus the gain from sharing a slope rule, \((\rho-1)J\), measures the excess absolute transport cost of the actual pairing above the optimal monotone coupling. This also explains the sorted-list verification in S33. It is a direct consequence of classical transport. Related multivariate model comparisons and recent almost-dominance theory already use transport [7,8]. Their inference results cannot automatically be imported into clustered molecular evaluation.

## 3. Priority map for the optimizer

| Question | Established precedent | Specific distinction to document |
|---|---|---|
| Can a portfolio be chosen under approximate stochastic dominance? | Lizyayev and Ruszczyński [9] construct a tractable alternative dominance concept. Chen and Jaillet [10] discretize returns for almost second-degree dominance. | A lottery over **whole** feasible plans induces a mixture of regret distributions. A portfolio return formed by averaging payoffs in each scenario has a different distribution. |
| Can one optimize robust preference against a named benchmark? | Hu and Stepanyan [11] study reference-based utility ambiguity, approximation and cut generation, including robust preference over a random benchmark. | A box of common marginal penalties in regret space produces a closed-form adversary. Top two is the comparator rather than a reference utility function. |
| Can an optimizer commit to a random feasible choice? | Mastin, Jaillet and Chin [12] study strategic randomization with an adversary observing the distribution. Kawase and Sumita [13] use robust mixed strategies and separation. | The benchmark here is fixed before choosing a penalty. Standard minmax regret often compares with the best decision for each realized scenario. Signed improvements require care with multiplicative approximation claims in [13]. |
| Can a large strategy space be searched using prices? | Dantzig and Wolfe [14] give the general decomposition principle. Sinha and Zoltners [15] give the multiple-choice knapsack problem. | Each group contributes one local action. A shared integer budget couples actions. Costs, eligibility, skipped groups and final recommendations determine the concrete oracle. |
| Is buying a subset for its expected best value new? | Mehta and colleagues [16] study selecting a subset for expected order statistics. Swamidass and colleagues [17] derive economic rules for confirmatory testing. | At unit slope the expected oracle maximum is constant across policies, so minimizing mean regret reduces to maximizing the expected selected score. A nonlinear penalty also depends on the joint law of the full maximum and the selection. Assay counts alone cannot establish monetary savings. |

## 4. How to distinguish a genuine implementation advance

Let \(\ell\) index complete lists meeting the hard budget, and let \(d_{\ell j}\) be the integral over bin \(j\) of the predicted regret CDF for list \(\ell\) minus that of Top two. A lottery \(p\) has vector \(d(p)=\sum_\ell p_\ell d_\ell\). For nonoverlapping bins covering the modeled support, write \(q(z)=\sum_j\min(z_j,\rho z_j)\). This score is the sharp advantage for a penalty of constant slope within each bin. It is a concave piecewise linear function of the mixture.

The LP chooses \(p\) in the simplex, maximizing \(\sum_j z_j\) with \(z_j\le d_j(p)\) and \(z_j\le\rho d_j(p)\). Its dual minimizes \(\max_\ell s^\top d_\ell\) over the box \(1\le s_j\le\rho\). For any feasible mixture and slope vector, \(q(d(p))\) is a lower bound and an exact best response to \(s\) gives an upper bound. If Top two is admissible, zero is feasible. This statement applies to the fixed planning law. Errors in the forecast and evaluation on unseen assays are separate.

**Adding an exact-hit term.** The proposed protocol measures regret in units of the calibration scale and adds \(h\mathbf{1}\{r>0\}\) with \(0\le h\le1\). A discontinuity representing a success threshold is established in expected utility [19]. Here the uncertainty in its size is independent of slope uncertainty. Write \(D_\ell=F_\ell(0)-F_{\mathrm{Top\ two}}(0)\), \(D(p)=\sum_\ell p_\ell D_\ell\). Add \(z_0\) to the LP objective with \(z_0\le 0\) and \(z_0\le D(p)\), and add \(hD_\ell\) to the dual price. Thus the exact worst-case advantage under arbitrary admissible slopes equals

\[
P-\rho N+\min(0,D(p)).
\]

A lower predicted hit rate costs the full deficit. A higher hit rate earns no guaranteed bonus because \(h=0\) is allowed. Even a positive advantage can therefore coexist with fewer exact hits. The forecast guarantee is in expectation over the lottery and forecast, with a hard cost constraint on each draw.

The pricing objective adds across groups whenever a group's final decision and regret law depend only on its own action. For each local cost retain the best dot product **at the current slopes**. Recompute those within-cost winners every time the slopes change. Freezing the mean-optimal winner per cost at the first step would certify only a restricted game. Applying the budget dynamic program enforces a feasible cost in each sampled list. Independently drawing each group's action from its marginal can violate that condition. The budget recursion is pseudopolynomial in integer cost, and exhaustive generation of within-group subsets can still be exponential in group size.

### Two computable ways to audit any claimed benefit

1. **Mixing.** Let \(x_{\ell j}=d_{\ell j}\). The improvement from using one adverse penalty before a list is drawn, compared with averaging list-specific worst cases, is

\[
q(d(p))-\sum_\ell p_\ell q(d_\ell)
=(\rho-1)\sum_j\min\!\left(\sum_\ell p_\ell[x_{\ell j}]_+,\sum_\ell p_\ell[-x_{\ell j}]_+\right).
\]

   This follows by writing each signed component as its positive part minus its negative part. Strictly positive cancellation at \(\rho>1\) shows a benefit over the component average. A claim of benefit over **every deterministic plan** additionally requires the best pure robust value or a valid upper bound on it. A mixture with one occupied plan yields no mixing benefit. The extra term in this identity when the jump is active is \(\min(\sum_\ell p_\ell[D_\ell]_+,\sum_\ell p_\ell[-D_\ell]_+)\).

2. **Resolution.** For the exact mixture curve \(C_p(t)\), put \(P_j=\int_j[C_p]_+\) and \(N_j=\int_j[-C_p]_+\). The amount by which the common-bin game overstates the advantage against arbitrary slopes is exactly

\[
e(p)=(\rho-1)\sum_j\min(P_j,N_j).
\]

   The identity follows by substituting \(d_j=P_j-N_j\). An interval \([L,U]\) certified for the binned optimization with \(L=q(d(p))\) gives \([L-e(p),U]\) for the unrestricted optimum on the same finite forecast. If Top two is feasible, the lower bound may also be raised to zero by reverting to it. For bins of maximum width \(\delta\), \(\min(P_j,N_j)\le \delta\,\mathrm{osc}_j(C_p)/4\). To see this, let the positive and negative heights be bounded by \(a,b\) and let the positive fraction of the bin be \(u\). The area per unit width is bounded by \(\min(au,b(1-u))\le ab/(a+b)\le(a+b)/4\). Sum over bins using total variation at most two for a difference of CDFs. Thus \(e(p)\le(\rho-1)\delta/2\). The protocol's last bin \([4,\infty)\) needs its own area calculation or a separate tail bound. The jump term is identical in both games, so the same resolution error applies after adding \(\min(0,D(p))\) to the binned score and its certificate. The formula assumes exact bin integrals. Quantizing all regrets or sampling only endpoint CDFs introduces a further approximation.

These two identities concern different directions of cancellation. Randomization under a common penalty can improve the modeled objective. Coarsening the allowable penalties can inflate the same objective. Reporting both helps distinguish a decision effect from a discretization effect. They are algebraic diagnostics derived for this formulation. This note does not establish historical priority for either.

## 5. References and scope of checking

Links below identify the source publications or conference proceedings. The first-order inequality was checked against the original equation and theorem, the second-degree warning against the correction paper, and the randomized optimization formulation against its general model. For broader comparisons, a published abstract or bibliographic record was used where full text was unavailable. The 2026 preprint is identified separately.

1. Leshno M, Levy H (2002). [Preferred by “All” and Preferred by “Most” Decision Makers: Almost Stochastic Dominance](https://doi.org/10.1287/mnsc.48.8.1074.169). Management Science 48, 1074–1085. [Author copy](https://warwick.ac.uk/fac/soc/wbs/subjects/bsci/events/summerschool2015/abstracts/mosche_leshno_relevant_papers_-_preferred_by_all_and_preferred_by_most_decision_makers_almost_stochastic_dominance.pdf).
2. Tzeng LY, Huang RJ, Shih PT (2013). [Revisiting Almost Second-Degree Stochastic Dominance](https://doi.org/10.1287/mnsc.1120.1616). Management Science 59, 1250–1254.
3. Tsetlin I, Winkler RL, Huang RJ, Tzeng LY (2015). [Generalized Almost Stochastic Dominance](https://doi.org/10.1287/opre.2014.1340). Operations Research 63, 363–377.
4. Bernardo AE, Ledoit O (2000). [Gain, Loss, and Asset Pricing](https://doi.org/10.1086/262114). Journal of Political Economy 108, 144–172.
5. Luo C, He Z, Tan CH (2017). [Almost stochastic dominance under inconsistent utility and loss functions](https://doi.org/10.1017/jpr.2017.33). Journal of Applied Probability 54, 763–772.
6. Vallender SS (1974). [Calculation of the Wasserstein Distance Between Probability Distributions on the Line](https://doi.org/10.1137/1118101). Theory of Probability & Its Applications 18, 784–786.
7. Rioux G et al. (2024). [Multivariate Stochastic Dominance via Optimal Transport and Applications to Models Benchmarking](https://proceedings.neurips.cc/paper_files/paper/2024/file/4537592f9594a0522da99566b90380cc-Paper-Conference.pdf). NeurIPS.
8. Müller A, Wiesel J (2026). [Almost stochastic dominance via optimal transport](https://arxiv.org/abs/2607.28215). Preprint, arXiv 2607.28215. Abstract and indexed passages consulted.
9. Lizyayev A, Ruszczyński A (2012). [Tractable Almost Stochastic Dominance](https://doi.org/10.1016/j.ejor.2011.11.019). European Journal of Operational Research 218, 448–455.
10. Chen P, Jaillet P (2025). [Portfolio Optimization Based on Almost Second-Degree Stochastic Dominance](https://doi.org/10.1287/mnsc.2022.01092). Management Science 71, 7029–7055.
11. Hu J, Stepanyan G (2017). [Optimization with Reference-Based Robust Preference Constraints](https://doi.org/10.1137/16M1105050). SIAM Journal on Optimization.
12. Mastin A, Jaillet P, Chin S (2015). [Randomized Minmax Regret for Combinatorial Optimization Under Uncertainty](https://doi.org/10.1007/978-3-662-48971-0_42). ISAAC.
13. Kawase Y, Sumita H (2024). [Randomized Strategies for Robust Combinatorial Optimization with Approximate Separation](https://doi.org/10.1007/s00453-023-01175-3). Algorithmica 86, 566–584.
14. Dantzig GB, Wolfe P (1960). [Decomposition Principle for Linear Programs](https://doi.org/10.1287/opre.8.1.101). Operations Research 8, 101–111.
15. Sinha P, Zoltners AA (1979). [The Multiple-Choice Knapsack Problem](https://doi.org/10.1287/opre.27.3.503). Operations Research 27, 503–515.
16. Mehta A, Nadav U, Psomas A, Rubinstein A (2020). [Hitting the High Notes: Subset Selection for Maximizing Expected Order Statistics](https://proceedings.neurips.cc/paper_files/paper/2020/hash/b6417f112bd27848533e54885b66c288-Abstract.html). NeurIPS.
17. Swamidass SJ et al. (2010). [An economic framework to prioritize confirmatory tests after a high-throughput screen](https://doi.org/10.1177/1087057110372803). Journal of Biomolecular Screening 15, 680–686.
18. He D, Chick SE, Chen CH (2007). [Opportunity Cost and OCBA Selection Procedures in Ordinal Optimization for a Fixed Number of Alternative Systems](https://doi.org/10.1109/TSMCC.2007.900656). IEEE Transactions on Systems, Man, and Cybernetics, Part C.
19. Diecidue E, van de Ven J (2008). [Aspiration Level, Probability of Success and Failure, and Expected Utility](https://doi.org/10.1111/j.1468-2354.2008.00494.x). International Economic Review 49, 683–700.
