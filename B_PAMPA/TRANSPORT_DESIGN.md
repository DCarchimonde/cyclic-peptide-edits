# Can a measurement on one backbone inform a site choice on another?

## The decision

A reference experiment costs two variant measurements on one backbone. The decision maker must recommend one N-methylation site on each of several other parents. Use the original kernel ridge decoder, true measured variant differences, and budgets of 2, 4, …, 16 molecules. The acquisition policy must commit to an ordered list of eight references before seeing any target response. A repeated fold is a layout, not another study.

Both Townsend (636 parents) and Kelly (458 parents) are development studies. Earlier results informed this protocol. The [previous experiment](results/pilot_review/README.md) found no aggregate advantage of using four early measurements to select one of the available continuations. The next question is whether another study can teach the design how well individual contrasts transfer and whether optimizing a complete order improves the decisions made along the way.

This is related to [transductive experiment design](https://www.dbs.ifi.lmu.de/~yu_k/experiment_design.pdf) and to the [earlier fixed-decoder analysis](CHOICE_DESIGN.md) in this repository. The hypothesis concerns a learned single-reference quantity, its propagation through a fixed decoder and joint optimization of all budgets. No methodological priority is claimed.

## B87. What a single measured pair can teach

Let $D_i$ be the measured log permeability difference between options $u,v$ on a query parent. Let $Y_j$ be the analogous measured contrast for a reference pair $a,b$ on another backbone. Model the signed moment

$$
H_{ij}=E[D_i\,\operatorname{sign}(Y_j)/2\mid\mathrm{structure}].
$$

With a single reference and an exact binary decision, the expected advantage over a random site is $\operatorname{sign}(C_{ij})H_{ij}$ under the decoder's contrast alignment $C_{ij}$. This form handles an unfavorable transfer. The numerical decoder still uses the archived benchmark tie tolerance.

For each direction, fit two ExtraTrees regressors on the opposite study only. Purge donor menus with shared molecular identifiers, graph keys or backbone IDs with any target menu. Require different protocols and backbones between the two donor menus, no shared IDs or graph keys, and an eligible binary reference. Every retained donor query parent carries equal total weight. The ordered interactions are dependent. Their count is not the study size.

Use four fixed structural similarity matrices covering the full kernel, whole-molecule changes, local site environments and products. For the four cross-similarities, compute the signed contrast, normalized contrast, and product of row and column differences. Align all these terms to the first nonzero interaction. Add mean similarity, absolute row and column differences, and both contrast variances. Fit the aligned moment and undo the alignment on prediction. A double zero gives no recommendation. Reversing a pair changes the sign of the moment while preserving the decision. The code checks feature symmetry before fitting.

Use 64 trees, depth 11, minimum leaf size 128, feature fraction 0.65 and seed 860021. For the negative control multiply every within-backbone contrast by a common random sign drawn once per backbone with seed 860019. This preserves the magnitude of each training response and destroys directional consistency between backbones. One such draw is a diagnostic only.

## B86 and B88. From one pair to a sequence

For a reference set $S$, let $R$ be the working reference contrast covariance with the original ridge of 0.25 on the diagonal, and let $a_i=C_{iS}R_{SS}^{-1}$. Model the value at one budget by

$$
V(S)=\sum_i w_i
\frac{\sum_{j\in S}a_{ij}\sqrt{R_{jj}}\,\widehat H_{ij}}
{\sqrt{a_i R_{SS}a_i^\top}}.
$$

A numerical zero denominator contributes zero. Under a centered joint Gaussian law with the correct reference covariance and moments, $\sqrt{R_{jj}}H_{ij}=\operatorname{Cov}(D_i,Y_j)/\sqrt{2\pi}$. Substitution gives the binary expected signed gain for this fixed linear rule. In general the forest moments may be inconsistent with a single joint distribution. The projected value is a surrogate and can be wrong in scale or direction. Binary queries have unit weight before averaging over parents. With three options use half the sum over pairs under central symmetry. With more options use the average over triples, giving weight $3/[m(m-1)]$ per pair in a menu of size $m$. The final empirical readout always evaluates the complete menu.

The objective is the equal-weight average of $V(S_k)$ over eight nested prefixes. Every prefix uses different reference backbones. Both original D-opt orders are included in the shortlist. Fill remaining places up to 12 references with the full-pool greedy order for the objective, then its one-step ranking. Keep the anchor union intact even if larger, up to 16. The search has no global guarantee outside this shortlist.

For each admissible nonempty subset with at most eight members use

$$
F(S)=V(S)+\max_{j\in S}F(S\setminus\{j\}),\quad F(\varnothing)=0 .
$$

Backtracking from the best eight-member subset gives an exact optimizer on the shortlist. Direct linear solves verify the chosen path and check the surrogate against both anchors in every fold. Local B86 checks also compare against exhaustive enumeration on artificial arrays. No surrogate guarantee implies an empirical win.

## Fixed controls and interpretation

| Policy | What it measures |
|---|---|
| transport_dp | Primary learned signed value with nested subset search |
| geometry_dp | Replace the scaled learned moments by the original contrast covariance divided by $\sqrt{2\pi}$ and rebuild the shortlist |
| shuffled_dp | Rebuild the policy from the backbone sign randomization |
| transport_greedy | Same moment estimates, greedy selection from the full eligible pool |
| transport_volume | On the primary shortlist, optimize log determinant plus a single-reference quality bonus |
| d_opt_dp | On the same primary shortlist, optimize cumulative log determinant with the identical subset search |
| conditional_swap, blind_swap | Replay both previous pilot policies, including their original information rules |
| d_opt_binary, d_opt_exchange | Replay the original D-opt controls |

For the weighted determinant, compute each reference quality $u_j$ as the query-weighted positive part of the one-reference signed gain, summed across contrasts. Add $\log[(u_j+\bar u)/(2\bar u)]$ per selected reference, taking all bonuses as zero if the mean over the full eligible pool is zero. Both determinant controls share the primary shortlist and number of states. The unweighted determinant therefore also receives information through shortlist membership. The two original D-opt schedules remain unchanged.

B89 verifies 192 archived endpoint values. Lower integrated regret means less loss against the best measured site. Evaluate the primary against both original controls in each study. Require all four differences below −1e−7, their upper 95% paired protocol reweighting limits below zero and negative protocol-equal and backbone-equal differences. Use the same rule separately against both matched-search determinant controls and against the geometry and shuffled policies. These give internal_support, stronger_support and transfer_support. No secondary outcome replaces a failed primary criterion. Reweighting uses 5,000 draws conditional on the fitted models and fixed orders. It cannot account for the sequence of past experiments or new study variation.

B92 checks the ranking of single measurements against all realized first-step losses only after the orders and B89 results are locked. It also reconstructs all 2,000 first-pair losses by fold and policy. Its descriptive rank correlations do not enter training or method selection.

## External data remain separate

B90 revisits the [ACS mixed-series study](https://doi.org/10.1021/acs.jmedchem.4c01956) and [saddle-shaped macrocycles](https://doi.org/10.1021/jacs.3c10949). It raises the first workbook's bounded retrieval limit from 4 to 48 MiB, checks known digests, and inspects named structure columns only. The earlier 24-row CSV is a pooled feasibility check. B91 separates two merged peptide headings in the [previously archived workbook](https://doi.org/10.1038/s41589-026-02237-7). The numbering on another sheet is not treated as a chemical identity key.

A useful structural group needs two distinct products of single backbone N-methylations at different sites on one common parent. It still needs review for provenance, identity, prior use, overlap and matched PAMPA protocol. Testing the full measurement design also requires at least eight disjoint binary reference backbones and separate query backbones. For this discovery run the confirmed validation count stays at zero. No external outcome is unlocked or scored.
