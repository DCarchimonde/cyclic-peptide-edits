# How local calibration changes the first choice of a methylation site

[Chinese results and reproduction guide](REFERENCE_RESULTS.md) · [Earlier decisions](HISTORY.md) · [Experiment files](results)

## Decision and unit of analysis

A query is one parent macrocycle with at least two measured single-site backbone N-methyl variants. The task is to nominate one variant. For parent $i$, let $y_{ij}$ denote the measured log₁₀ PAMPA permeability of option $j$. The set $T_i$ contains every option whose score falls within $10^{-7}$ of the maximum. The primary loss is

$$
L_i = \max_j y_{ij} - |T_i|^{-1}\sum_{j\in T_i} y_{ij}.
$$

A smaller value means a better first choice. Hit probability gives each tied recommendation equal weight and credits all experimentally tied best variants. The large-loss indicator tests whether $L_i$ reaches $\log_{10}(2)$. A loss of 0.301 corresponds to a twofold gap in permeability for an untied choice.

The two historical development series contain 636 Townsend and 458 Kelly parents, with 1,357 and 979 eligible options. [The population expansion](EXPANDED_CENSUS.md) adds nine Townsend parents previously missing from the common prediction set. The [earlier eight-series benchmark](README.md) answers a different question about prediction without buying calibration data in the target series.

[Chen et al. (2026)](https://doi.org/10.1186/s13321-026-01315-1) found modest gains in random-split permeability regression with site annotations and no clear average improvement in within-family ranking. Here we evaluate the **first recommendation** after a fixed number of additional measurements. We hold the reference molecules and measured differences constant when testing the contribution of the ring description.

## Which labels are available?

For each of 20 layouts of each study, keep each assay sublibrary in a single fold. Each of five folds defines a fresh query batch. From the other folds take only complete two-option reference menus. Exclude overlap with the query batch in protocol, stripped backbone, compound identifier or stereospecific molecular graph. [The identity and eligibility code](scripts/heldout_design.py) fixes these sets. One schedule serves the whole query batch. Each selected pair uses a different backbone. The first $k$ pairs cost $2k$ variant measurements, with $k=1,\ldots,8$. Retrospective scoring reads only the selected observations for that prefix and uses the query outcomes to evaluate decisions.

For the original kernel $K_0$, let $C_{\rm change}$, $C_{\rm site}$ and $C_{\rm parent}$ be cosine similarities of signed changes in circular fingerprint counts, site-rooted environments and parent fingerprint counts. The [structural kernel](scripts/support_design.py) multiplies the mean of the first two by $(1+C_{\rm parent})/2$. Greedy D-opt chooses contrasts by conditional variance. Exchange D-opt refines the resulting order in one forward pass using cumulative regularized log determinant. Both use $K_0$. Random orders permute eligible menus and skip already selected backbones. Where used, 32 random streams are scored separately before taking the mean. [Backbone-uniform sampling](VALUE_FACTORIAL.md) is a separate comparison.

## How measurements affect rankings

Let $A$ take left-minus-right differences of the paid reference options and $d$ contain their observed differences. Given initial scores $p$ on all options, the quantitative kernel ridge scores for query rows $Q$ are

$$
s_Q=p_Q+K_{Q,:} A^\top (A K A^\top+0.25 I)^{-1}(d-Ap).
$$

The main score uses $p=0$. [B106](PRIOR_BENCHMARK.md) separately starts from archived outer-series predictions. For the zero-prior variants, B102 replaces $d$ by $\operatorname{sign}(d)|d|^a$ elementwise for $a\in\{0,0.25,0.5,0.75,1\}$. Exact ties contribute zero. The [prefix check](results/contrast_precision/status.json) compares triangular solutions to independent solves on the paid data.

At the candidate nitrogen of the **parent** graph, record seven cyclic offsets from −3 to +3. Each offset distinguishes NH, nitrogen in a five-membered ring, other substituted nitrogen and ester oxygen. Encode state at each position and adjacent state pairs with their offsets. Add the feature vector for the reverse traversal before unit normalization. This removes traversal direction from the extra channel while retaining the site anchor. For a six-unit ring the two extreme offsets map to the same opposite unit. The [mixed kernel](scripts/ring_context_controls.py) averages $K_0$ and the inner product of the normalized state vectors. The original kernel retains chirality. [B99 controls](RING_CONTEXT.md) cover stereochemistry, window size, alignment and within-parent permutations.

B103 combines exchange selection, the mixed kernel and the sign of each paid difference. B104 uses the same selection and kernel with signed ranks. For each prefix, round absolute gaps to 12 decimals, drop zeros when ranking, take midranks, divide by the number of nonzero gaps and restore the signs. Zeros remain zero. B107 isolates the representation by holding the transform fixed in each paired contrast. B108 uses untransformed measurements in a two-by-two comparison of selection and representation.

## What each comparison estimates

| Question | Controlled comparison | Evidence |
|---|---|---|
| Does a new schedule help? | Balanced path against two original D-opt schedules | [B93–96](results/path_review/README.md) |
| How do selection and score updates interact? | D-opt or random, quantitative or sign, full or diagonal solve | [B98](VALUE_FACTORIAL.md) |
| Does transfer of fitted signed moments help? | Same paid options, forecast trained on the opposite study | [B101](MOMENT_DECODER.md) |
| How much magnitude information is useful? | Five powers × two kernels × two purchase orders | [B102](results/contrast_precision/intervals.csv) |
| Can the joint policy beat both original controls? | Full pool, mixed sign decoder under exchange | [B103](results/reference_context/contrasts.csv) |
| How do missing high-use references matter? | Reselect after each of 256 missing sets | [B100](REFERENCE_STABILITY.md), [B104](results/signed_rank/contrasts.csv), [B107](results/state_ablation/contrasts.csv) |
| How much selection is possible? | Nested pools of 8, 16, 32, 64 or all eligible backbones | [B105](POOL_SIZE.md) |
| Does ring context help at fixed measured values? | Quantitative update using the same exchange purchases | [B108](POOL_FACTORIAL.md) |
| How much depends on the source of measurements? | Use the opposite study as donor | [B109](CROSS_STUDY.md), [B112](TRANSFER_POOLS.md) |
| Does one sublibrary account for the result? | Omit queries alone, then omit both queries and donors | [B110](QUERY_HETEROGENEITY.md), [B111](PAIRED_OMISSION.md) |

B100 ranks the eight most frequently used reference backbones by prefix exposure in the original two D-opt schedules. Each experiment with a missing set removes those backbones before reselection. Equal weights on all 256 sets correspond to independent 50% unavailability of each of the eight. This is an imposed stress distribution. B107 also averages uniformly within each missing count $k$. For a common deletion probability $p$, the mean is the weighted sum of the nine stratum means using binomial probabilities $\binom{8}{k}p^k(1-p)^{8-k}$. The [sensitivity table](results/state_ablation/mixtures.csv) covers 0 through 1 in increments of 0.01.

## Uncertainty and interpretation

Average losses over budgets, repeated layouts and any specified pool draws within each query parent, then give each parent equal weight. Resample the 36 Townsend or 19 Kelly **query sublibraries** 5,000 times using common multinomial weights for each arm. Recompute the paired mean with the resampled parent denominator and take the 2.5th and 97.5th percentiles. Separate calculations give equal weight to each sublibrary or each backbone. A comparison passes the original rule when the change is below −1e−7, the upper sublibrary limit is negative and both equal-weight estimates are negative. The number of required comparisons varies by experiment.

These intervals condition on the chosen schedules, observations and fitted models. Repeated layouts and redraws reuse the same parents. B107 additionally takes the 95th percentile of the maximum absolute bootstrap error over three transforms and nine missing counts within a study. Its common radius also bounds convex mixtures of these counts. B110 uses the analogous maximum over eight budgets. B111 recomputes the selected references under each single omission. Across rounds, choices of representations and sensitivity analyses used earlier outcomes from both studies. A new study with its own paired calibration set would test the fixed B108 decision rule independently.

## Verification

The [second implementation](scripts/verify_reference_context.py) shares the input and split definitions, then reconstructs ring encodings, purchases, prefix solves and paired summaries. It checks all 256 B104 patterns, both studies and seven arms. The [record](results/context_check/status.json) contains 6,948 scalar checks, ten schedule hashes and a largest absolute error of 3.78 × 10⁻¹⁵. In Townsend fold 45, changing the order of floating-point subtraction in exchange selection changed 32 of 256 orders. The released analysis preserves the original B55 arithmetic. [Rebuild details](results/path_review/README.md) document the schedule and training caches.
