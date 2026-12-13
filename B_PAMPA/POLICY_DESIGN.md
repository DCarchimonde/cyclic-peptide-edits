# Can the cost of changing a measurement plan transfer across studies?

## What is being tested

A query is a parent with two or more measured backbone N-methylation options. The loss is the difference between the best observed log permeability and the chosen option, averaging over tied predictions. At each budget the measurements available for calibration are pairs of variants on other backbones. Each pair costs two molecules. One ordering supplies the eight nested budgets of 2, 4, …, 16. The reference forecasts use the same structure kernel, zero prior, ridge 0.25 and within-pair observations throughout.

[Batch 62](results/exchange_review/README.md) retained almost all the reference information but failed the decision criterion. Here we estimate how much loss each change would save and how much it would add, using historical experiments from the other study. Historical labels provide extra supervision. The two D-opt baselines have the same **target** measurement budget but require no historical training. The learned-anchor comparison controls for access to this history.

The hypothesis concerns a particular paired purchase problem. Related work includes [learning acquisition rules from data](https://proceedings.neurips.cc/paper/2017/hash/8ca8da41fe1ebc8d3ca31dc14f5fc56c-Abstract.html) and [site-conditioned modeling](https://doi.org/10.1186/s13321-026-01315-1). This is a new project experiment. Novelty and superiority remain open.

## B68. Structural action set

Reuse the hash-locked B63 plans, regenerating the structural designs only if necessary. Retain both greedy and exchange D-opt orders. For each order and position, consider two feasible substitutions into that position, leaving every other purchase fixed. The first maximizes a Gaussian decision proxy at that prefix. The second is sampled uniformly from the remaining admissible replacements, when present. Remove duplicate orders. There are at most 34 actions per fold. All are checked for distinct backbones, measured endpoints, disjointness and cost. Candidate generation uses structural fields only. The benchmark reader also checks outcome completeness as part of input integrity.

Let z be a zero-mean Gaussian difference in true utility between two query options. Let m be its posterior mean after observing one prefix. If the better option is picked by the sign of m, expected gain over a fair choice is E|m|/2 = SD(m)/sqrt(2π). This is exact under the assumed binary model. For larger menus average over pairwise contrasts within each parent. The larger-menu proxy need not equal the expected top-choice gain.

For a pair of plans, use a Cholesky factor of each observation covariance to form whitened innovations. The posterior mean variance of each query contrast is the prefix sum of squared innovation loadings. The cross-covariance between the two posterior means uses shared measurement noise for identical purchases. Under a centered bivariate Gaussian model, the sign disagreement probability is arccos(correlation)/π. A degenerate score contributes half disagreement against a nondegenerate score. Two degenerate scores or identical prefixes contribute zero. These quantities are structural features. Their calibration to actual decision loss is empirical. The code checks orientation invariance for one alternative in every fold.

## B69 and B70. Learning the value of one substitution

Both development tables are available in this retrospective workflow. Each direction uses a separate fit. When targeting Kelly, training outcomes come only from Townsend, and conversely. Exclude training menus sharing a backbone identifier, graph key or compound identifier with any target menu. Purge affected historical queries and orders before constructing historical labels. Retain the original target population and report the purges.

Replay every remaining historical alternative against greedy D-opt using the original decoder. For each historical parent form two responses by averaging the positive and negative parts of the loss reduction over the eight budgets. Each retained parent receives equal total weight across layouts and alternatives. Fit a two-output ExtraTrees regressor with 64 trees, depth 9, minimum leaf size 96, feature fraction 0.75 and seed 680071. The candidate seed is 680013 plus study index. The within-fold permutation seed is 680054. Neither target outcomes, source names nor chemical identifiers are policy features.

For the target fold, select the action with the largest mean predicted saving minus predicted harm over query parents. Greedy D-opt has exactly zero incremental gain. Ties favor earlier proposals with greedy first. Freeze the complete purchase schedules and their hashes before B71 scores target choices. A study serves as the historical donor in the reverse direction, so this is a reciprocal development comparison. The number of replicated decisions is not a sample size.

| Method | Question |
|---|---|
| learned_swap | Does learning the value of changes help? |
| learned_anchors | Is choosing between the two unchanged D-opt schedules with the same model sufficient? |
| permuted_swap | Do gains survive a common shuffle of non-reference action labels inside each training fold? |
| single_swap | How well does the Gaussian proxy select from exactly the same proposals without labels? |
| d_opt_binary, d_opt_exchange | Can the proposed policy beat both original anchors? |
| protocol_exchange, query_trace_binary | Are the earlier query-directed alternatives reproduced? |

## B71. Scoring rules fixed for the next local run

Verify 192 historical endpoint values. For each of 636 Townsend and 458 Kelly parents, average the regret over the 20 held-out layouts and eight budgets. Split by protocol, with five blocks per layout. Retain all menus, including ties. Reweight protocols jointly over methods and budgets in 5,000 draws and repeat by backbone for sensitivity. These intervals condition on fitted policies and realized schedules. They do not incorporate refitting, repeated development or between-laboratory uncertainty.

* **internal_support** requires all four integrated regret differences against both D-opt controls in both studies to be below −1e−7, with upper paired protocol limits below zero and negative protocol-equal and backbone-equal differences.
* **falsification_pass** separately applies the same rule to the six comparisons with learned_anchors, permuted_swap and single_swap. Interpret it only alongside the primary criterion. One permutation is a diagnostic, not a randomization test.
* Report every budget, hit rates, large mistakes, gain and harm separately. The calibration table compares predicted benefit with realized savings, weighting by query count to recover the primary greedy contrast with reversed sign. Positive optimism means the model overestimated its benefit.

A passing run alone establishes neither algorithmic superiority nor external replication.

## B72. Independent source discovery

Search 18 additional artificial-membrane descriptions, veto six cellular assay phrases and exclude prior ChEMBL records across years, source-registry DOIs, known aliases and prior studies. Check whole and stripped graphs and the 0.80 fingerprint flag against the two reference collections. Only identifiers, publication metadata and structures are requested. The search can complete with zero eligible leads. It is bounded by request and time limits, with release-aware cache reuse. No outcome is released.

A named parent with at least two variants at different backbone sites can support a site-choice example after manual identity, provenance, assay, censoring and overlap review. A full test of measurement design additionally needs disjoint query and support sets, including at least eight admissible binary reference pairs for the full budget. Before unsealing, document all previous use, freeze the training sources and policy, and lock both controls and predictions on the new study. Do not substitute a single example for that test.
