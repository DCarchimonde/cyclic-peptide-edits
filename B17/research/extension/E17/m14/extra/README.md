# PappExtra · Matched document resampling

This extension keeps PappExtra separate from the earlier 68 groups of
ExternalPapp. The inclusive roster has 121 groups, 108 source documents and
484 entries. The stricter metadata rule excludes inclusive groups 26, 75 and
76. Its 118 groups in 106 documents contain 473 entries. The strict analysis
uses its own frozen group order and simulation seeds. Its input check matches
the activity IDs of each retained group to those on the inclusive roster.
The two rosters overlap and cannot be counted as independent replications.

## Reproduction

Keep R13 and E17 beside each other. Run from their parent directory using
the R13 Python environment.

    python -B E17/m14/extra.py
    python -B E17/m14/extra.py --strict
    python -B E17/m14/extra.py --score
    python -B E17/m14/extra.py --strict --score

The first two commands check only the frozen inputs and forecasts. The two
scoring commands each rebuild every list before reading measurement records.
They use E17/m15/transfer/final_roster.csv and outcomes.json joined by
activity ID. The strict run writes only to the strict subdirectory.

## Methods and output

For each roster, draw 10,000 samples of whole documents with replacement
using seed 92817. Each document carries all its groups. The same draws
apply to both comparisons. The fixed analysis reweights the already chosen
lists. It can change the number of reads per group on average. The replanned
analysis reruns the allocation recurrence on every resampled roster with
exactly two reads per group on average. Duplicate copies can receive
different prefixes. Draws, action values and prices stay fixed at their
original indices within each roster. The weighted guard is decided for each
resample using the complete-support certificate in ../ablation.py or, where
needed, the exact finite minimum. Unweighted observed least gains are
computed separately for each pair in every draw. No models are refitted.

- guard_checks.csv gives forecast margins, lower bounds and schedule hashes.
- groups.csv gives each fixed list's group read counts, regret and hit status.
- contrasts.csv compares the priced guarded rule (new) with the top pair
  (two) and the guarded unit-price rule (guard) on the same roster.
- intervals.csv gives fixed-list and replanned results and paired 95%
  percentile intervals. A negative regret difference, positive hit fraction
  difference or positive direct least gain favors new. Only a lower endpoint
  strictly above zero supports an advantage over the stated penalty family.
- plan.log and score.log record the separate calls. Both use identical
  forecast-only logic. The earlier 68-group evaluation is not combined with
  either file.

As elsewhere, these are retrospective resampling summaries conditional on
fitted models, ordering and the observed assay reports. Cross-document
resampling does not supply independent assays or measure repeatability.

## Paired results at the original rosters and after reallocation

| Groups | Comparator | Mean regret difference | Hit fraction difference | Direct least gain |
|---|---|---|---|---|
| 121 | two | -0.02028 [-0.10995, +0.06482] | +0.04959 [-0.01681, +0.12903] | -0.01058 [-0.20359, +0.09816] |
| 121 | guard | -0.01910 [-0.06827, +0.04376] | -0.00826 [-0.04878, +0.04000] | +0.00883 [-0.15133, +0.06245] |
| 118 | two | -0.00442 [-0.09619, +0.07650] | +0.04237 [-0.02501, +0.12500] | -0.03764 [-0.23069, +0.08236] |
| 118 | guard | -0.00963 [-0.07035, +0.04438] | -0.01695 [-0.05085, +0.03540] | -0.01051 [-0.15494, +0.06415] |

Numbers in brackets are the 2.5th and 97.5th percentiles across paired document draws with exact reallocation. Both rules passed the forecast guard on each roster and on every resample. All twelve reported intervals span zero. Neither roster independently supports a strictly positive direct least gain. The plan-only and scoring runs reproduced identical SHA-256 schedule digests.
