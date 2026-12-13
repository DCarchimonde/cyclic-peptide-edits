# Which part of a cyclic backbone helps choose an edit site?

Adding the local pattern of substituted and unsubstituted amides to the decoder improved mean decisions under both original purchase orders in the two development studies. The improvement was more consistent in Townsend. The Kelly protocol intervals include zero. Using the richer representation to choose the purchases themselves increased mean regret.

## B99 primary experiment

We kept the B89 greedy D-opt reference order. Each reference supplies the observed difference in log10 PAMPA between two variants on one backbone. At every prefix the decoder estimates site scores with zero prior and kernel ridge regression, ridge 0.25. Its kernel is the average of the original structural kernel and a new site-centered context kernel. The original controls use the original decoder with greedy and exchange D-opt orders. Only the greedy comparison holds the measurements fixed.

| Study | Parents | Mixed context decoder | Greedy control | Difference [95%] | Exchange control | Difference [95%] |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Townsend | 636 | 0.12556 | 0.14115 | −0.01559 [−0.02189, −0.00909] | 0.14437 | −0.01881 [−0.02828, −0.00903] |
| Kelly | 458 | 0.20491 | 0.20956 | −0.00464 [−0.02152, +0.01518] | 0.20334 | +0.00157 [−0.01400, +0.02262] |

Regret is the loss in measured log10 PAMPA against the best available site. Tied forecasts share weight equally. We average over the eight budgets of 2 through 16 variants and 20 five-fold layouts within each parent, then equally over parents. Each layout holds out entire sublibraries. B28 eligibility excludes overlap in protocol, backbone, molecule ID and graph between the purchased and query sets. Eight purchases require eight distinct backbones and 16 distinct variant graphs per fold. Each study has 100 folds. The 5,000 paired protocol reweightings use 36 Townsend and 19 Kelly groups, conditional on the schedules. Each primary comparison requires a difference below −0.0000001, a negative upper interval limit and negative differences with equal weighting of protocols and of backbones. **Two of four comparisons passed.**

Changing only the acquisition kernel to mixed context raised regret to 0.15550 and 0.21742. Changing both acquisition and decoding yielded 0.14263 and 0.21746. The new order retained on average just 0.42 and 1.20 of the eight greedy references. The main gain in Townsend came from transferring the measured contrasts to candidate sites.

## How the representation works

Start at each candidate NH in the parent graph. Follow the macrocycle toward the next saturated carbon and onward to the carbonyl. Each unit starts with the ring nitrogen or ester oxygen and ends with its outgoing carbonyl. The parse permits an extra saturated carbon in a unit. Signed offsets from −3 through +3 wrap around the cycle. On six-unit rings the two endpoints describe the same opposite unit from different directions.

Each offset contributes a categorical indicator. Each of the six adjacent offset pairs contributes another indicator. We compute cosine similarity separately for three views, then take their arithmetic mean.

- The **state** view distinguishes NH, a nitrogen also in a five-membered ring, other substituted nitrogen, and ester oxygen.
- The **relative stereo** view uses the parity of each ring CH in backbone order, relative to the candidate's adjacent chiral carbon. A ring methylene contributes zero. Each unit retains its ordered tuple of parities.
- The **joint** view combines the two labels at each offset.

Rewriting each of the 2,336 option graphs from the candidate nitrogen reproduced every context. The state view alone produced 36 distinct patterns among 1,357 Townsend options and 72 among 979 Kelly options. These are graph descriptors. The calculation uses connectivity and specified stereochemistry alone.

## B99b retrospective checks

The B99 ablation retaining only the additional state view had the lowest mean regret of the nine B99 arms in both studies. B99b examines this observation on the same data. The B99 label `no_stereo_channel` and B99b label `state_mix` both mean equal weights for the original kernel and the added state kernel. The original kernel retains stereochemical information.

| Matched reference order | Study | Original decoder | State mix | Difference [95% protocol interval] |
| --- | --- | ---: | ---: | ---: |
| Greedy | Townsend | 0.14115 | 0.12159 | −0.01956 [−0.02701, −0.01213] |
| Greedy | Kelly | 0.20956 | 0.19789 | −0.01167 [−0.03170, +0.00997] |
| Exchange | Townsend | 0.14437 | 0.12393 | −0.02044 [−0.02797, −0.01269] |
| Exchange | Kelly | 0.20334 | 0.19050 | −0.01284 [−0.03238, +0.00895] |

At fixed greedy purchases, Townsend hit probability rose from 55.78% to 59.72%. Kelly rose from 51.37% to 53.08%. In Kelly the mean change in regret shrank from −0.01167 to −0.00290 when each protocol received equal weight.

To test whether the graph pattern must be aligned with the site, we permuted only the added state features among options of each parent. Each of 32 permutations was fixed across layouts and budgets. Every permutation increased integrated regret relative to the aligned representation under each order in each study. At greedy purchases the averages were 0.17747 and 0.23263. Replacing the added channel by a constant, which halves the original contrast kernel, yielded 0.14149 and 0.20954.

The controls also tested the isolated state kernel, NH versus other units, single offsets without adjacent pairs, radii one and two, and averaging the forward and reversed feature vectors before normalization. Removing direction improved the greedy mean in Kelly (0.18969) and worsened it in Townsend (0.12529). Radius one alone gave 0.12230 and 0.19719. The experiment supports testing aligned local state features with new data. It leaves the optimal width and direction open.

## Reproduce

Run from `B_PAMPA` in the CPU environment with the four archived inputs. Both commands require fresh output directories. The second verifies the packaged B99 summaries and regenerates the original purchase schedules. Each report records its input identifiers and hashes.

```sh
python scripts/ring_context.py --out runs/b99 --threads 1
python scripts/ring_context_controls.py --out runs/b99b --threads 1
```

- B99 replays [96 B89 values](results/ring_context/ring_replay.csv). See [designs](results/ring_context/ring_designs.json), [all nine arms](results/ring_context/ring_metrics.csv), [paired contrasts](results/ring_context/ring_intervals.csv) and [primary checks](results/ring_context/ring_status.json).
- B99b replays [144 B99 values](results/ring_context/controls_replay.csv). See [integrated contrasts](results/ring_context/controls_intervals.csv), [permutation outcomes](results/ring_context/controls_permutations.csv) and [structural counts](results/ring_context/controls_status.json). A negative regret difference favors the decoder in the left-hand arm. Rows with different purchase orders compare complete policies.
