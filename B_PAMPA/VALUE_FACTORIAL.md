# B98 · How much does the choice of reference pairs matter?

A lab has a budget for 2–16 variant measurements. Should it sample eligible reference pairs at random or choose them to cover different structural contrasts? Can it use only the direction of each measured difference? This retrospective analysis separates those questions on the same 636 Townsend and 458 Kelly parents as B51–B95. The acquisition means with the original decoder were already known from B51 and B89.

## Analysis plan

Rebuild the 20 five-fold protocol layouts from B28. Remove support panels sharing protocols, molecular identifiers, stereospecific graphs or stripped backbones with the query fold. Charge two distinct variant measurements for each binary reference and allow at most one reference per backbone. Use a given order at every prefix. An entire held-out fold shares one assay budget.

Cross the following factors at each of the eight budgets.

| Factor | Settings |
| --- | --- |
| Reference selection | Greedy D-opt, its B55 forward exchange refinement, 32 B46 random orders |
| Observation | Signed log-permeability difference, or its sign with zero retained |
| Combination | Full ridge solve, or just the diagonal of the same regularized matrix |

D-opt maximizes structural information volume in the reference contrasts. Random orders permute all eligible pairs, skipping previously chosen backbones. This gives backbones with more candidate pairs more chances to enter early. Each stream makes its own decisions before averaging losses.

Let C be the matrix of similarities of each query option to the first reference variant minus those to the second. Let R be the kernel between reference contrasts with 0.25 added to its diagonal. For a vector of observed differences y, score options by C times the solution to R x = y. Replacing y with its signs removes magnitude information. Replacing R with its diagonal adds single-pair forecasts without correcting for similarity between pairs. At one pair, full and diagonal scores coincide.

Lower regret means a smaller shortfall from the best measured option in log10 PAMPA. Average tied recommendations uniformly at the existing tolerance. Compute the fraction of optimal choices and the fraction of decisions with tie-averaged regret at least log10(2) as secondary outcomes.

### Primary and diagnostic comparisons

Use the original full ridge decoder with measured magnitudes. Compare each D-opt scheme with the 32-stream random mean. Average all eight prefixes and 20 layouts per parent before averaging parents within each study. For each contrast apply the B89 rule of a difference below −0.0000001, a negative upper 95% protocol reweighting limit, and negative differences under both protocol-equal and backbone-equal weighting. Evaluate the four comparisons jointly.

Use 5,000 paired reweightings by protocol and separately by backbone. Intervals condition on the realized designs. For each individual regret curve compute a simultaneous band from the 95th percentile of the maximum absolute centered deviation over its eight budgets. Also compare each full D-opt prefix with random at 16 and identify the earliest prefix where the upper band stays below zero. This is a diagnostic of the budget curve.

Inspect magnitude and covariance effects within each acquisition, and whether removing magnitudes changes the advantage of designed over random acquisition. Estimate Monte Carlo error across the 32 random orders aggregated by stream. All estimates are conditional on the two development studies.

## Reproduction

From B_PAMPA with the CPU analysis environment, run in a fresh destination.

```bash
python scripts/value_factorial.py --out runs/value_factorial --threads 1
```

The runner commits the structural schedules to hashes before scoring and verifies both D-opt series against B89 and the random series against B51. The outputs contain aggregate results only.

## Primary results

The [144 archived values](results/value_factorial/replay.csv) all reproduced. All four differences favored structural design on the eight-budget mean. Three met the joint analysis rule. Kelly's greedy contrast had a positive upper protocol limit.

| Study | Random regret | Greedy D-opt minus random, 95% interval | Exchange D-opt minus random, 95% interval |
| --- | ---: | ---: | ---: |
| Townsend | 0.17101 | −0.02986 [−0.04060, −0.01960] | −0.02664 [−0.03811, −0.01632] |
| Kelly | 0.22680 | −0.01725 [−0.03956, +0.00682] | −0.02346 [−0.04474, −0.00319] |

The simultaneous protocol bands first stayed below the random-16 reference at 16 assays for Townsend and never did so for Kelly. On this criterion neither design established a sustained budget saving.

## Magnitude information depended on the schedule

The direction of the estimated magnitude effect changed between structural design and random sampling. Within a design, positive differences below favor the sign-only decoder. Each interval reweights protocols and holds the schedules fixed.

| Study | Greedy full − sign | Exchange full − sign | Random full − sign |
| --- | ---: | ---: | ---: |
| Townsend | +0.00226 [−0.00365, +0.00857] | +0.00527 [−0.00052, +0.01150] | −0.00416 [−0.00565, −0.00281] |
| Kelly | +0.00766 [−0.00551, +0.01863] | +0.00908 [−0.00469, +0.02167] | −0.00193 [−0.00373, +0.00003] |

Subtracting the random column from each D-opt column gives the interaction. The paired 95% intervals were positive for both Townsend contrasts and spanned zero for both Kelly contrasts. All four within-D-opt intervals spanned zero. The change in sign alone is insufficient to conclude that discarding magnitudes improves D-opt.

The [cell means](results/value_factorial/means.csv) include the diagonal approximation and the Monte Carlo standard error for random regret. The [paired contrasts](results/value_factorial/contrasts.csv) use positive values when the first method loses more. Blank budget rows average all eight prefixes. See the [run record](results/value_factorial/status.json).

## Follow-up on the random sampling unit

After the primary readout, we compared sign-only D-opt directly with magnitude-aware random selection. We also sampled 32 new orders per fold, choosing eight distinct backbones uniformly, then one eligible pair uniformly within each. The new streams use seed vector [2026121498, study index, layout, fold, stream]. Both random designs retain the full ridge solver. We report paired differences for the eight-budget mean, first holding the labels fixed and then changing both the acquisition and the labels. This follow-up uses the same studies and estimates sensitivity to the sampling rule.

```bash
python scripts/value_sampling.py --out runs/value_sampling --threads 1
```

### Sampling results

All 288 historical endpoint checks reproduced. Using only the signs of the measured differences preserved the D-opt advantage over random sampling. The table compares the sign-only D-opt decoder with the magnitude-aware random decoder. Each cell shows a difference in integrated regret and its paired 95% protocol interval.

| Study and schedule | Random over pairs | Random over backbones |
| --- | ---: | ---: |
| Townsend, greedy | −0.03212 [−0.04445, −0.02067] | −0.03685 [−0.05005, −0.02459] |
| Townsend, exchange | −0.03191 [−0.04581, −0.01932] | −0.03663 [−0.05163, −0.02302] |
| Kelly, greedy | −0.02491 [−0.04574, −0.00421] | −0.02518 [−0.04636, −0.00447] |
| Kelly, exchange | −0.03254 [−0.05157, −0.01400] | −0.03281 [−0.05196, −0.01372] |

Holding sign-only decoding fixed on both sides also favored D-opt in all eight comparisons. Against magnitude-aware random sampling over pairs, sign-only D-opt increased optimal choices by 3.34–4.41 percentage points and reduced large losses by 2.62–3.74 points across the four comparisons. The signs came from the same quantitative measurements. These estimates describe how the decoder uses measured information at a fixed cost.

The [cell means](results/value_sampling/integrated.csv), [paired contrasts](results/value_sampling/contrasts.csv) and [schedule hashes](results/value_sampling/plan.json) record the follow-up. Its script checks the archived B98 outputs in [results/value_factorial](results/value_factorial).
