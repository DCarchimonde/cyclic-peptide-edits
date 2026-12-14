# Dependence among formula groups

The allocation lists are unchanged. This post hoc analysis tests how the uncertainty estimate responds to shared scaffolds within one source. A second calculation measures structural similarity to each training set.

## Findings

At the primary cap of 173 and with the historical predictor, integrated purchases lower mean regret by 0.075324 against coverage and by 0.075292 against exposure. The original equal-group bootstrap treats 239 menus as exchangeable units. With connected scaffolds as the resampling units, the descriptive 95% intervals cross zero for both comparisons. Removing one typed component at a time preserves both positive point differences.

| Comparator minus integrated regret | Mean | Menu bootstrap | Typed scaffold bootstrap | Range after omitting one typed component |
|---|---:|---:|---:|---:|
| No new reads | 0.180842 | 0.122350 to 0.245399 | 0.084406 to 0.257437 | 0.140540 to 0.188721 |
| Coverage | 0.075324 | 0.002996 to 0.149586 | −0.042479 to 0.158753 | 0.039575 to 0.085694 |
| Exposure | 0.075292 | 0.006173 to 0.146535 | −0.024546 to 0.148385 | 0.041358 to 0.086006 |
| Analytic bound | 0.006581 | −0.016128 to 0.030867 | −0.016142 to 0.026747 | 0.000995 to 0.011323 |

Under the coarser generic definition, 177 menus belong to one component. The resulting 29-component distribution is very sensitive to how often that component appears. Omitting one generic component can reverse the sign against either simple control. No resampling scheme here establishes transport across laboratories.

The historical fit uses 2,336 rows and shares no typed or generic scaffold with the test inventory. Across the 693 candidates the median similarity to the nearest training example is 0.160 and the largest is 0.278. The historical set is chemically distant.

With the 506 extra same-source rows, the median nearest similarity is 0.747 and 517/693 candidates reach at least 0.7. Two pairs have identical binary fingerprints, yet both differ under sparse Morgan count fingerprints. A total of 265 candidates in 156 menus share a typed scaffold with this training set. The generic definition yields 525 candidates in 224 menus. Disjoint formula groups therefore allow considerable structural overlap. The calibration and transfer conditions differ in both available observations and chemical proximity.

## Method and reproduction

A typed scaffold is the RDKit Murcko scaffold with atom and bond types retained, serialized without stereochemistry. A generic scaffold applies `MakeScaffoldGeneric` to the same scaffold before serialization. Link test menus whenever any candidates share a scaffold, then take transitive connected components separately for each definition. For the typed definition this gives 106 components, the largest with 34 menus. The similarity scan uses the forecast's 2,048-bit chiral radius-two Morgan fingerprint and Tanimoto similarity.

For each definition, draw as many components with replacement as observed, with equal component sampling probabilities. Each draw keeps every menu in the selected component, including multiplicities. Divide the sum of the paired differences by the number of menus in the resample. Take the 2.5th and 97.5th percentiles of 20,000 draws with seed 20261214. The forecasts, purchases and observed outcomes remain fixed, so the uncertainty calculation conditions on the archive and ignores refitting and replanning. Components describe a choice of structural grouping and need not be independent.

- [Components](components.csv) covers point reads only. Each of 144 rows checks the observed mean against the archived comparison. Omission ranges use all leave-one-component-out means.
- [Overlap](overlap.csv) counts scaffolds and nearest neighbours against each training set. Count fingerprints are checked only for pairs with identical binary fingerprints.
- [Strata](strata.csv) reports effective reads in menus sharing or not sharing a training scaffold. Each subset inherits the global purchase list. Comparing the losses within a subset may compare different spends.

Run from B_PAMPA after reconstructing both the inventory and score tables. Substitute the inventory directory produced by `macro_inventory.py` for `runs/macro_inputs`.

~~~sh
python scripts/verify_macro.py --scored results/closure/macro/scored
python scripts/macro_dependence.py --inputs runs/macro_inputs --out runs/dependence
~~~

The first command uses integer arithmetic for costs, exact draw counts, doubled prior weights and printed log values scaled by ten million. It compares the archived fixed plans, randomized ties and lotteries without importing the original scorer. Its optional `--out` argument exports audit tables. The second command uses its per-menu losses and the original structural bank.
