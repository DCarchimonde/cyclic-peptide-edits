# Zero new measurements with historical training

**Planned comparison.** This retrospective addition uses the established Townsend and Kelly development pool. Freeze seven structural predictors before computing their scores on the 23 outside menus and the separately recovered Golosov pair. The cutoff-year analyses cannot use this predictor to claim a prospective timeline. Both development studies are always used in its final fit. Prior historical estimates on these same external records are known.

**Outcome.** On each development menu use the measured option score minus that menu's mean score, expressed in log10 permeability units. Center the fitted option scores within every menu as well. Each option contributes one training row. The structural selectors and outcome-free query transform use the same menu membership as the archive. The labels for training come only from the development rows.

**Candidates.** Five kernel ridge regressions use (1) the archived edit fingerprint kernel, (2) symmetric ring-token similarity, (3) their equal-weight average, (4) Tanimoto similarity of radius-two chiral 2,048-bit product Morgan fingerprints, or (5) an unnormalized linear kernel on NH count vectors divided by sqrt(12). Double center each kernel separately within menus. Use ridge 0.125 on the option kernel, equivalent to contrast ridge 0.25 for binary menus. A sixth estimator uses 256 extremely randomized trees on anchored local chiral Morgan bits, one-hot ring tokens and the three NH counts. A seventh averages the tree, edit and ring predictions in equal weights. Keep uniform choice as a fixed comparator.

**Selection.** Predict Townsend from Kelly and Kelly from Townsend. Give each protocol equal weight within its target study after averaging menu regrets within protocol. For each model, divide the mean regret in each study by the corresponding uniform regret and minimize the larger ratio, with alphabetical tie-breaking. Refit on both development studies and retain the selected estimator's centered predictions. An option within 1e-7 of the highest score shares selection probability uniformly with all near-maxima. For held-out assessment use the existing menu, backbone, source, team hierarchy.

**Separation.** The outside scoring stage must first read the frozen predictions. All seven predictors are fitted without newly purchased measurements. The two training reports share investigators. The outside archive groups publication authors and assignees, not verified laboratory operators. Thorpe acknowledged advice from a development investigator. Eligibility and source reconciliation required knowing availability and study records. No new held-out response values enter fitting or model choice. Training information is shared across held-out folds.

Run from B_PAMPA using the pinned inputs and assertions enabled. Use the same output directory in order.

~~~sh
python scripts/free_prior.py --out runs/free --stage fit
python scripts/free_prior.py --out runs/free --stage score
~~~

The fit stage writes all development protocol summaries, the criterion, a structure split audit, the seven external forecasts and uniform baseline in all_predictions.csv, plus predictions.csv containing the selected score for each of 54 option IDs. This score is a contrast-scale prior. It cannot be used directly as an absolute response predictor. The score stage checks prediction hashes, reconstructs the archived outcomes and reports all methods without further model selection.
