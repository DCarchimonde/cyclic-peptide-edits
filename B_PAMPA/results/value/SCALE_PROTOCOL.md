# Retrospective batch decisions under a budget for direct measurements

## Design fixed before inspecting the new policy scores

Use the archived 636 Townsend and 458 Kelly development menus. Take each whole report as a single batch and fit only on the opposite report. These studies share investigators and were used to choose the NH regression in the earlier development comparison. This exercise describes behavior at scale within development. Use no external records.

A purchase reveals the archived value of one product in the target study. A repeated option is charged once wherever it occurs in that report. All selected actions complete whole menus. A menu whose entire product set has been purchased is resolved exactly, including menus completed through sharing. In all other menus retain the unchanged NH decision, ignoring any individually revealed options. This is a nonadaptive, deterministic-response replay, with no transfer from purchased values to unresolved menus. Assume a unit price per distinct record and no separate setup cost. This cost model excludes replicates, controls, synthesis and the sunk training data.

Fit ridge regression on within-menu centered NH counts with penalty 1.5 on the unscaled counts. The response is the archived log10 permeability minus its within-menu mean. The option score is a within-menu contrast. Use the same 1e−7 boundary for top ties as in the free-prior study. At each budget report mean regret per menu and expected top hit. Also report regret under equal protocol weighting and the cost and completion fraction. No estimated uncertainty on the two related studies is implied.

Use the floor of 0, 5, 10, 20, 25, 33⅓, 50, 75 and 100% of all distinct target products. The main comparison at 25% is the calibration policy against maximum coverage. Evaluate all of the following without picking a winner for downstream deployment.

* Shuffle menus uniformly. Traverse the order buying each affordable whole menu.
* Break ties randomly within ascending or descending order of the predicted top-two gap and use the same traversal. Include a traversal with only a tied-top indicator.
* Solve the exact maximum number of completed menus. Use the same optimization for each of four weighted criteria. The ties-first objective maximizes initially tied menus then total menus. The closest and largest criteria assign weights 2−g and 1+g with g equal to the top-two gap divided by the largest such gap in the batch. The calibrated criterion estimates preventable regret by menu size (two, three or more) and gap (tie, positive through 0.10, above 0.10). Obtain those six cells from leave-one-protocol-out predictions inside the opposite report. Shrink each cell mean with ten pseudo-menus at the whole calibration mean. The target outcomes play no role in these weights.

Quantize weights to 1e−6. Use 32 paired random tie breaks, with an independent integer priority per menu, as a strictly secondary objective for the optimizers. Report the mean across tie breaks. Use 512 random shuffles for the random traversal. Seed 20261214. The optimal panel can change when the budget changes. Each optimum applies only to its specified criterion and budget. Repeat measurements are not simulated. Do not equate a randomization range with sampling uncertainty.

For each connected component of menus sharing products enumerate unions of whole menus, evaluate all automatically completed menus and combine components with an exact multiple-choice knapsack. Independently check maximum objective values using another recurrence over attainable costs. Audit each selected panel by rebuilding the union of its completed menus and checking the cost and closure.
