# A rounding check on the linear permeability scale

All 3,600 published log values lie close to a simple numerical grid. Let n be the nearest integer to ten raised to the power of log Peff plus eight. Across the full file n ranges from 1 to 3,022. The largest absolute difference between the printed log Peff and log₁₀(n) − 8 is 0.0000002831 or less. All 430 distinct test values map to distinct integer levels. Seven menus contain adjacent levels. These observations suggested a post hoc numerical stress test. They provide no verified error distribution, rounding protocol, or limit of quantification.

Suppose the underlying reported quantity was rounded to the nearest 10⁻⁸ cm/s. For each level n allow a latent log value in the closed interval from log₁₀(n − 0.5) − 8 to log₁₀(n + 0.5) − 8. This assumption allows a wider range at the low end. It excludes unmodelled censoring, assay variability and error in the training evidence. Keep the fits and purchased sets fixed. Compare two decision rules.

- **point** keeps the original ordering of the purchased readings. All 72 mean gains were checked against the archived point estimates.
- **linear_box** moves probability to the purchased leader only if its integer level exceeds the incumbent's level by at least two. Adjacent intervals touch, so they induce no switch.

In both cases the method's gain over the reference is the difference of their recommendation probabilities dotted with the latent log values and divided by 239. Assign the lower endpoint to positive coefficients and the upper endpoint to negative coefficients to attain the minimum. Reverse the assignments to attain the maximum. A shared value has a single coefficient even when both rules use the same measurement.

At the historical cap of 173, respecting the intervals changes 46 menus instead of 47. Gain over the prior at the printed values changes from 0.180842 to 0.180696. Under the interval rule it lies between 0.175036 and 0.188636 throughout this rounding box. Gains over coverage and exposure remain at least 0.067517 and 0.068152. The analytic bound still leads the integrated plan with the extra 506 observations, by 0.005678 to 0.005878. The corresponding difference relative to the margin rule can change sign. These conditional ranges address numerical precision in fixed menus, separately from dependence across menus or uncertainty about new experiments.

[Diagnostics](grid_checks.json) · [All comparisons](grid_gains.csv). A positive gain favours the row's method over its reference. The changed count always compares the method with its initial forecast. Run from B_PAMPA after regenerating the original score tables.

~~~sh
python scripts/macro_grid.py --out runs/grid
~~~
