# Removing the fitted prior from the allocation objective

This is a post hoc ablation. Set every predicted mean to zero so that every option in a menu receives the same starting probability. Apply the original integrated, analytic bound and independent planning objectives. Keep the covariance parameters, Sobol integration design, planning scale, optimizer, caps and point-read update fixed. No singleton or historical label is used to select these panels.

| Rule at 173 readings | Regret | Hit probability |
|---|---:|---:|
| Historical integrated | 0.282430 | 0.550209 |
| Zero-mean integrated | 0.306390 | 0.569395 |
| Zero-mean bound | 0.311071 | 0.579506 |
| Zero-mean independent | 0.322484 | 0.570441 |

Removing the fitted means and their induced selection probabilities raises the point estimate of mean regret by 0.023960 at 173 reads. The 95% descriptive intervals range from −0.042633 to 0.088087 for menu resampling and from −0.070132 to 0.093679 for typed scaffold component resampling. Hit probability moves in the opposite direction. This comparison changes both initial choices and purchases. It does not isolate the influence of either one alone.

At 69 reads, the zero-mean integrated result is lower than the historical result by 0.011167. Both converge to zero regret at full measurement. The menus at different budgets need not be nested, so a larger cap can yield a worse realized score. Zero means with independent covariance produce many theoretically equivalent choices under permutation. Numerical integration and ordering can distinguish those choices in the saved lists. The independent row illustrates one allocation under those conventions.

[Panel lists](zero_plans.csv) · [Paired comparisons](zero_scores.csv). A positive difference favours the reference. Resampling uses the [same 20,000 draws and typed components](../dependence/README.md) as the other structural checks.

~~~sh
python scripts/macro_zero.py --inputs runs/macro_inputs --out runs/zero
~~~

Run from B_PAMPA and substitute the directory created by `macro_inventory.py` for `runs/macro_inputs`.
