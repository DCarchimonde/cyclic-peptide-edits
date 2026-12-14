# Uniform protection for direct purchases

This analysis was added after the published outcome tables were available to the project. The design law depends only on menu membership, the prior and the named benchmark plans for the finite-family comparison. The all-plan law uses only group sizes and budget. The numerical examples are retrospective. Mathematical guarantees apply to the improvement certified by the assumed intervals, with expectations taken over private randomization before purchase. The derivations and counterexamples are in [the six-page supplement](../../../manuscript/protection.pdf) and [its source](../../../manuscript/protection.tex).

## Two different comparisons

* **Three named comparators.** In the archived 40-product task, with ten pooled readings, the best possible static fraction of the certified gain of the three listed plans is 9/11. If each purchased menu must contribute at least two items and every draw must spend exactly ten, that fraction falls to 5/7. Under an upper cap, omitting the singleton filler retains 9/11 at a mean of 102/11 reads. These values hold for the two archived prior patterns and three widths examined. The seven-panel lower bound uses only pair inclusion and is independent of the prior when the same active union is used. Sharpness for the archived designs is certified by explicitly weighted upper witnesses.
* **All affordable purchases.** For the menu-wise criterion, every menu separately affordable, and positive additive costs on distinct products, no policy can protect more than the fraction of total cost covered by the budget. The upper bound also applies to adaptive purchases. At equality a static law must include entire connected components, each with that marginal probability. This condition is sufficient. For disjoint menus the bound applies to the uniform weighted aggregate comparison as well. For overlapping menus we assert only the menu-wise criterion. Achievability can fail with indivisible costs.

On the 40-product task the unrestricted comparative guarantee is 1/4. For the separate 239-group, 693-product study the primary ratio is 173/693. These are guaranteed fractions of improvement, not probabilities of selecting a winner. With exact readings the expected regret under the all-plan balanced law is exactly the remaining budget fraction times prior regret. Its historical-forecast regret was 0.347621 in the 693-product test. The fixed integrated plan reached 0.282430. A guarantee against extreme possible scores and a favorable outcome on the historical table answer different questions.

## Reproduce

Use the project environment, including NumPy, SciPy and pandas, with assertions enabled. Start in B_PAMPA. The input formula table is reconstructed by the original formula replay. Use the [ACS supplementary CSV](https://doi.org/10.1021/acs.jmedchem.1c02090.s001) in its original source order with its byte stream unchanged. For the commands below place that file in runs/inputs. No raw measurements are embedded in these results.

~~~sh
python scripts/replay_formula.py --out runs/formula_check
python scripts/verify_protection.py --out runs/protection
python scripts/formula_protection.py --archive results/value/formula --outcomes runs/formula_check/formula/work/outcomes.csv --out runs/protection
python scripts/check_protection.py --archive results/value/formula --formula runs/formula_check/formula/work/outcomes.csv --out runs/protection
python scripts/balanced_panels.py --archive results --formula runs/formula_check/formula/work/outcomes.csv --macro runs/inputs/jm1c02090_si_001.csv --out runs/protection
~~~

The last command reads the archived formula manifest and the frozen macrocycle prior table. The latter already includes the separate predictor trained with 506 additional same-source labels. The two priors are evaluated separately. Each schedule calculation runs before the outcome file is read by that script. This ordering does not turn a post hoc evaluation into a blind trial.

To rebuild the paper supplement, run pdflatex twice on protection.tex in a copy of manuscript. The integrated plan and baseline rows on page six come from the original formula quarter table and the macrocycle scored table. Other rows come from this directory. Menus are equally weighted in the new macrocycle archive. In the 40-product study each source has the same weight and splits its weight equally among its menus.

## Output guide

| Files | Purpose |
| --- | --- |
| protection_cases.csv, protection_checks.json | Compare threshold partitions with independent network LPs on 216 synthetic cases. Includes exact, mixed and positive widths, 864 deterministic checks and 729 states of an adaptive counterexample. |
| formula_protection.csv, formula_laws.csv | Three named comparators. The field family=support constrains the lottery to their three plans, padding one. The field family=all allows all ten-item panels as actions while retaining the same three comparators. Manifest rows are zero based. |
| no_singleton_scores.csv, no_singleton_laws.csv | Matched exact spend excluding singleton purchases. The enumeration checks rational upper witnesses against all relevant subsets of the eleven active items. The remaining triple is selected by manifest order. |
| balanced_laws.csv | Exact probabilities of integer counts by menu size. n2 is the number of complete binary menus to select and so forth. Conditional on these counts sample uniformly within each size class without replacement, independently across classes. |
| balanced_scores.csv, balanced_checks.json | Seven rational designs and 54 retrospective score summaries, including 30 small LP tests and 168 sample draws. regret_design_sd is variability over the purchase draw with the outcome table fixed. |

The score mean uses exact first-order inclusion probabilities, evaluated numerically. Conditional on selecting a menus from a size class of n, the variance of the sum of their weighted improvements is a(n-a)/(n-1) times the population variance of the n weighted improvements for n greater than one. Singleton classes have zero conditional variance. The reported variance averages conditional second moments over all count vectors and subtracts the squared mean. These standard deviations describe allocation variability. They are not confidence intervals for a new source.

## Scope of the earlier theory

The earlier shared-reference minimax proof concerns a different information model. The observation bank in that proof consists of signed comparisons with a known norm bound and an adversary choosing its state before the reference draw. Re-running the archived SVD verification reproduced all twelve certificates with maximum absolute discrepancy 5.996e-15 when rounded upward. This does not provide the norm bound for a new experiment. The pointwise interval argument in the earlier direct measurement paper also requires simultaneous coverage. Its planning bound makes an expectation statement conditional on the forecast law. The present comparison quantifies what can be guaranteed when that law is unspecified.

The [robust combinatorial optimization literature](https://doi.org/10.1007/s00453-023-01175-3) and [balanced sampling literature](https://doi.org/10.1093/biomet/91.4.893) contain related general tools. No priority claim is made for these tools.
