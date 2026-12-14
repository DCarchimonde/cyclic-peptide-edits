# Transfer to a nonpeptide PAMPA study

## Scope and order of disclosure

This is a retrospective transfer test. Prior screens of SWE and NPMMP included records from this study, but no eligible site or formula panel from this source was scored in the earlier manuscript. We now use the [primary CSV](https://doi.org/10.1021/acs.jmedchem.1c02090.s001) for the first time in this analysis. At specification time the metadata, column names, valid numeric flags, structure counts, earlier project results and publication abstract were available. Target values have not been summarized or used to choose a policy. This protocol and then the schedule hashes are stored as Git objects before scoring. They become part of the public branch together with the report. This sequence is internal, with no third-party blinding.

[The study](https://doi.org/10.1021/acs.jmedchem.1c02090) reports log Peff in cm/s for 3,600 nonpeptidic synthetic macrocycles. Scores mean larger recorded log Peff within a formula group. The experiment retains the endpoint and changes the chemistry and choice set. Count it as **one** report. It is separate from the original single-site peptide task.

## Structural inventory

The archived [inventory](macro/inventory.json) fixes all row populations. Start from the 3,600 rows in original order. Exclude all occurrences of repeated connectivity keys, disconnected molecules, no ring of size at least nine, and any unspecified potential stereochemistry according to the existing parser. Block 7,939 historical structure keys including the six recent formula sources, and derived single-edit and stripped keys from the previous screen. Require 2–12 eligible products of identical molecular formula. There are 693 distinct products and 239 disjoint groups. Sort by hashed formula ID then source row. No labels may be used to discard or regroup observations. Review extreme value pileups, duplicate metadata and dispersion as diagnostics after scoring. Report the effect of omitting groups touching a global minimum or maximum after the primary analysis without interpreting the extremes as proven limits.

## Information sets

1. Primary transfer uses only the historical Townsend/Kelly forecast. Reuse the formula extension's chiral radius-two 2,048-bit Morgan Tanimoto kernel, within-group centered ridge fit (ridge 0.125), standard deviation 0.4 and within-group covariance multiplier 0.75 K + 0.25 I. No observations from the new source are used for fitting.
2. The secondary condition uses only a fit on the 506 singleton rows that could not form an eligible choice after structural screening. Fit kernel ridge to singleton log Peff around their overall mean with the same kernel and ridge. Use the same covariance and scale as in the first condition. These 506 scores are an extra resource outside the purchase cap. Never compare against a policy denied those scores as a test of the allocation rule. No test group supplies a training value.

All policies in one condition start with the same forecast, split equally across its maximizers to tolerance 1e-7. After purchase use the existing protected transfer rule with point readings and no access to unread values. Re-evaluate fixed decisions for half-widths 0.01, 0.05 and 0.10 by recomputing the protected update on identical panels. No empirical coverage level is assigned.

## Fixed comparisons

Use one unit per record. The primary budget is floor(0.25 × 693) = 173. Report 10, 50, 75 and 100 percent as well, rounding each cap down. No reads gives the common starting loss. A menu has no cross-menu products. Enumerate all candidate subsets within menus except singleton reads. Combine their utilities by an exact integer knapsack under each cap, rounding each menu utility to 10 decimal places before summation. Minimize cost at a tied optimum and keep a fixed, score-independent order at remaining ties.

- **Integrated**, the proposed extension. For purchased S, maximize expected protected gain, averaging the realized maximum inside the expectation. For two purchased options use the closed form for Gaussian differences. For larger S estimate the expectation with 4,096 scrambled Sobol Gaussian vectors and their negatives, sharing draws across subsets within a menu. Use seed 20261214 plus the zero-based menu number. Bound this estimate below by the analytic pairwise lower bound. This is an approximate integration of a working distribution. The dynamic program is exact for the resulting discrete objective.
- **Bound**, the manuscript's analytic maximum of expected gains for each purchased incumbent.
- **Independent**, the integrated rule with covariance multiplier I.
- **Coverage** and **exposure**, previously defined. Use the same ordering, cap and protected update.
- **Margin**, buy the two predicted leaders in the closest contests first, and spend any remaining budget on other options in increasing order of predicted deficit once all pairs have been bought.
- Include a uniform purchase reference with no singleton reads at the exact spend of the proposed method. Average over feasible subsets, independent of the outcomes. Report an all-read positive control.

No tuning on the test data. As tie diagnostics independently resample the purchase order of equal-sized complete groups and equally prior-weighted incumbent/challenger pairs. Run 256 permutations for simple controls at the primary cap. Record actual spend. A budget is an upper bound. When the cap is odd simple two-at-a-time methods can spend one less. Add a matched even-cap comparison at 172 to separate this from allocation quality.

## Endpoints

Primary outcome is equal-group mean regret. Report probability of selecting a measured maximum, mean gain from the unmeasured forecast, changed decisions and any violation of the conditional improvement identity. The primary comparison is integrated versus both simple protected controls at the primary budget with the historical prior. To support a stable advantage also require the result to persist against margin, independent and the original bound, in the extra-information condition and at the even cap. Display paired menu resampling intervals for fixed plans using 20,000 resamples (seed 20261214). These descriptive intervals condition on this one archive and the fitted schedules. They cannot quantify variation across independent laboratories. No secondary success overrides a failed primary comparison.

Record all purchase sets and structural priors before releasing the 693 test values to the evaluation script. Raw publisher files remain with the source. Public output contains row aliases, predicted scores, panel indices, aggregate summaries and verification hashes.
