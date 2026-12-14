# Transfer of the protected direct decision to equal-formula alternatives

This retrospective specification fixes the analysis before evaluating outcomes in this extension. Earlier work screened the underlying public assay files. Metadata, identities, structural eligibility and the previous archive's endpoint availability flags were available when designing this test. The current analysis is a broader structural decision task. Its inclusion rule does not require a particular single-site edit.

## Population

Use six separately identified sources. The first three use the CycPeptMPDB PAMPA mirror and the last three the SWE macrocycle release. Treat each publication or patent as one team after author checks. Both subsets and omission of Cooper are specified in advance. Report the omission even if Cooper's archive scale is interpretable.

| Source | Identifier | Field |
|---|---|---|
| García-Pindado 2018 | 10.1002/bip.23112 | PAMPA |
| Wang 2021 | 10.1021/acs.jmedchem.1c00775 | PAMPA |
| Lee 2022 | 10.1016/j.bmc.2022.116862 | PAMPA |
| Hekking 2024 | 10.1021/acs.jmedchem.3c02206 | Peff |
| Luesch 2025 | WO2025085756A1 | Papp |
| Cooper 2026 | 10.1021/jacs.6c01490 | Peff |

Require one connected stereospecified macrocyclic molecule with a ring of at least nine atoms and at least three ring amide bonds. Use the existing point availability flags for CycPeptMPDB, including exclusions for detection limits, clipped extremes and nonpositive transmission. For SWE require a numeric raw entry free of censor symbols and a single endpoint within a source. Use higher log₁₀ permeability in cm/s as the utility. Check the archive log fields against raw scale identities after freezing. If a scale or direction cannot be verified, flag the affected source and report its omission. Exclude clipped or nonpositive records, with any invalidated menu documented.

Block all 18 source keys in results/multicentre/author_clusters.tsv, including Golosov. Remove author overlaps using normalized surname and first initial or patent inventor and assignee checks. Reject connectivity matches to the previous graphs, corresponding single demethylations or fully demethylated backbones, ignoring stereochemistry. Reject repeated canonical molecule records. Group the remaining options by exact molecular formula within source. Retain sizes 2 to 12 inclusive. The frozen local structure table contains 40 options in 16 groups from six sources. Its SHA-256 is 3f2ba2f9fac600a8e1507e9a419dd4ccd9dde70c6f1834f3b839b3ac6543cb95. It has only source, group, record ID and structure. Public manifests omit structures and outcomes.

## Plans

The primary prior uses a chiral radius-two 2,048-bit Morgan Tanimoto kernel trained on the existing 2,336 Townsend and Kelly options. Center the feature kernel on both sides and the training utility within each decision menu. Fit ridge 0.125 in the centered space. No held-out outcome enters the kernel or fit. Report uniform probabilities separately. Resolve prior maxima within 1e-7 by equal probabilities. Use covariance 0.75 times the product kernel plus 0.25 times the identity, fixed working scale 0.4 in log₁₀ units, and error radii 0, 0.01 and 0.05. Radius zero is primary, treating archived point readings as exact. Other radii are hypothetical deterministic error allowances.

Use the original direct_guarantee allocation, protected update and two allocation controls, exposure and whole-menu completion. All policies use one cost unit per distinct target read. The primary comparison is protected design versus its own unmeasured prior. Report comparisons with both controls at matching available budgets. Resolve acquisition ties as in budget_joint, minimizing spend then taking the smallest ordered index tuple. Repeat after reversing the complete structure table to check order sensitivity. Precompute all schedules and priors before releasing numerical outcomes.

## Readout

Give each source equal weight and its menus equal shares. The primary budget is ceil(25% of eligible options) within each source, with a two-read minimum. Also report pooled allocation at exactly 10 of 40 available reads with no minimum for a source, and both complete curves from zero to the available candidate count. These are different cost regimes. A floored budget may cover a two-option source in full. Report the actual number purchased. Report both archive strata and the omission of Cooper. Between-source differences may include protocol changes. Pool only within-menu regret, never absolute permeability levels.

For each menu report expected regret relative to its best recorded option and the probability of selecting a recorded maximum, with 1e-7 tie tolerance. Also compute the gain certificate and verify the protected decision against its unmeasured prior on every replay. The policy can access only the purchased readings. Unpurchased scores are reserved for assessment. The development prior, kernel and scale are fixed. Additional sensitivity checks after scoring are identified separately.
