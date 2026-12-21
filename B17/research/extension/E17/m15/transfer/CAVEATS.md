# Manual direction review after freezing the inclusive roster

The keyword match was inclusive. After freezing the 121-group roster, manual review of all 110 assay descriptions found three retained groups with metadata concerns. They remain in final_roster.csv to preserve the actual screening rule. The strict subset for assessing conventional A-to-B Papp excludes these three groups by original ID and recomputes the measurement plan under its own budget.

- Group 26, assay CHEMBL3404760, [publication](https://doi.org/10.1016/j.bmc.2015.03.011). The description offers both transport directions as alternatives. No per-record property or annotation in the ChEMBL activity records resolves the direction. The four records must be treated as direction-ambiguous.
- Groups 75 and 76, assay CHEMBL5122781, [publication](https://doi.org/10.1016/j.bmc.2022.116729). The description states apical-to-basolateral transport but uses the term intrinsic permeability for seven entries typed Papp in both reported and standardized fields. These are not assured to be conventional apparent permeability measurements.
- No further direct conflict in direction or endpoint naming was identified in the other descriptions. The remaining assays vary in protocols. For example, one explicitly mentions an ABBA assay and specifies apical-to-basal transport, and one reports a 4 mM concentration. Their procedures should not be described as interchangeable.

The inclusive roster has 121 groups, 484 distinct molecules and 108 publications. The strict roster has 118 groups, 473 molecules and 106 publications. The respective budgets are 242 and 236. All 108 retained assay metadata records were annotated Homo sapiens and Caco-2 with BAO_0000219. Both raw and normalized endpoint, relation and unit fields agree in all 484 rows. No score comparisons informed this metadata audit.

## Frozen identifiers and independent count check

| Original group ID | Assay | Document | Compounds | Concern |
|---|---|---|---:|---|
| 26 | CHEMBL3404760 | CHEMBL3400104 | 4 | Both transport directions mentioned |
| 75 | CHEMBL5122781 | CHEMBL5120828 | 3 | Intrinsic wording |
| 76 | CHEMBL5122781 | CHEMBL5120828 | 4 | Intrinsic wording |

After removing only these three group IDs the remaining 473 unique connectivity keys correspond to 473 distinct molecule IDs, 118 typed scaffolds, 118 groups, 106 assays, 106 unique document IDs and 106 unique publication DOIs in ChEMBL metadata. This is a metadata-driven sensitivity check added after the initial eligibility lock. Both panel results should be preserved. Do not pool them as independent experiments.
