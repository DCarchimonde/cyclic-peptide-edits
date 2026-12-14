# Independent properties, matched measurement lists

This is an internal retrospective protocol. Structures, source tags, field names, hash values and structural counts were inspected before writing this file. No target property values or decision metrics were inspected. The archived records are public, so this sequence is neither external blinding nor prospective registration. Generate and hash the selection file before loading target outcomes for scoring.

## Scope and units

1. Maximize the recorded melting point (degrees Celsius) of candidates carrying both Alfa Aesar and PHYSPROP provenance tags in the [Bradley archive v2](https://doi.org/10.6084/m9.figshare.1031637.v2), file 1503990. This direction is a mathematical test of ranking. Prefer a higher melting point only for this benchmark. The principal test reads Alfa Aesar, evaluating the recommendation on PHYSPROP. Also reverse the roles and evaluate the same-source controls. These are provenance labels in one compilation. Reports can be copied or otherwise dependent. Do not call different tags independent measurements.
2. Maximize measured log molar solubility on [Delaney](https://doi.org/10.1021/ci034243x), using the DeepChem file and excluding the tabulated ESOL estimates.
3. Minimize experimental log D in the [AstraZeneca deposit](https://doi.org/10.6019/CHEMBL3301361), [MoleculeNet](https://doi.org/10.1039/C7SC02664A) 4200-row Lipophilicity file. No universal preference for this direction is implied.

Do not pool numerical results across endpoints. For the latter two, evaluation uses the same reading as selection. Exact-read benefits over ignoring incomplete groups are then mechanical. They quantify size, not independent replication.

## Inventory and prior

Remove entries marked donotuse in Bradley. Require one connected RDKit-readable structure, neutral net charge and at least one carbon. Key by canonical SMILES without stereo. Require exactly one row per such key for the two single-source archives. In Bradley require exactly one row under each of the two specified tags with identical isomeric SMILES and reject any stereo conflicts within that key, using all remaining rows to check conflicts. Ignore any other tags at evaluation. Form mutually exclusive menus by exact RDKit formula, with at least three eligible distinct products per menu. Use all such groups, including large groups. Discard pairs. Train a separate predictor on each source collection's singletons only. For Bradley these must be the only row for the entire formula across the whole cleaned inventory. For the other two use singleton formulas after deduplication. Neither fit nor calibrate on target groups. All models use existing training labels at no additional charge. Measurements in this exercise count distinct acquired test products, ignoring initial data generation and assay set-up.

Fit 128 ExtraTrees regressors using RDKit molecular descriptors (size, polarity, atom counts, rings, flexibility and lipophilicity), seed 741, minimum leaf 2, all features at each split. Set working error scale to RMS out-of-fold error using 5-fold shuffled singleton CV, seed 741. Use the prediction maximum as initial choice (tie by ascending SHA256 of canonical key). Use that same prior for both Bradley directions. The transfer concerns the decision rule with per-property training, not transfer of model weights from PAMPA.

## Selection and controls

For each endpoint with M groups allocate 2M reads across groups (two per group for the pair rules). The main schedule reads the predicted leader and the partner maximizing the expected positive difference under the existing working Gaussian model. Standard deviation of difference equals the CV scale times sqrt(2*(1 - 0.75*Tanimoto)), using 2048-bit Morgan radius-2 fingerprints. This is the two-member case of the positive-part allocation score. Evaluate the identical schedules restricting updates to fully measured groups (none for the pair rules), then permitting a transfer to a measured winner (primary). Additional controls follow.

- No read, uniform random choice, two highest predictions, leader with most dissimilar partner and leader with uniform random partner (exact mean).
- Two whole-group comparators use a knapsack, choosing complete groups up to 2M reads. One maximizes the sum of each group's best pair acquisition score (a lower bound under the working model). One maximizes the count of completed groups, then the same score. Use an exact spend when feasible, otherwise the largest feasible spend. Unmeasured groups keep their initial choice.
- In Bradley compare using raw measurements to requiring a lead of more than 5, 10 or 25 degrees for the paired strategies. These exploratory gates have no coverage probabilities. Use no threshold in the main test. Keep original recommendation on measured ties. For tied measured maxima in a full group choose highest prior among the tied members.

## Evaluation and uncertainty

Primary outcome is equally weighted mean best-minus-recommended utility on the scoring source. Report agreement with any best candidate, switches, actual improvements and deteriorations. Contrast the main pair plan with all controls within each endpoint. For Bradley also contrast each gate with no gating and no reads. Use 10,000 paired group bootstrap draws, seed 741, with fixed plans, and a structural sensitivity resampling connected components that link menus sharing nonempty typed Murcko scaffolds. Empty scaffolds are not linked. Report counts and largest component. Intervals are descriptive empirical percentiles with no adjustment for multiple comparisons or source collection effects. Inspect single-group influence. Uncertainty does not cover refitting the prior, reoptimizing budgets or replacement studies.
