# Source corrections and robustness of the archived reference policies

## Methods

We cross-checked the six eligible positional variants and three parents reported by Ly et al. (J Med Chem 2024, [10.1021/acs.jmedchem.3c02162](https://doi.org/10.1021/acs.jmedchem.3c02162)). The article specifies 17 h and triplicate measurements. Supporting Table S3 on printed page S6 places the reported measurements in separate 16 h and 17 h blocks. We transcribed the displayed permeability coefficients, negative logarithms and mass balances. The two forms of individual permeability were consistent within 0.008 log units. We preserved the article, author CSV and raw-table summaries as separate records. The underlying plate identities and covariance between columns are unknown.

We removed the 14a and 18a comparisons from both reference and query pools because the reported durations differ within each pair. We then recomputed all acquisition orders using the archived selection rules, keeping author groups intact. A second analysis excluded the entire paper. All label-only substitutions used the unmodified decision orders. Regret is the difference in log10 permeability between the best recorded candidate and the policy choice. Results give equal weight to budgets of one through eight reference pairs, menus within backbones, backbones within sources, sources within teams and the eight teams. These checks followed inspection of the labels.

## Results

The published CSV and raw-table means differed for 18c and 18d. The log10 contrast favoring 18c was 0.52 in the CSV, 0.51 in the article and 0.59 in Table S3. Of the nine possible cross-column comparisons per menu, 6, 9 and 8 retained the recorded preference for 14d, 18c and 19c, respectively. These combinations share observations.

Removing the two mixed-duration comparisons retained 42 products in 21 menus on 15 stereospecific backbones. Mean regret was 0.07950 for the agreement order and 0.10263 for each D-optimal heuristic. The agreement order won in four groups, tied in one and lost in three. The development-trained NH predictor alone achieved 0.03720. Updating this predictor with agreement-selected references increased regret to 0.04445. Excluding all three Ly comparisons gave respective losses of 0.08567, 0.11199, 0.04241 and 0.05344.

In the 21-menu analysis, a joint perturbation of less than 0.0099931 log units per product reversed both D-optimal comparisons. The mixed-integer relaxation gave a numerical lower bound above 0.0099930, conditional on the archived tie convention and solver tolerances. The perturbation acts on the same product in all reference and query roles. It measures sensitivity to coordinated shifts. The source-specific analysis also found reversals when only Marelli or only Thorpe outcomes moved to the endpoints of their reported SD intervals. The exercise supplies adversarial examples without a probability model for laboratory errors.
