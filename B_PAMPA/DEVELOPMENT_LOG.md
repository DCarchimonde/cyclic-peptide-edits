# Reference allocation development log

The manuscript builds on the paired PAMPA archive in commit [5b571c6](https://github.com/DCarchimonde/cyclic-peptide-edits/tree/5b571c6f9bfda3afd8c21ebdb99a7f351e5e2c00/B_PAMPA). The experiments below keep the historical data fixed. Stage numbers identify work streams. Several streams ran in parallel.

## How the final rule emerged

1. [B113](results/prediction_design/plan.json) held the original quantitative readout and both D-optimal orders fixed. Weighting volume by agreement with out-of-series forecasters failed all four primary comparisons. The first control replay expected an unarchived secondary curve. The final run checks the 168 available entries, including the primary curves in full. The corrected benchmark is shared across studies.
2. [B114a–c](RELIABILITY_DESIGN.md) used the other historical study to estimate sign stability, contrast magnitude or predictive moments. None of their primary methods met all four criteria. [B115](GEOMETRIC_DESIGN.md) evaluated transfer in two geometries. Volume plus projected agreement reduced regret in Townsend. That component alone failed to improve Kelly against exchange.
3. We inspected development outcomes of individual reference pairs to generate the hypothesis for [B117](results/matched_context/plan.json). Some useful pairs had modest fingerprint distance and large differences in NH surroundings. The NH-only diagnostic favoured Kelly and harmed Townsend. This diagnostic counted a six-unit ring's opposite neighbour twice. B114e and the later controlled ablation count that neighbour once.
4. [B118](results/repeated_context/comparisons.csv) tested a hard switch. The implemented pattern is a zero-sum, squared-norm-six change in all three count coordinates, up to permutation and sign the vector (2,−1,−1). The phrase “largest squared norm” in the original plan is restricted to the three nonzero coordinates case. Across all zero-sum vectors in the box [−2,2]³ the value can reach eight. On these layouts the switch reproduced the signed spectral orders for Townsend and the earlier NH-only orders for Kelly. Changing priority among ties left just 71 of 128 Kelly comparisons passing against exchange in [B119](results/allocation_ties/comparisons.csv).
5. [B116](ADAPTIVE_DESIGN.md) ran seven batches with 90 settings. Its final phase tried reordering the same eight pairs after seeing purchased differences. None of the twelve comparisons of these reorderings against B118 separated clearly from zero.
6. B114d combined spectral and NH scores with a weight from target geometry and opposite-study labels. B114e removed the dependence on historical labels by measuring retention of the leading ring-context direction in the NH subspace. Both methods met the four original criteria. B114e was selected for its structural inputs, continuous weight and stability under changes to ties. [The independent implementation](PANEL_ALLOCATION.md) is the entry point for other numerical data. This selection was made after using both studies for development.

## External scoring and further checks

- [B120](results/transfer_freeze/protocol.json) locked the two order banks and every external choice probability for B114e, greedy D-opt and exchange D-opt. The B65 procedure had previously identified the six L'Exact menus from structures alone. The study and candidate graphs were known when locking the predictions. The public archive contains both structure and response columns. The freeze projected only structural and bibliographic fields. The registry was committed before the measurement comparison. It is a retrospective test.
- [B121](PROTOCOL_GENERALIZATION.md) changed the query partition to leave one sublibrary out at a time. [The structural deletion analysis](STRUCTURE_STRATA.md) separately removed whole families from queries only and from both queries and reference pools.
- [B122](results/locked_transfer/status.json) scored all locked decisions, including negative comparisons. The table and the dissertation figures disagree on two ML means. Substituting the figure values leaves the result unchanged in direction. The definition of “backbone” and its alternative are recorded in the [reconciliation](results/source_match/lexact_audit.md).
- [B123](manuscript/theory.md) derives a worst-case reference limit after the external failure. [The calculation](results/reference_radius/joint.csv) uses structure and weights alone. The theorem concerns a fixed linear feature model and noiseless observations. Its joint result aggregates all six choices with a common parameter.
- [B124](results/weight_ablation/plan.json) fixes corrected NH features in all arms and varies only the weight in the two development data sets. This test did not change the final method, archived external probabilities or external score.

The candidate search used several related historical results. Intervals condition on the chosen order and its observed layouts. They measure variability over reweighted query groups. The [paper replay](results/paper_replay.json) checked 40 result tables and locks in ten output groups, with line endings normalized.

## Detailed replays

Run in B_PAMPA as described in the [study guide](REFERENCE_STUDY.md). For the exploratory settings below, choose output paths that do not already contain results.

~~~sh
python scripts/prediction_design.py --out runs/b113
python scripts/matched_context.py --out runs/b117
python scripts/repeated_context.py --out runs/b118
python scripts/allocation_ties.py --out runs/b119
python scripts/adaptive_design.py --out runs/b116
python runs/reliability_verify.py
python runs/reliability_geometry_audit.py
python runs/geometric/verify.py
~~~

[The B114 phase list](RELIABILITY_DESIGN.md) provides all five commands. For the six stages of B115 run the following Python from the same directory.

~~~python
import subprocess
import sys

for stage in ["projection", "spectral", "residual", "anchor", "shrink", "preserve"]:
    subprocess.run([sys.executable, "scripts/geometric_design.py", "--stage", stage,
                    "--out", "runs/b115_" + stage], check=True)
~~~

The archive preserves the manuscript's core replays, alternative schedules as hashes, aggregate results and code. Source discovery is separate. The optional public checks use third-party URLs whose content and availability can change. The original protocol configuration for Bhardwaj includes a misdirected article link. See [the corrected source and patent overlap](results/public_source_recheck/patent_overlap.md).
