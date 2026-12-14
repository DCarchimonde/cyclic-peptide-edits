# Choosing among three or more isomers in three other property archives

**A fixed pair and a flexible budget gave different answers.** The two-read rule beat its starting predictor but lost to complete groups for melting point. A subsequent exploratory analysis letting each group receive a different number of measurements gave the lowest mean regret in each of three property tasks. All comparisons use retrospective public records. They target transfer of the decision procedure with new property-specific predictors. They provide no new peptide labels, independent laboratory replication or invoice data.

## Data and replay

Run inside this directory with Python 3.12.16, the pinned packages from the parent B_PAMPA requirements and openpyxl 3.1.5. Use a disposable environment. The input files remain with their respective publishers. A separate frozen list provides row indices and derived predictions. Each file is checked against its recorded SHA-256. Data source terms continue to apply.

~~~sh
python -m pip install -r ../../requirements-reference.txt openpyxl==3.1.5
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -B verify.py --download
~~~

The last command checks three acquisition plans after blanking all selected outcome fields in a fresh copy, reruns all results, audits connectivity, checks budget optimization against brute force on small examples, independently scores 16 summary losses and compares nine tables or JSON files. On Windows set the three thread environment variables to 1 before starting Python. Hash-sensitive inputs require LF line endings. If a publisher changes the supplied bytes restore the pinned files below under cache/. The primary selection files are checked against LOCK.json. Small differences in numerical libraries can prevent bytewise reproduction. The frozen read schedules allow separate scoring without fitting. For staged reproduction use the following commands.

~~~sh
python -B plan.py --download
python -B score.py --plans frozen --out cache/replayed
python -B pooled.py --plans frozen --out cache/replayed
python -B audit_transfer.py --plans frozen --out cache/replayed --download
~~~

| Local file in cache | Source | Purpose |
|---|---|---|
| brad1503990.xlsx | [Bradley v2](https://doi.org/10.6084/m9.figshare.1031637.v2), [file 1503990](https://ndownloader.figshare.com/files/1503990) | Melting point in °C, higher preferred for this test |
| esol | [Delaney](https://doi.org/10.1021/ci034243x), [DeepChem pinned file](https://raw.githubusercontent.com/deepchem/deepchem/455d07f3e17e880a4d980b5b0365e4a02b417e14/datasets/delaney-processed.csv) | Higher measured log molar solubility, tabulated ESOL estimates unused |
| lipo | [AstraZeneca](https://doi.org/10.6019/CHEMBL3301361), [MoleculeNet](https://doi.org/10.1039/C7SC02664A), [4,200-row file](https://deepchemdata.s3.us-west-1.amazonaws.com/datasets/Lipophilicity.csv) | Lower experimental log D |
| database.txt | [FreeSolv v0.52](https://raw.githubusercontent.com/MobleyLab/FreeSolv/9d8a8097d587a6c084befbb2abde6dd2a0f31ba3/database.txt) | Structure overlap only |
| jm1c02090_si_001.csv | [Rzepiela et al.](https://doi.org/10.1021/acs.jmedchem.1c02090.s001), [original file](https://api.figshare.com/v2/file/download/36375526) | Structure overlap only |

The local file ../../data/processed/pampa.csv is needed for the final overlap check. Test assignment is within endpoint. We grouped by exact formula and fitted 128-tree ExtraTrees only on singleton formulas. Ranking and Gaussian acquisition scores use no target labels. Test groups shared nonempty Murcko scaffolds with these training rows in 230/279, 56/77 and 92/119 cases. Among 2,107 target product entries across three properties there were 1,938 unique non-isomeric SMILES. Bradley and ESOL shared 168, Bradley and log D shared one, ESOL and log D shared none. Zero test products matched any of the 6,941 CycPeptMPDB PAMPA rows or 3,600 Rzepiela rows on this key. Respectively 247, 179 and one matched FreeSolv structures. No FreeSolv outcomes entered the tests. No common test formula or product occurred in the corresponding training set.

## Interpretation

[Initial protocol](PROTOCOL.md) and [plan hashes](LOCK.json) document the initial internal ordering. The planning step read 5,285, 568 and 2,822 eligible training responses only. It also received target structures. Rebuilding the same plans after deleting all target responses gave identical plans. This does not establish third-party masking of already public archives. The selected objectives are benchmarks, not general medicinal chemistry prescriptions. Each formula group receives equal weight. Regret is the maximum observed utility minus selected utility. Counting any recorded maximum as a hit may give different rankings.

| Evaluation | No read | Top two | Fixed pair | Score-weighted complete | Simulated complete | Flexible | Flexible ignoring partial |
|---|---:|---:|---:|---:|---:|---:|---:|
| Alfa Aesar → PHYSPROP | 27.428 | 14.720 | 14.713 | 9.790 | 10.264 | 7.046 | 20.405 |
| PHYSPROP → Alfa Aesar | 27.380 | 14.799 | 14.495 | 10.620 | 11.251 | 7.394 | 20.652 |
| Solubility | 0.25266 | 0.09638 | 0.08436 | 0.12052 | 0.09143 | 0.05519 | 0.21544 |
| Log D | 0.32092 | 0.12580 | 0.09034 | 0.15739 | 0.15294 | 0.08613 | 0.25429 |

The first four columns are the initial analysis. Complete groups there maximize summed best-pair values. All nonzero allocations spend exactly 558, 154 and 238 reads of 1,343, 354 and 410 products respectively. The fixed pair selects the predicted leader and a partner with the largest expected positive difference, with a Gaussian error model scaled by out-of-fold training RMSE. Lower mean regret for the fixed pair over simply measuring the two highest predictions was uncertain on all three tasks. In the forward Bradley comparison 112 recommendations changed, 111 improved and one worsened. Requiring a strict lead of more than 5 °C gave 98 improvements, no deterioration and regret 14.841. Raising the cutoff to 25 °C left 52 improvements and regret 17.567. No gate was optimized. The other two properties reuse the same recorded response to choose and evaluate the molecule. Positive gains over ignoring incomplete groups then have a guaranteed sign.

[Exploratory comparison](EXPLORATORY.md) supplied the last three columns after review of the main experiment. The flexible plan can leave groups untouched, measure every member, or choose a subset. The simulated complete benchmark restricts that same objective to empty and complete groups. These two optimizations use identical draws and scores for common candidates, unlike the initial score-weighted complete comparator. The last column retains exactly the flexible purchases but ignores results of incompletely measured groups. For Bradley the 60 completed groups use 180 of 558 reads. Another 144 partial groups use the remaining 378. Flexible allocation changed 129 selections for the better and none for the worse when evaluated on PHYSPROP. In the reverse direction 128 improved and four worsened. Solution quality refers to the provided discrete choices and simulated utilities. No test of optimality over all possible subsets is implied.

## Fragility checks

A and P designate two provenance tags in the same compilation. The 266 exact agreements out of 1,343 paired products could include copied or rounded reports. The median absolute discrepancy was 1 °C and the maximum 101 °C. Excluding every group with any exact agreement left 114 groups, shrinking the forward flexible vs simulated complete gap from −3.219 to −0.376 °C. Those retained groups used 217 and 245 reads, so the deletion is a sensitivity analysis with the original decisions. Separate deletion of the largest 199-group scaffold component left 80 groups at 4.696 vs 7.516 °C and 107 vs 110 reads. Neither deletion involved reoptimization.

The [paired bootstrap table](results/pooled_paired.csv) uses 10,000 draws of groups or of linked groups sharing typed Murcko scaffolds. For the latter, groups in each selected component keep their multiplicity and the denominator is the resampled group count. A single component linking 199 of 279 Bradley groups dominates that check. Solubility has a group-based interval crossing zero for flexible minus simulated complete despite a component-based interval narrowly below zero. Solubility hit fraction was lower for flexible allocation. Neither the post hoc comparisons nor their intervals are confirmatory. No adjustment was made for multiple comparisons. Distinct tags need not indicate distinct experiments.

## Output map

- [Initial metrics](results/summary.csv), [paired differences](results/paired.csv) and [changes](results/changes.csv) include both directions, within-tag scoring and stress tests. Row indices in the plan are zero-based after the header. For random policies switch and outcome counts are expectations.
- [Flexible metrics](results/pooled.csv) and [choices](results/pooled_plans.csv) contain four scrambled numerical draws per study. Seed index 0 is the reported calculation. Selected indices are relative to the prediction-sorted list in the corresponding frozen file. Each seed uses the same model and observations.
- [Identity and replay checks](results/audit.json), [scaffold and discrepancy diagnostics](results/checks.json) and [deletion checks](results/exact_matches.csv) document overlap, weights and sensitivity under fixed lists.
