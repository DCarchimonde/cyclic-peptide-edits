# Replaying a permutation panel of cyclic heptapeptides

The [source article](https://doi.org/10.1002/cbic.70329) and [supporting PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC13173399.1/CBIC-27-e70329-s001.pdf) come from Taechalertpaisarn et al. The article has a shared author with the development libraries. The [original audit](../../../audits/discovery/source_review.tsv) reviewed this source for changes of N-methylation site. That exclusion stands. This new analysis of permutations uses Scheme S4 for residue definitions and the 41 active compounds in Table S2 on S42–S43. It evaluates one publication with six nonbinary composition groups. Each contains at least three distinct permutations of exactly the same named residues. This excludes substitutions that merely preserve elemental formula.

## Order of operations

1. PROTOCOL.md and plan.py specify the first plan. Only the structure columns (horizontal coordinate below 455 points) enter the planner. The frozen radius-two plan is lock.json. Reading this public table for an earlier literature screen and seeing two example outcomes in separate two-product groups precludes calling this a blind trial.
2. Radius two gives identical fingerprints within all six groups. ORDER.md and order.py extend the radius to four and six using the same fit. All 20 test positions are distinguished within groups by both alternatives. plans/seal.json indexes the three saved schedules and their hashes. All schedules precede numerical scoring of the six groups in this analysis. Local hashes verify plan identity, without independent time certification.
3. Opening the log column revealed 15 available values. morti08, morti02, morti14 and morti05 have N/A in both permeability fields. morti11 has 0 in the linear column and N/A on the log scale. Only the three complete triples contribute to reported regret. The six-group gain endpoint was added after identification of these missing fields. No numerical values were substituted. We charge attempts including missing readings, only move measured mass among reported purchased entries and calculate change in value on this support. At no point do these missing entries establish why a result is absent.
4. ties.py is a separate post-score test of exact count-vector ambiguity. It averages uniformly over possible deterministic first choices and all companion sets of the specified size conditional on that leader. This differs from retaining uniform mass on all products and changing the measured fraction only. The latter is the mass sensitivity in results/means.csv under the original frozen purchases. The permute rows also average subsets under this mass update. All numerical inferences are retrospective.
5. overlap.py compares whole products by connectivity and adds historical single and fully stripped N-methyl signatures. All tested products lack backbone N-methylation. The historical source tables overlap and their counts cannot be summed as evidence of independent monitoring. The same script checks surname and first initial hashes against the 25 historical author lists. These checks establish no laboratory separation.

## Replay

Run `python -B synthesis/advance/peptide/verify.py` from B_PAMPA for a standard-library offline check. It verifies the frozen plan hashes, checks optimality by enumeration over archived option values, recalculates the primary outcomes from 15 printed measurements and checks the tie ranges. Reading the original PDF and refitting the models require the full run below.

Use the parent numerical environment and start in B_PAMPA. The scripts verify publisher file hashes and retrieve missing inputs as needed. The main supporting PDF download is about 117 MB. The overlap audit reuses prior project caches if present. Alternative input URLs must return the exact archived bytes. Byte checks use LF line endings.

~~~sh
set -eu
d=synthesis/advance/peptide
mkdir -p runs
work=$(mktemp -d "$PWD/runs/peptide.XXXXXXXX")
pdf="$work/mort.pdf"
python -B "$d/plan.py" --pdf "$pdf" --out "$work/lock.json"
cmp "$work/lock.json" "$d/lock.json"
python -B "$d/order.py" --pdf "$pdf" --out "$work/plans"
diff -r "$work/plans" "$d/plans"
python -B "$d/score.py" --pdf "$pdf" --out "$work/results"
python -B "$d/ties.py" --pdf "$pdf" --out "$work/results/ties.json"
diff -r "$work/results" "$d/results"
python -B "$d/overlap.py" --cache "$work" --out "$work/overlap.json"
cmp "$work/overlap.json" "$d/overlap.json"
~~~

## Results and limitations

- group.csv reports each fixed rule and group. Attempts count all scheduled entries. Reported counts available readings. Extra records the gain for purchases with fewer scheduled products than the full group. Floor is the minimum gain when holding choices and perturbing each reported evaluation by its printed spread. It is a scenario with no assigned error probability.
- intervals.csv and contrasts.csv reuse the same perturbed evaluation across the two policies. Positive gain means an advantage for the first policy in the pair.
- means.csv shows mean observed gain for all six groups and absolute regret in only the three complete groups. Different starting forecasts have different headroom. A larger gain does not by itself imply a better final selection across radii.
- ties.json verifies all 141 exact-spend count vectors without isolated openings. The separate uniform guarantee checks all 4,855 count vectors within the cap, including those with isolated purchases.
- The two law calculations hold for fixed plans and the stated working models. A prospective trial, separate replicate measurements of these candidates and actual spending remain unobserved.
