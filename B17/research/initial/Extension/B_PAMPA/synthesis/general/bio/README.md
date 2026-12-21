# Replaying decisions on held-out molecular scaffolds

[Protocol](PROTOCOL.md) · [Study notes](bio.tex) · [Per-task results](out/summary.csv) · [Paired contrasts](out/contrasts.csv) · [Chemical overlap](overlap.json)

The exercise asks whether one should spread measurements across families of molecules or concentrate them in selected families. All molecules and outcomes come from existing data. The exercise does not propose compounds, identify clinical benefit, or measure the cost of an experiment. A model trained on singleton scaffolds and calibrated on two-member scaffolds faces groups with three to eight members. A fit is specific to its property and grouping. None of the labels from its test groups enters that fit or acquisition procedure.

## Data

The exact SHA-256 digests, row counts and eligibility counts are in [the manifest](frozen/manifest.json). These files are read directly without taking the default splits or applying the standard TDC loader. The counts in the downloaded files can therefore differ from a benchmark leaderboard. We use the numerical outcomes as reported even where equal values are frequent. The source archives do not supply standardized repeats for this comparison.

| Code | Input and reference | Ranking score |
|---|---|---|
| bace | [DeepChem BACE](https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/bace.csv), [Subramanian et al.](https://doi.org/10.1021/acs.jcim.6b00290) | Human BACE-1 pIC50 |
| caco | [TDC 4259569](https://dataverse.harvard.edu/api/access/datafile/4259569), [Wang et al.](https://doi.org/10.1021/acs.jcim.5b00642) | Stored Caco-2 value |
| ppbr | [TDC 6413140](https://dataverse.harvard.edu/api/access/datafile/6413140), [AstraZeneca](https://doi.org/10.6019/chembl3301361) | Negative plasma binding in percentage points. Homo sapiens only, 1,614 of 2,828 rows |
| micro | [TDC 4266186](https://dataverse.harvard.edu/api/access/datafile/4266186), same AstraZeneca release | Negative inverse hyperbolic sine of microsomal clearance |
| hep | [TDC 4266187](https://dataverse.harvard.edu/api/access/datafile/4266187), same AstraZeneca release | Negative inverse hyperbolic sine of hepatocyte clearance |

See [TDC ADME documentation](https://tdcommons.ai/single_pred_tasks/adme/) for provenance. Credit the original authors and observe their terms. The input files remain at the sources. Archived outputs use zero-based original row indices, anonymized structural tags, schedule indices and derived comparisons. The dataset order is not used to order predictions.

## Chronology and interpretation

Input metadata, complete numeric status and group sizes were inspected before the protocol was written. All ten schedules were frozen before evaluating decisions. No independent party concealed these public sources. A row in the primary comparison can enter the fit under formula grouping and vice versa. The separate runs do not transfer any fitted objects or use test metrics in plan selection. These two grouping rules provide a sensitivity analysis, not independent replications. The overlap audit considers earlier physical, positional and retention test inventories. It does not remove all known small molecules or cover every training compound.

In [summary.csv](out/summary.csv), two measures the top two predictions, pair maximizes simulated gain among all pairs containing the leader, whole restricts the Gaussian planner to complete groups or skips, and mix0 through mix4 increase the forest weight in quarter steps. The uniform pair averages all unordered pairs. The diverse pair averages a uniform starting item and all least-similar partners. Lower regret is better. The prior and uniform columns have zero extra cost. Other policies receive two measurements per group on average. Costs and units are specific to an endpoint. In [contrasts.csv](out/contrasts.csv), all differences subtract the indicated comparator from mix0. The ranges hold models and lists fixed and do not adjust for multiple comparisons. A block deletion need not preserve equal costs on the groups that remain.

The complete-group control in the eight-group Caco-2 formula sensitivity cannot spend 16 exactly. A blank in the whole column marks infeasibility. The initial score run stopped on a positive-gain assertion for the hepatocyte formula comparison. Zero gain makes a share undefined, which the final script records as an empty field. No schedules, inputs or choices changed. In the primary scaffold comparison all five integrated-minus-whole ranges include zero.

## Replay

Start in B_PAMPA with the [reference environment](../../REPLAY.md). The standard-library check verifies archived input code hashes, panel feasibility, budgets, paired means, signs, partial attribution and deletion ranges. To regenerate bootstrap limits and source-based selection, use the numerical replay below.

~~~sh
python -B synthesis/general/bio/verify.py
~~~

~~~sh
set -eu
mkdir -p runs
d=synthesis/general/bio
r=$(mktemp -d "$PWD/runs/bio.XXXXXXXX")
python -B "$d/lock_bio.py" --cache "$r/source" --out "$r/frozen"
diff -qr "$d/frozen" "$r/frozen"
python -B "$d/score_bio.py" --cache "$r/source" --plans "$r/frozen" --out "$r/out"
diff -qr "$d/out" "$r/out"
~~~

For comparison to earlier archives, retain the three caches from [the S16–S24 replay](../../advance/README.md). Set SRC, TC and RC to its data, transfer_data and rt_data directories. Continue with the same shell variables.

~~~sh
python -B "$d/prior.py" --cache "$r/source" --external "$SRC" --transfer "$TC" --retention "$RC" --out "$r/overlap.json"
diff "$d/overlap.json" "$r/overlap.json"
~~~
