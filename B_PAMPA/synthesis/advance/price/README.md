# Protecting the recommendation after a partial screen

This module retains the 21 choices and the eight teams in the corrected inventory, together with the V and KG policies from the previous analysis. It adds a sharp component-level minimax calculation after the paid contrasts are known, plus a separate shared-budget experiment. See [price.tex](price.tex) and the [count comparison](results/cost.csv).

## What is protected

Imagine arbitrary first readings for every unmeasured product. For each completion, take the worst expected regret over all product-level repeat displacements of magnitude at most the stipulated radius. The new recommendation minimizes the largest increase in that worst regret relative to the earlier Gaussian decision. It may randomize. The adversary knows the lottery, without seeing which choice is drawn. The result compares two worst risks at a common first table. It does not promise to beat the previous recommendation on each individual repeat.

First readings of different unmeasured products can be unbounded. Finite worst excess requires preserving aggregate exposure on each unread product. The remaining game reduces to the finite concave-roof programs in the supplement. Private lotteries over joint choices decode to valid within-group marginals. We break ties between optimal lotteries by maximizing nominal paid return. At zero radius we retain the baseline. Its preferred choices maximize posterior mean and that mean agrees with all paid contrasts to numerical precision. A randomized recommendation can sacrifice nominal gain.

At radius 0.05, with the same 34-product KG list, the nominal mean increased from 0.005000 to 0.007021 while the worst seven-team mean dropped from 0.023571 to 0.019770. At zero radius the pooled 13-product list passed the 0.02 criterion, but Lee and Thorpe received no reads. At 0.01 the pooled 17-product plan passed, the 19-product one failed and the smallest qualifying count sustained at every higher pooled budget was 20. The 16-product V plan still failed there. These are retrospective targets on previously studied data.

## Scope and chronology

The original exposures, empirical outcomes and 16 historical equal-cap comparisons were available before this analysis. We solved the new recommendation problem on those schedules first. The [pooled plan](POOLED.md) then lifted local caps without transferring outcomes between teams. The pooled optimizer reads only the structural inputs and covariance. It created [plans.json](plans.json) before the pooled outcome replay. The first run held it in a temporary directory. Hash verification and replays document reproducibility and do not establish independent blinding.

The pooled search considers 2,057 possible local panels across eight teams, including the empty sets. This adds one panel to the 2,056 panels from the previous 16-read cap by allowing all 17 products in Sherbrooke. The integer program is exact for the summed, rounded average variance objective. Regret and cost thresholds are evaluated afterward. Within each connected component, purchasing a single product cannot give a contrast, so such panels are excluded. The pooled objective does not force a positive allocation to any given team.

## Reproduction

From B_PAMPA in the full checkout, using the Python environment of synthesis/REPLAY.md, write to a fresh directory.

~~~sh
mkdir -p runs
d=$(mktemp -d "$PWD/runs/repeat.XXXXXXXX")
a=synthesis/advance/price
python -B "$a/pool.py" --out "$d/plans.json"
cmp "$a/plans.json" "$d/plans.json"
python -B "$a/hedge.py" --out "$d/replayed"
diff -r "$a/results" "$d/replayed"
python -B "$a/verify.py" --out "$d/replayed"
~~~

The optimizer uses the verified plans in this folder. Before scoring each original purchase sequence it replays acquisition with every unbought response redacted. Both original and pooled procedures retain only the paid differences for the minimax LP. The solver checks the original dual value, constructs an adverse completion and rechecks the worst box risks by vertex enumeration. The verifier independently prices panels with sequential updates, enumerates 32,640 local cost combinations, checks an incomplete-component example and verifies all 708 aggregated rows with direct subset enumeration. Use LF for checksums.

## Result fields

- [summary.csv](results/summary.csv) has 708 rows, one per plan and radius. `point0` and `point` denote nominal original and new regrets, respectively. `baseline` and `hedge` denote worst repeats. Each `_omit` field maximizes the mean over the eight choices of seven teams. `safe_gain` averages the certified component improvements over all eight teams.
- [teams.csv](results/teams.csv) holds 5,664 team rows for the same experiments. `cap` is per team for V and KG and pooled across all teams for `pool`. `n` counts the team's own products.
- [choices.csv](results/choices.csv) stores all original V and KG replays and the strictly improved pooled component decisions. IDs are zero-based row indices of the source slots. Each `lottery` follows the order of the Cartesian product of group options in `decision`. The `same` marker preserves the baseline. `certified` is the minimax excess, with a negative sign indicating a guaranteed reduction in worst repeat regret.
- [cost.csv](results/cost.csv) lists the smallest qualifying count in each policy family. The sustained count refers to every higher total cap through 42. An empty field indicates no qualifying entry or an inapplicable column.
