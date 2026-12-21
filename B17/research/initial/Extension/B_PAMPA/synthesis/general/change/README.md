# Where the two archived policies exchanged value

The comparison uses Sections S17–S18 and leaves the original forecasts, lists and outcomes untouched. It was conducted after the results were known. It addresses the two policies for the six original property tasks. The later ridge sweep had different forecasts and an enlarged action set.

* [Derivation and tables](change.tex)
* [Summary in each task's original units](summary.csv)
* [Signed differences of maxima for the changed groups](margins.csv)

The forest schedule dropped 1,135 groups, moved 2,680 reads, allocated 2,620 of them to 914 already active groups and opened 11 new groups with 60 reads. No equal-sized schedule changed the identities. Every changed pair of lists was nested, including the free prediction on a skip in the effective set. These are properties of the archived acquisition plans, not theoretical requirements of either algorithm. Task counts include repeated chemistry across properties.

For each task, the first group of columns counts affected groups and moved readings. The next four columns report the net regret forfeited and recovered per moved reading under actual scoring and under the common adverse distribution, respectively. The final columns separate the observed change into a count term and an order term using the symmetric average of the two available paths. The evaluation shift is the observed gap minus the same-table gap. The latter uses CRC throughout for the two temperature tasks. The signed margin is the highest added score minus the highest shared score, with scores oriented so larger is preferred. A zero or negative margin can become positive when the common score table changes, so unsigned losses alone cannot recover the sharp radius. Margins and radii are task-specific. A larger numerical value in a different unit has no common scale.

## Audit

Run from B_PAMPA under Python 3.12 with assertions enabled. The first command requires only the standard library. It checks plan hashes, inclusion and count identities, dual risk costs, archived outcomes, transfer effects, the switched-order schedules and the exact first tie. The second block optionally regenerates the signed margins with the [existing data cache and scientific dependencies](../../advance/README.md). No code here downloads data.

~~~sh
python -B synthesis/general/change/verify.py
~~~

~~~sh
set -eu
d=synthesis/general/change
mkdir -p runs
p=$(mktemp -d "$PWD/runs/check_reassignment.XXXXXXXX")
python -B "$d/margins.py" --cache "$cache" --out "$p/margins.csv"
diff "$d/margins.csv" "$p/margins.csv"
python -B "$d/verify.py" --out "$p/summary.csv"
diff "$d/summary.csv" "$p/summary.csv"
~~~

Set `cache` to the directory containing the existing Sangster workbook and chemicals wheel used in the extension replay. Every regenerated file is written to a new path. The thresholds are exact for the archived decimal margins. They quantify deterministic sensitivity conditional on the same perturbed score being used to select and score each product. They cannot identify real reading noise or validate extrapolation to a further task.
