# Replaying the original nine analyses

See [the extension](advance/README.md) for Sections S16–S24, the unified check and the additional numerical replays.

## Offline check

From this directory, run one command with Python 3.12 and assertions enabled.

~~~sh
python -B verify_all.py
~~~

The check is read-only and uses only the standard library. It needs the nine analysis directories, including the frozen plans, their provenance and the archived result tables. Each passing module prints one line. A missing file or failed assertion returns a nonzero exit status. In the full B_PAMPA tree, add `--upstream` to verify 14 distinct parent inputs against the reference and robustness manifests.

| Directory | What the quick check covers |
|---|---|
| archive | Parent-level double-edit losses, 70 distinct products and the signed resampling contrast |
| geometry | Incomplete-group gains, rational probabilities against saved LP values, group means |
| theory | Counts of feasible maximal panels, coverage limits and historical inventory |
| reference | Purchase costs, penalties, 120 aggregate policy rows, equal-spend and zero-radius agreement |
| robust | Stress bounds, paired gain identities, simulation error and the historical crossover |
| adaptive | Unique paid products in 590 saved paths, loss after penalties and expected value of optional stopping |
| transfer | Protocol, code and plan hashes, per-menu losses for the fixed pair and pooled budgets |
| transductive | Exhaustive direct G and V designs, objective and schedule checks across 64 cases |
| retention | Plan identity before and after the inventory correction, six policies and 307 menus |

These are internal consistency checks. They cannot establish independence of measurements, priority of a theorem, real costs or prospective performance. The history table counts purchased products. The theory table counts available products. The two tables share 64 team and budget combinations for 21 time-screened menus and 42 products.

## Numerical replay

Use the [pinned parent tree](https://github.com/DCarchimonde/cyclic-peptide-edits/tree/4b9458f7fbee015755ee25e45d48003724e9776c/B_PAMPA) with this directory placed at `B_PAMPA/synthesis`. Keep LF line endings and run the commands below from `B_PAMPA`. The historical scripts, archived results and processed data in that tree are inputs. The archive verifier rebuilds the double-edit analysis and checks earlier tables. It leaves historical neural training and optimization runs outside the replay.

The reference environment was Linux with CPython 3.12.16, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0, scikit-learn 1.8.0, RDKit 2026.9.3, threadpoolctl 3.6.0, matplotlib 3.10.8, PyMuPDF 1.26.6 and openpyxl 3.1.5. Use a fresh virtual environment. The last package supplements the parent requirements.

~~~sh
python -m pip install -r requirements-reference.txt openpyxl==3.1.5
~~~

The following Bash block keeps replay outputs in a fresh directory. It can take considerably longer than the offline check. Geometry caches the [macrocycle table](https://doi.org/10.1021/acs.jmedchem.1c02090.s001) under the parent cache, where adaptive analysis reads it. Transfer and retention retrieve publisher inputs into separate temporary caches under the run directory. See [transfer sources](transfer/METHODS.md) and [retention protocol](retention/PROTOCOL.md) for source identifiers and restrictions.

~~~sh
set -eu
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p runs
run=$(mktemp -d "$PWD/runs/synthesis.XXXXXXXX")
echo "$run"
python -B synthesis/verify_all.py --upstream
python -B synthesis/archive/verify.py
python -B synthesis/theory/verify.py --out "$run/theory"
python -B synthesis/theory/rank_lp.py
diff synthesis/theory/adaptive_bounds.csv "$run/theory/adaptive_bounds.csv"
diff synthesis/theory/checks.json "$run/theory/checks.json"

python -B synthesis/reference/replay.py --out "$run/reference"
python -B synthesis/reference/verify.py --out "$run/reference"
diff -r synthesis/reference/results "$run/reference"
python -B synthesis/transductive/design.py --out "$run/transductive"
diff -r synthesis/transductive/results "$run/transductive"
python -B synthesis/robust/stress.py --out "$run/robust"
python -B synthesis/robust/verify.py "$run/robust"
diff -r synthesis/robust/results "$run/robust"

python -B synthesis/geometry/history.py --out "$run/geometry"
python -B synthesis/geometry/geometry.py --out "$run/geometry" --download
python -B synthesis/geometry/price.py --out "$run/geometry"
diff -r synthesis/geometry/out "$run/geometry"
macro=cache/jm1c02090_si_001.csv
python -B synthesis/adaptive/run.py --out "$run/adaptive" --macro "$macro"
python -B synthesis/adaptive/bellman.py --out "$run/adaptive" --macro "$macro"
python -B synthesis/adaptive/verify.py --out "$run/adaptive" --macro "$macro"
diff -r synthesis/adaptive/out "$run/adaptive"

(
  cd synthesis/transfer
  python -B verify.py --download --cache "$run/transfer_data"
)
python -B synthesis/retention/lock.py --cache "$run/rt_data" --out "$run/rt_plans"
diff -r synthesis/retention/frozen "$run/rt_plans"
python -B synthesis/retention/evaluate.py --cache "$run/rt_data" --plans "$run/rt_plans" --out "$run/rt_scores"
diff -r synthesis/retention/out "$run/rt_scores"
~~~

The price analysis reads the archived reference cells after their comparison above. Transfer compares all nine files internally. The file comparisons are byte-sensitive. Small floating-point differences may arise across BLAS builds. Inspect discrepancies before interpreting a score. If a publisher changes its files, restore the pinned bytes from a trusted copy and retain the original hash checks. Always pass fresh output paths to writers, including the theory and reference verifiers.


## Figures and PDF files

With a standard TeX Live installation, start in B_PAMPA. Figures require no network or assay source beyond the checkout.

~~~sh
python -B synthesis/paper/figures.py
python -B synthesis/paper/advance_figures.py
cd synthesis/paper
for name in Manuscript Supplement; do
  pdflatex -halt-on-error "$name.tex"
  pdflatex -halt-on-error "$name.tex"
done
~~~
