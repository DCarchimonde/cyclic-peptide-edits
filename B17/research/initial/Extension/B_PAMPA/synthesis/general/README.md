# Numerical extension for S25–S31

Place this folder in the [pinned checkout](https://github.com/DCarchimonde/cyclic-peptide-edits/tree/f9bbc24347b44dd432848908f0207aeef86be6d0/B_PAMPA) under B_PAMPA/synthesis. From B_PAMPA run bash synthesis/general/verify.sh with Python assertions enabled and LF line endings. The original environment and S1–24 are documented in [REPLAY.md](../REPLAY.md) and [advance](../advance/README.md). Read each module's protocol before a numerical replay. This check uses the stored records. The original sources and environments are required for fitting models.

- S25 [priority](priority/README.md) — exact pair bounds and a counterexample.
- S26 [change](change/README.md) — cost-preserving transfers.
- S27 [struct](struct/README.md) — conformer controls.
- S28 [bio](bio/README.md) — scaffold and secondary formula comparisons.
- S29 [panel](panel/PROTOCOL.md) — Davis and KIBA.
- S30 [bounds](bounds/README.md) — first departure and robustness.
- S31 [independent](independent/PROTOCOL.md) — PKIS2 and the [implementation note](independent/NOTES.md).

## Numerical replay for S29–S31

The code uses [DeepDTA](https://github.com/hkmztrk/DeepDTA/tree/a546a8433a6822e958f36171c4356ad6f414d623/data) and [Drewry et al. Table S4](https://doi.org/10.1371/journal.pone.0181585.s004). Full numerical runs require network access or matching local files in the cache. Downloaded source files are not in this source bundle. PKIS2 name-prefix blocks differ from sequence components. The folder name independent denotes a separate input workbook. Identities overlap across panels.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g=synthesis/general
mkdir -p runs
r=$(mktemp -d "$PWD/runs/recheck.XXXXXXXX")
python -B "$g/panel/run.py" --cache "$r/data" --out "$r/main"
python -B "$g/panel/aggregate.py" "$r/main"
diff -qr "$g/panel/out" "$r/main"
python -B "$g/panel/sensitivity.py" "$r/data" "$r/main" "$r/post"
diff -qr "$g/panel/post" "$r/post"
python -B "$g/panel/duplicates.py" --cache "$r/data" --out "$r/duplicates.csv"
diff "$g/panel/duplicates.csv" "$r/duplicates.csv"
python -B "$g/bounds/paths.py" --cache "$r/data" --out "$r/paths"
diff -qr "$g/bounds/out" "$r/paths"
python -B "$g/independent/replay.py" "$r" "$r/pkis"
diff -qr "$g/independent/out" "$r/pkis"
python -B "$g/independent/verify.py" --original "$r/kin2"
python -B "$g/panel/verify.py" --post "$r/post" --cache "$r/data"
~~~

Full refitting may show minor numerical differences on other systems. Preserve the original unrounded comparisons, including zero differences. The deterministic box bound concerns hypothetical unseen profiles within the specified score range. The conditional guard is a different statement about fitted historical support.
