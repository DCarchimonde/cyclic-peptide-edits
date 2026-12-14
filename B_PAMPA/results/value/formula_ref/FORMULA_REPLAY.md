# Reference replay on equal-formula menus

Use the existing B_PAMPA reference environment and the privately regenerated formula-study structural manifest and label file. The manifest must have exactly the columns source, group_id, pair_id and variant_smiles. Label rows have pair_id and y in log10 permeability units. The committed orders use the eligibility decisions in the companion formula study. The reference reader reconstructs the original reviewed reference pool from the archived inputs.

Run from B_PAMPA. Set the two input paths to the companion study's generated files.

~~~sh
META=runs/formula/work/metadata.csv
Y=runs/formula/work/outcomes.csv
OUT=runs/formula_reference
python scripts/formula_ref.py --stage lock --metadata "$META" --out "$OUT"
python scripts/formula_ivr.py --stage lock --metadata "$META" --out "$OUT"
python scripts/formula_ref.py --stage score --metadata "$META" --outcomes "$Y" --out "$OUT"
python scripts/score_formula_ivr.py --stage score --metadata "$META" --outcomes "$Y" --out "$OUT"
python scripts/formula_subsets.py --out "$OUT"
python scripts/check_formula_ref.py --metadata "$META" --outcomes "$Y" --out "$OUT"
~~~

The two lock calls require no target outcomes. To replay scoring only, copy the frozen orders.csv, lock.json and ivr_orders.csv into a new output directory and run the four remaining calls. The scorer regenerates the orders and compares them to the original tables. The checker uses the independent reference reader and a Cholesky solve. Source means weight menus equally and aggregate estimates weight the six sources equally. Across-prefix means apply to the eight paid reference prefixes. Uniform and the pooled fit have one row each in the aggregate estimates. The pooled fit uses all 19 pairs, comprising 34 distinct products. Each eight-pair panel uses 16 distinct products. The same archived reference can be selected for more than one target publication. A sum of nominal costs over publications would therefore overcount distinct measurements.

The original IVR scoring call passed the NumPy integer from pandas grouping to RDKit, which requires a Python integer for the fingerprint radius. The compatibility entry point casts that argument with int() and invokes the original frozen script. The lock files, algorithms, radii and outcome-processing rules are unchanged.
