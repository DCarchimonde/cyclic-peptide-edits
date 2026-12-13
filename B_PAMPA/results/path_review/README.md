# Balanced path experiment

The [original design](../../PATH_DESIGN.md) asks whether combining structural information volume and predicted decision utility improves first-choice regret. The constrained search changed 105 out of 200 schedules relative to a mean-rank objective and all 200 relative to the determinant path. The primary method passed **0 of 4** comparisons.

| Study | Balanced path | Greedy D-opt | Exchange D-opt |
|---|---:|---:|---:|
| Townsend | 0.147350 | 0.141146 | 0.144368 |
| Kelly | 0.207128 | 0.209559 | 0.203343 |

[Optimization tests](path_checks.json) · [Schedules and hashes](path_orders.json) · [Paired effects](path_effects.csv) · [Intervals](path_intervals.csv) · [Opening choices](path_audit_folds.csv) · [Rebuild record](rebuild.json) · [Run log](rebuild.log)

The [initial run](batch_status.json) executed B93–B96 offline. B97 ran separately against the archived workbook and is documented in the [source follow-up](../source_followup/README.md). Rebuild B93–B96 from B_PAMPA with a fresh destination.

```bash
python -X utf8 scripts/rebuild_path.py --out runs/rebuild --threads 1
```

The rebuild copies the frozen tables and the three B68 [summary inputs](../rebuild_inputs) into a new working directory. It reconstructs the local training and schedule caches. The B55, B63, B80 and B88 schedule digests match the original Windows versions after CRLF serialization. The B89 outcome table matches after LF normalization. The Linux model bank has a separate status digest. Both accepted order and model digest pairs are explicit in [path_orders.py](../../scripts/path_orders.py).
