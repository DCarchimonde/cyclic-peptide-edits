# 16 • Why a positive forecast can become a negative recorded gain

This is a retrospective audit of a fixed screening plan. Each comparison is the returned R13 rule (`new`) against Top two (`two`) in the same panel. Positive gain favors the returned plan. Standardization uses that panel's development scale. Prices are directional multipliers on predicted contrasts, with no interpretation as money. Each panel uses a single penalty across groups. The three stages retain the same read lists.

- **P** is the stressed, priced least gain in the finite forecast.
- **F** removes prices and keeps the forecast draws.
- **O** replaces forecast draws by the recorded paired regrets at unit prices.

The five terms in the next table sum to O minus P before rounding. They are, in order, the change on removing prices, the expansion gain error, the forecast minus recorded skip cost, twice the decrease in negative tolerance area, and the change in the adverse hit term. All quantities use the full number of panel groups as denominator. See [proof.md](proof.md) for the identity and finite transfer bound.

| Panel | P | F | O | Remove prices | Expansion | Skip | Area | Hit |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Papp | .03354 | .02092 | −.04442 | −.01262 | .02950 | −.05459 | −.04025 | 0 |
| ExternalPapp | .03250 | .01751 | .09342 | −.01499 | .02551 | .04846 | .00194 | 0 |
| CHEMBL234 | .01976 | .03105 | −.31600 | .01128 | −.03473 | −.09530 | −.19797 | −.01905 |
| 19 Ki targets, equal weight | .01981 | .03058 | .00157 | .01077 | .00343 | −.01510 | −.01633 | −.00100 |

## Findings for the 29 archived panels

All 29 forecast margins stayed positive when prices were removed. Only 18 recorded least gains were positive. The recorded mean gain was positive for 21 panels. BioER, BioSOL and CHEMBL233 improved mean regret yet lost under the adverse common penalty. The 29 analyses share data and include two predictors on the same Papp groups. Counts summarize these panels. The Ki row averages 19 separate minima, each computed with its own common penalty.

The contrast between the two Papp studies localizes an important discrepancy. Expansion gains exceeded forecasts in both. The recorded cost of skipping was .10641 against .05183 forecast in Papp, versus .00849 against .05695 forecast in ExternalPapp. The negative tolerance area further reduced Papp's least gain, even though its hit count increased by one. Removing prices alone did not reverse either sign.

The largest absolute allocated F-to-O change in Papp came from skipped group 10. Its unweighted standardized cost was 1.91172 against .18787 forecast. The group accounted for −.05861 of the −.06534 F-to-O change under the common secant convention. Omitting it from the fixed lists would change O to .01903. ExternalPapp's largest allocation came from expanded group 68 in document CHEMBL1155911, contributing .03662. Deleting one group at a time gave .05680 to .09917. For CHEMBL234 the most influential skipped group was 20, but every deletion still gave a negative least gain, from −.35048 to −.21478. All groups remain in the reported estimates. Deletion results condition on existing choices and do not rebalance the budget.

## Transfer bound check

For the change F to O, the signed bound in the proof gave the following deterministic intervals. Each interval contains the change under every fixed admissible penalty as well as the difference of the separately minimized values. Both curves are needed to compute it.

| Panel | Actual shift | Lower | Upper | Coarse absolute bound |
|---|---:|---:|---:|---:|
| Papp | −.06534 | −.11844 | −.01523 | .13817 |
| ExternalPapp | .07591 | .07397 | .29151 | .29151 |
| CHEMBL234 | −.34704 | −.45772 | −.13003 | .45773 |

Five F-to-O intervals were wholly positive and twelve wholly negative. These signs concern changes from forecast to recorded gain. They do not establish superiority over Top two. Across panels the median absolute change was .02078, the median maximum absolute endpoint .08984, and the median coarse bound .12154. These are algebraic checks on two known curves, with no sampling coverage or out-of-sample guarantee.

## Reproduction

From the directory containing both E17 and R13, use the NumPy, SciPy and threadpoolctl versions in the R13 environment, with Python assertions enabled.

```sh
python -B E17/m16/decompose.py > E17/m16/checks.log
python -B E17/m16/decompose.py --extra E17/new --out E17/m16/combined
```

The second command is optional and needs the additional frozen plans **and** their recorded losses. Repeat `--extra` for additional roots with unique panel IDs. Use `--bench PATH` to replace the primary root or `--only Papp ExternalPapp` to select panels. Each bench root needs `input/ID.json`, `plans/ID.json` and `losses/ID.csv` in R13 format. The frozen actions already contain prices, so no development labels are reread. Where present, `summary/policies.csv` supplies an additional cross-check.

The script reconstructs 8,192 scrambled Sobol and antithetic forecast draws per group, checks selected action means against the archived action table, and integrates the joint support without binning. The baseline and returned plans must be deterministic prefixes. If the gate falls back, the returned comparison is zero. Thirty-two finite test cases check the penalty minimization and both transfer endpoints by exhaustive enumeration of all jump and interval-slope vertices. Per-panel checks include the mean identity, least gain, archived gate, exact accounting, signed bounds and additive group allocations.

- `results/panels.csv` contains one signed decomposition per panel and deletion extremes.
- `results/stages.csv` records expansion gain, skip cost, mean gain, unsigned negative area, hit contrast, hit penalty and minimum by stage.
- `results/bounds.csv` reports signed bounds and realized shifts for P to F, F to O and P to O. The gap L1 column integrates the absolute difference of the two contrast curves.
- `results/groups.csv` gives one-based group IDs, per-group unweighted gains before division by group count, secant contributions after division, and deletion diagnostics. The block field is populated where supplied by the input.
- `checks.log` records all 29 original panels and the maximum discrepancy across numerical checks.
