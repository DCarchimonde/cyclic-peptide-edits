# Can a simple structural rule obtain the same benefit?

This post hoc control retains the forecast's recommended candidate and asks whether a structurally distinct alternative is worth measuring alongside it. The comparison was added after the main scores were available. It uses each integrated plan's actual spend, including 687 reads at the 693 cap for the predictor fitted to the extra 506 records.

## Results

Without any readings, a uniform choice among candidates has average regret 0.444420 and hit probability 0.403077. The historical predictor has 0.463272 and 0.378661. The paired difference in regret, uniform minus historical, is −0.018852 with a menu bootstrap range of −0.084568 to 0.045159. The reduction in loss after buying measurements therefore does not establish an advantage for transferring the historical ranking. With 506 extra records, the starting regret is 0.262329.

| Starting forecast at spend 173 | Anchored farthest | Integrated | Difference | Menu resampling | Typed scaffold resampling |
|---|---:|---:|---:|---:|---:|
| Historical | 0.292690 | 0.282430 | 0.010260 | −0.035450 to 0.055496 | −0.055115 to 0.071655 |
| Extra 506 | 0.193134 | 0.145538 | 0.047596 | 0.005376 to 0.091650 | 0.010376 to 0.102163 |

At the historical primary spend, integrated has lower regret in 22 menus, higher regret in 15 and equal regret in 202. The two allocations are difficult to distinguish under both forms of resampling. The extra-information condition separates them more clearly in this particular archive. The original bound and margin controls also remain relevant in that condition.

## Construction

1. Keep the first maximizer under each original forecast's tie tolerance. In each menu choose its least similar partner by the same chiral radius-two, 2,048-bit Morgan Tanimoto similarity.
2. Order the pairs by ascending similarity. Buy as many complete pairs as the integrated plan's spend permits, at most one per menu.
3. Spend any remainder inside opened menus. At each step select the option with the lowest maximum similarity to an already purchased option in the same menu. Resolve all ties by original menu and candidate order.
4. Apply the original point-read update to the same prior, including its original probability splits at ties. No purchase uses a test score. The new procedure uses only prior support, fingerprints and the known spend. The panels were not part of the initial specification.

[Panels](anchor_panels.csv) · [Scores](anchor_scores.csv) · [Differences](anchor_paired.csv). Positive differences favour the right-hand rule. The zero-cap rows compare uniform with forecast selection. All other differences compare the anchored farthest rule with integrated allocation. The 20,000 paired resamples and omission diagnostics follow the [structural sensitivity analysis](../dependence/README.md).

Run from B_PAMPA with the output directory produced by `macro_inventory.py` substituted for `runs/macro_inputs`.

~~~sh
python scripts/macro_controls.py --inputs runs/macro_inputs --out runs/anchor
~~~
