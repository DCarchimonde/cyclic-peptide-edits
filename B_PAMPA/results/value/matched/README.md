# One shared cap across six sources

This is an exploratory cost comparison added after the outcomes were scored. The source-specific schedules for the three reference rules gave the same radius-two order for all six sources, including the same underlying products. A single ordered panel can serve all sources. An eight-pair prefix therefore costs sixteen distinct readings for the entire pooled batch.

In the flat-prior comparison all methods start with no label-based predictor. In the historical comparison every method may use the same product-kernel ridge trained on the 2,336 development slots. The reference method updates this forecast using observed reference residuals. The Gaussian joint model retains the site-study ridge covariance convention with a scale of 0.4, and the protected direct method uses the original formula-study purchase utility. Thus input information is matched and decision models differ. Regret averages first within each source, then equally across sources. Use comparison.csv for individual caps and means.csv for the equally weighted eight-cap curve.

| Method with historical fit | Reads at cap ten | Regret at cap ten | Eight-cap mean regret |
|---|---:|---:|---:|
| No purchase | 0 | 0.24214 | 0.24214 |
| Shared reference panel | 10 | 0.24131 | 0.24152 |
| Direct posterior choice | 9 | 0.09994 | 0.10021 |
| Joint posterior choice | 9 | 0.09994 | 0.10021 |
| Coverage with protected update | 9 | 0.09994 | 0.08802 |
| Exposure with protected update | 10 | 0.03686 | 0.09453 |
| Gaussian bound with protected update | 10 | 0.03686 | 0.09084 |

The advantage of purchasing target values depends on permission to see such readings before the decision. Coverage has the lowest point estimate over all eight caps with the historical fit. The order of tied solutions matters, as documented in the six-source audit. At the ten-read cap the two coverage optima yield 0.03686 and 0.09994.

Rebuild with python scripts/replay_formula.py --out runs/formula_replay after preparing the external inputs. The final command in that runner regenerates all three tables.
