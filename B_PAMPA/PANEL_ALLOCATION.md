# Reusable panel allocation with NumPy

The [standalone module](scripts/panel_allocation.py) implements the frozen B114e selection criterion for numerical inputs. It has no file access or chemistry dependency. The separate [benchmark check](scripts/check_panel_allocation.py) reconstructs the archived structural inputs and tests the numerical implementation against the original selector and decoder.

## Interface

Use one common, zero-based index for all options. Supply the original option kernel, the direction-averaged ring-state kernel before mixing with the original kernel, and one row of symmetric NH counts per option. Count each distinct neighbor once in its distance shell. The benchmark uses three shells. All menu inputs are sequences of option index arrays, with at least two options per menu.

For repeated queries from the same unlabeled collection, create a `PanelAllocator` once. For a single job call `allocate`. Both return an ordered array of row numbers into the reference-pair table and the coefficient a. A prefix of length j costs 2j option measurements. Index the reference-pair table with the returned row numbers before calling `decode`.

## Check specified before execution

Reconstruct all 200 original deployments on the complete two-study development benchmark. Check every final order against the frozen B114e routine and every set of 100 orders against its archived SHA-256 digest. At every prefix compare every query-option score to the original quantitative decoder within 1e−10. Recalculate the archived budget summaries, including the integrated summaries. Check a synthetic, noncontiguous example, variable k, repeated backbones and the separate query cross-kernel interface.

## Small example

Run the following from the directory containing `panel_allocation.py`. The numbers are synthetic. The first two candidate rows share a backbone. The query options use noncontiguous indices. The model selects two reference rows and takes one measured left-minus-right difference per selected row in that order.

```python
import numpy as np
from panel_allocation import allocate, decode

rng = np.random.default_rng(7)
x = rng.normal(size=(11, 5))
nh = rng.integers(0, 3, size=(11, 3))
z = nh + 0.3 * rng.normal(size=(11, 3))
gram = x @ x.T
state = z @ z.T

pairs = np.array([[1, 6], [2, 5], [8, 7], [10, 9]])
backbones = ["A", "A", "B", "C"]
query = [[0, 4, 3]]
library = [*query, *pairs]
order, coefficient = allocate(
    gram, state, nh, pairs, backbones, query, library, k=2
)
print(order, coefficient)

measured = pairs[order]
differences = np.array([0.40, -0.15])
scores = decode(gram, measured, differences, query[0])
print(scores)

new_options = rng.normal(size=(2, x.shape[1]))
new_scores = decode(
    gram, measured, differences, query_cross=new_options @ x.T
)
print(new_scores)
```

The example selects rows 0 and 2 with a coefficient of approximately 0.87595. The scores for options 0, 4 and 3 are approximately −0.02623, −0.25564 and −0.05788. New options require only their original-kernel similarities to the indexed collection. The scores support comparisons within a menu. The implementation fits no intercept or absolute outcome calibration.

## Input requirements

- Supply finite, symmetric positive semidefinite kernels with matching indices. The code checks dimensions, symmetry, finite values and positive pivots. It assumes the kernels were constructed as positive semidefinite matrices.
- Each NH feature column counts neighbors at a fixed symmetric distance. Use the same column order for every option. Use the unmixed ring-state Gram matrix. If a stored kernel is the equally weighted mean of the original and ring-state kernels, recover the state matrix as twice that mean minus the original.
- Supply eligible reference pairs after excluding shared molecules, backbones and other forbidden overlaps with the queries. The module checks for reference and query row overlap. The caller holds the metadata needed to recognize a molecule appearing under two indices.
- Use a positive k up to the number of distinct eligible reference backbones. Only one reference per backbone may enter the order. The default ridge of 0.25 reproduces the benchmark. Use the same ridge at selection and decoding.
- To decode an earlier prefix, slice both `measured` and `differences` to the same positive length. With `query_cross`, columns follow the full original Gram index and rows follow the new query option order.

The [criterion and its invariances](RELIABILITY_DESIGN.md) use all pairwise contrasts within each menu. If the collection has E such contrasts and M eligible reference pairs, the algorithm forms dense matrices of sizes E × E for alignment and M × M for each allocation. It computes an eigendecomposition at both stages. Reuse the same `PanelAllocator` to avoid repeating the first decomposition. The module leaves caller arrays unchanged and expects them to remain unchanged between calls.

## Verification results

All 200 orders exactly matched both the original implementation and the archived study digests. The two implementations agreed on all 373,760 option scores to within 6.67 × 10⁻¹⁶. All 54 archived summaries were reproduced exactly. The comparison uses the frozen quantitative decoder, all eight cost levels, and the same two historical development populations as B114e.

| Development population | Orders matched | Option scores | Largest absolute error |
| --- | ---: | ---: | ---: |
| Townsend | 100/100 | 217,120 | 6.66 × 10⁻¹⁶ |
| Kelly | 100/100 | 156,640 | 3.33 × 10⁻¹⁶ |

The [verification record](results/panel_allocation/status.json) includes the example outputs and file digests. The [order ledger](results/panel_allocation/orders.csv) covers every fold, and the [summary checks](results/panel_allocation/metrics.csv) cover regret, hit rate and large-loss frequency. The tests also exercise zero state variation, reversals of the measured pairs, the new-query cross-kernel interface, and seven invalid input cases.

To repeat the historical check from `B_PAMPA`, use the original benchmark environment and a fresh output folder.

```sh
python scripts/check_panel_allocation.py --out "$(mktemp -d)"
```
