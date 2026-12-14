# Protected choices among isomers in FreeSolv

## Fixed 96-read comparison

Across 125 menus the Gaussian allocation reduced mean regret from 0.14876 to **0.07376 kcal/mol** at 96 reads, a 50.4% reduction relative to the previously calculated GAFF choices. It changed 24 decisions. The two alternative allocation rules used the same 96 reads and the same protected readout. Each read reveals one historical experimental energy in this replay. The study involved no new experiments.

| Allocation | Mean regret in kcal/mol ↓ | Chose a measured maximum | Changed menus |
|---|---:|---:|---:|
| GAFF prior, no reads | 0.14876 | 63.6% | 0 |
| Gaussian | 0.07376 | 80.8% | 24 |
| Exposure | 0.10624 | 76.0% | 19 |
| Coverage | 0.10656 | 72.8% | 12 |

Each menu contains all eligible compounds sharing an exact molecular formula. The target is more favorable hydration, defined as larger negative-of-free-energy score. Regret is the difference between the highest experimental score in a menu and the selected score, averaged equally over menus and over tied prior choices. One prior was tied. The benchmark contains 642 distinct structures. Of these, 385 belonged to 125 nonsingleton menus, including 70 pairs, 26 triples and 29 larger menus. The menus are hypothetical decisions derived from the archive. The measured property is hydration free energy. This transfer test does not establish peptide permeability performance.

The [FreeSolv v0.52 archive](https://github.com/MobleyLab/FreeSolv/tree/9d8a8097d587a6c084befbb2abde6dd2a0f31ba3) supplies the structures and the two different score columns. See [Mobley and Guthrie, 2014](https://pubmed.ncbi.nlm.nih.gov/24928188/) and [Matos et al., 2017](https://doi.org/10.1021/acs.jced.7b00104). The planning code receives structures and previously calculated scores. Experimental values and uncertainties are parsed in a later stage. We performed no calibration to these experimental outcomes. The archive is public and the computational protocol was frozen internally.

## Limits of the gain

| Read cap | Gaussian reads | Gaussian regret | Exposure regret | Coverage regret |
|---:|---:|---:|---:|---:|
| 0 | 0 | 0.14876 | 0.14876 | 0.14876 |
| 38 | 38 | 0.12228 | 0.13056 | 0.12096 |
| 96 | 96 | 0.07376 | 0.10624 | 0.10656 |
| 192 | 192 | 0.01744 | 0.06928 | 0.07048 |
| 288 | 250 | 0.01744 | 0.04160 | 0.01288 |
| 385 | 250 | 0.01744 | 0.04160 | 0.00000 |

Entries are mean regrets in kcal/mol using exact archival readouts. Coverage used 191 reads at the 192 cap. At the two highest caps exposure used 250 reads, as did the Gaussian rule. With a single prior winner, the Gaussian objective values the strongest challenger and gains nothing from measuring additional competitors in that menu. This explains the plateau and leaves useful observations unpurchased. Coverage performs better at the smallest positive cap and at both highest caps.

The Gaussian planning objective was 0.17213 at the primary cap, exceeding even the measured mean loss before acquisition. This quantity is a lower bound on an expectation under the chosen Gaussian error model. It has no unconditional lower-bound interpretation for a particular archive. The post-read interval calculation is separate. For every realized menu the minimum gain over the specified interval rectangle equals the observed-center improvement minus the sum of each probability change's magnitude times its radius.

## Uncertainty stress test

At 96 reads the Gaussian allocation changed three decisions when using the reported uncertainty as the interval radius. Mean regret was 0.11916, compared with 0.13804 for exposure and 0.12820 for coverage. The measured-center gains were 0.02960, 0.01072 and 0.02056 kcal/mol respectively. The corresponding interval lower bounds were 0.00880, 0.00816 and **0.01640**. Coverage had the strongest conditional bound. All these bounds require simultaneous containment of the relevant true values.

Of the 385 eligible compounds, 334 had an archive note solely indicating default assignment because the experimental uncertainty was unavailable. The intervals serve as a sensitivity analysis. They do not have a calibrated joint coverage probability. Even reading all 385 compounds at these radii left regret of 0.08044 at the reported centers.

## Exploratory checks after the primary run

A simpler margin rule read the two GAFF leaders in the 48 menus with the smallest difference between them. It achieved regret 0.07672 and a higher hit rate of 82.4%. The Gaussian advantage in regret was small. We also integrated over tied plans by choosing 48 binary menus uniformly for coverage. For exposure we chose 48 of the 125 menus uniformly, then chose a pair uniformly among those revealing all the prior mass in that menu. These tie conventions gave regrets 0.11159 and 0.10606 respectively.

The table gives paired differences in mean regret in kcal/mol at 96 reads and zero radius. Resampling used 20,000 paired draws of 125 menus with replacement, seed 475190. Omission and resampling leave the purchased sets fixed. These are descriptive sensitivities for the evaluated decisions. They do not estimate the distribution of a newly optimized plan on independent chemical collections.

| Gaussian minus comparator | Observed | Omit one menu, range | Resampling, 2.5th to 97.5th percentile |
|---|---:|---:|---:|
| GAFF, no reads | −0.07500 | −0.07560 to −0.06560 | −0.12020 to −0.03764 |
| Exposure | −0.03248 | −0.04355 to −0.02274 | −0.08312 to +0.01296 |
| Coverage | −0.03280 | −0.04387 to −0.02306 | −0.07872 to +0.01024 |
| Smallest margin | −0.00296 | −0.00887 to +0.00702 | −0.02864 to +0.01760 |

## Reproduction

Use the existing project scripts budget_joint.py and direct_guarantee.py on PYTHONPATH or next to the two replay scripts. audit.json gives the recorded environment and code digests. Run the following in the directory containing the replay scripts.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python freesolv_transfer.py --cache temp --download --out temp/plan --plan-only
python freesolv_transfer.py --cache temp --out results
cmp temp/plan/plans.csv results/plans.csv
python check_freesolv.py --cache temp --out results --destination results/supplement.csv
```

The download uses [database.txt at the fixed commit](https://raw.githubusercontent.com/MobleyLab/FreeSolv/9d8a8097d587a6c084befbb2abde6dd2a0f31ba3/database.txt) and checks the SHA-256 in FREESOLV_PROTOCOL.md. plans.csv contains the acquired compound identifiers and planning objectives. summary.csv covers the 40 main analysis rows. supplement.csv contains the exploratory diagnostics. All 5,000 menu-level lower-bound checks passed. Independent replay of the decisions confirmed the regret and hit rates for all 40 rows. A fresh download reproduced all four result files byte for byte. See run.log for the verified hashes.
