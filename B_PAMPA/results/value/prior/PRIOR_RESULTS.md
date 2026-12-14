# How much can the development studies provide without another measurement?

A three-variable regression trained on historical measurements gave a mean regret of **0.039355** across the eight outside publication clusters. Uniform selection gave **0.122978**. This comparison credits both methods with zero new measurements. The regression depends on the availability of the historical labels. Any claimed gain from buying references should therefore specify what training information is available to both policies.

## Development and transfer

Townsend contributed 636 menus with 1,357 option slots in 36 protocols and Kelly contributed 458 menus with 979 slots in 19 protocols. A slot is one product in one menu. Products may appear more than once. Training used the measured response minus the mean of all options in the same menu. The three predictors count other NH positions at circular distances one, two and three. A within-menu centered linear ridge regression on those counts minimized the worse of two development regret ratios, 0.713063 for Townsend and 0.718244 for Kelly. The corresponding raw regret comparisons were 0.142698 versus 0.200120 and 0.170966 versus 0.238034. Development was used for model selection, so these scores are descriptive.

The final fit pooled both reports. Each outside menu received a distribution uniform over the options within 1e−7 of the highest fitted score. The selected model assigned a single top option to 13 of 23 menus. A tie accounts for a fractional hit whenever the set of top predictions includes a measured winner alongside inferior options. Regret is the measured maximum minus the expected response under this distribution, in log10 permeability units. Hit is the probability assigned to measured winners.

| Rule | Worst development ratio | Outside regret by team | Outside hit by team | Outside regret by menu |
|---|---:|---:|---:|---:|
| NH counts, selected | 0.718244 | 0.039355 | 0.673727 | 0.111928 |
| Edit fingerprint | 0.896388 | 0.168299 | 0.381944 | 0.196522 |
| Ring tokens | 0.786456 | 0.047793 | 0.673727 | 0.123667 |
| Edit and ring kernels | 0.825491 | 0.167813 | 0.395833 | 0.186957 |
| Product Morgan | 0.845968 | 0.066198 | 0.663194 | 0.133913 |
| ExtraTrees | 0.886830 | 0.075417 | 0.583333 | 0.101304 |
| Trees, edit and ring ensemble | 0.830990 | 0.045833 | 0.690972 | 0.102609 |
| Uniform | 1.000000 | 0.122978 | 0.452662 | 0.139246 |

The primary summary averages menus within backbone, backbones within source, sources within cluster and then clusters equally. The selected model reduced regret relative to uniform in five clusters, tied in two and increased regret in Sherbrooke. Leaving out each cluster in turn gave a reduction of 0.059854 to 0.099464. This is a sensitivity range. Giving every menu equal weight changed which method had the smallest regret, with ExtraTrees at 0.101304. Neither sensitivity was used for selection. On the separately recovered Golosov menu the selected method achieved regret zero and hit one, compared with 0.25 and 0.5 under uniform. A single additional menu has limited evidential weight.

The pooled development set and the outside set had zero exact overlaps in parent or product graphs or demethylated backbones, checked both with and without stereochemistry. The same checks passed across development studies. Their shared investigators make the two development directions dependent. The author clusters and limits of laboratory attribution are described in `results/multicentre/authors.md`. Some outside reports predate the training studies. The outside set had been analyzed before this comparison was added. These results concern retrospective transfer on a fixed archive.

## Replay and checks

Run the two stages in FREE_PRIOR.md using the pinned dependencies and existing project data. Then run the following from B_PAMPA.

~~~sh
python scripts/check_free_prior.py --source runs/free --out runs/free/check.json
~~~

The fit-stage prediction file had SHA-256 `c777a6b2fdbcd2279213e0dddb60cfcf5eacaf770213779ebdc40db151212401` before scoring. A second run in a clean output directory produced byte-identical files on the same system. This records the internal sequence of analysis and supplies a reproducibility check.

The separate checker reads the source tables and recovers the selected regression using the three-dimensional primal normal equations with penalty 1.5 on unscaled counts. The maximum absolute difference from the dual fit across 54 option forecasts was below 8 × 10⁻¹⁵. It reproduced the selected model's 55 protocol scores, recalculated selection from all stored protocol scores, and recomputed 192 menu and 72 cluster scores for the eight policies. Other models' predictions enter this check from the saved file. The two-stage replay reruns their fits.
