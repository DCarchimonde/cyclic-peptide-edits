# How much of a new target can the historical archive represent?

## Calendar diagnostics

The original calendar analysis uses every new team after each year-end and designs a single order for all of their known query structures. Its 2020 cutoff pools Golosov and Thorpe. Its 2021 and 2023 cutoffs both assess Thorpe. Direct linear solves reproduced all 240 archived menu scores for the leading rule, greedy D-opt and exchange D-opt across all eight prefixes.

For a binary menu, let $v$ be the signed difference of the two option indicators. Write $K$ for the archived kernel and $A$ for a matrix with one indicator difference per available binary reference. Let $G=AKA^T$ and $d=AKv$. The squared fraction of the query contrast represented by the available reference span is

$$
r_0 = \frac{d^T G^\dagger d}{v^T K v}.
$$

This follows by projecting the query feature difference onto the span of the reference differences. The projection has squared norm $d^T G^\dagger d$. With ridge regularization, $r_{0.25}$ uses $(G+0.25I)^{-1}$ in place of $G^\dagger$. For each selected prefix this gives the fractional reduction in the model's squared uncertainty radius for that contrast. Allowing every binary reference, even multiple pairs from the same backbone, and removing regularization gives an upper bound for any admissible prefix. Neither fraction uses response values or measures predictive accuracy.

| Cutoff | All binary pairs | Golosov 2a/2b | Thorpe 1.4 | Thorpe 4.5 | Thorpe 5.5 |
|---|---:|---:|---:|---:|---:|
| 2020 | 9 | 0.61713% | 0.00612% | 0.03375% | 0.03345% |
| 2021 | 10 | — | 0.00627% | 0.03408% | 0.03476% |
| 2023 | 14 | — | 0.00632% | 0.03458% | 0.03584% |

Entries show $100r_0$ as percentages. The Golosov study entered the reference pool in 2021. Each Thorpe contrast has less than 0.036% of its squared norm in even the full historical span at these cutoffs.

For the score diagnostic, orient $v$ toward the better measured option. The resulting predicted margin is positive for a correct strict choice. A margin within $10^{-7}$ of zero gives half credit. The largest absolute leading margin on Thorpe 1.4 across 24 prefixes and cutoffs was 0.0003741 log units. At the 2023 cutoff, adding the last pair changed it from −0.00000573 to +0.00002883. This flipped the decision on a 0.63-unit measured gap. Menu 1.4 carries half of the Thorpe team weight because the two other menus share a backbone. A single sign reversal on this menu changes the team loss at that prefix by 0.315.

## One appearance per team

The second replay asks how each new team would have fared with access to the strictly earlier literature and its own query structures. We use the corrected B127 inventory plus the adjudicated [Golosov structures](https://doi.org/10.1021/acs.jmedchem.0c01505.s002). Eligibility requires the team's first appearance in this inventory and eight distinct stereospecific backbones with binary menus already available. The table uses article electronic publication dates and the WO publication date for the patent. Counts refer to earlier studies only.

| Date | Source and date record | Earlier pairs | Earlier backbones | Target eligibility |
|---|---|---:|---:|---|
| 2013-07-04 | [Chugai, WO2013100132A1](https://patents.google.com/patent/WO2013100132A1/en) | 0 | 0 | Insufficient bank |
| 2015-04-25 | [Wang, PubMed](https://pubmed.ncbi.nlm.nih.gov/25974856/) | 1 | 1 | Insufficient bank |
| 2015-04-27 | [Marelli, Crossref](https://api.crossref.org/works/10.1002/chem.201501270) | 2 | 2 | Insufficient bank |
| 2016-05-19 | [Hickey, PubMed](https://pubmed.ncbi.nlm.nih.gov/27120576/) | 4 | 4 | Insufficient bank |
| 2018-03-23 | [Lee, Crossref](https://api.crossref.org/works/10.1002/pep2.24063) | 5 | 5 | Insufficient bank |
| 2020-05-26 | [Le Roux, Crossref](https://api.crossref.org/works/10.1021/acs.jmedchem.0c00013) | 5 | 5 | Insufficient bank |
| 2020-07-20 | [Barlow, PubMed](https://pubmed.ncbi.nlm.nih.gov/32628005/) | 7 | 7 | Insufficient bank |
| 2021-02-25 | [Golosov, PubMed](https://pubmed.ncbi.nlm.nih.gov/33629858/) | 9 | 8 | Eligible |
| 2023-07-01 | [L’Exact, PubMed](https://pubmed.ncbi.nlm.nih.gov/37400050/) | 10 | 9 | Sherbrooke previously seen |
| 2024-02-28 | [Ly, PubMed](https://pubmed.ncbi.nlm.nih.gov/38417040/) | 14 | 11 | Sherbrooke previously seen |
| 2024-08-15 | [Thorpe, article](https://pmc.ncbi.nlm.nih.gov/articles/PMC11348715/) | 17 | 14 | Eligible |

The Golosov event has seven earlier sources through Barlow. The Thorpe event has ten, including Ly, whose paper preceded Thorpe in the same year. We retained the original inventory order, with Golosov appended, when breaking ties. Each design uses only the corresponding reference pool and the current study's structures. We checked that the target shares neither a team nor a molecule or backbone with that pool, both with and without stereochemistry.

The leading rule, greedy D-opt and exchange D-opt each return one eight-pair order with distinct stereospecific backbones. We used the stored study's common ridge decoder at each prefix of one to eight pairs. A fourth comparison gives both options probability 0.5. Loss is the gap from the higher archived log value. Hit rate credits selection of that option, with half credit for ties. We average equally over budgets, then menus within backbone, backbones within source, sources within team and teams. A second calculation reconstructs the kernel and archive independently, then checks every nonuniform prediction by a direct solve to absolute tolerance $10^{-12}$.

### First-appearance scores with the original decoder

| Order | Golosov loss | Thorpe loss | Team mean loss | Team mean hit |
|---|---:|---:|---:|---:|
| Leading | 0.218750 | 0.216250 | 0.217500 | 56.2500% |
| Greedy D-opt | 0.500000 | 0.270000 | 0.385000 | 20.3125% |
| Exchange D-opt | 0.500000 | 0.270000 | 0.385000 | 20.3125% |
| Uniform | 0.250000 | 0.196250 | 0.223125 | 50.0000% |

The two D-opt algorithms returned identical orders within each event. Both included Ly in the sixth slot for Thorpe. The leading order used Ly in its seventh slot. Its team mean loss was lower than both D-opt controls at seven of the eight budgets, with the exception at three pairs. Its advantage over uniform was 0.005625 on average. A gain of 0.031250 on Golosov outweighed a loss of 0.020000 on Thorpe. The Golosov event contains just one binary menu. The leading order gave four correct decisions, three errors and one tie on that menu.

Both target teams have appeared in earlier archive analyses. The Golosov result becomes an available reference before the Thorpe event. The two events share earlier material, and all prefixes reuse their targets. These are two retrospective histories of known measurements. Their dates describe publication chronology, with no assumption that the current database releases or adjudications existed on those dates.

## Audit of the measured comparisons

[Thorpe, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11348715/#tab1) reports the following values in the log apparent permeability column.

| Menu | First option, mean ± SD | Second option, mean ± SD | Absolute gap |
|---|---|---|---:|
| 1.4 | 1.2, −5.31 ± 0.03 | 1.3, −5.94 ± 0.02 | 0.63 |
| 4.5 | 4.3, −5.39 ± 0.03 | 4.4, −5.68 ± 0.04 | 0.29 |
| 5.5 | 5.3, −5.42 ± 0.04 | 5.4, −5.40 ± 0.05 | 0.02 |

The last gap is smaller than either reported SD. The separate percent diffusion column gives the reverse ordering for that pair. We use the log column consistently and score its printed means. The figures alone do not give a sampling distribution for the paired difference.

The archived structure audit records two symmetry-equivalent atom indices for 1.2 from 1.4. The project's orbit check requires matching kernels and shell features for equivalent anchors. The same article also permits four inferred parents for the single measured pair 4.2/5.2. The scored inventory contains the three menus above. Those alternative interpretations of a single pair cannot add four independent measurements.

[Marelli, Table 1](https://doi.org/10.1002/chem.201501270) gives two mirrored comparisons with opposite 0.1-unit gaps at reported precision. They occupy the first two leading slots in all three calendar orders. They count as two stereospecific backbones, one connectivity and one team. Under a connectivity-only constraint, the pre-Golosov bank would supply seven distinct backbones.

## Reproduction

From B_PAMPA, use the dependencies and six pinned source files listed in EXTERNAL_VALIDATION.md. The first command reads the original calendar orders and scores. The second constructs the first-appearance orders and then scores them. Both require assertions.

~~~sh
python scripts/calendar_margins.py --out runs/margins
python scripts/publication_replay.py --out runs/events
~~~

The calendar output consists of ten query-by-cutoff rows in calendar_span.csv and 240 policy-by-prefix rows in calendar_margins.csv. The publication output contains eligibility.csv for all eleven events, orders.csv for all 48 reference slots, panels.csv for the 128 menu scores, teams.csv and means.csv.
