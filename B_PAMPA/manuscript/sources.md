# Literature and evidence map

The keys match the BibTeX entries. The links identify the source of each claim. The two preprints are cited by version. Three conference records use official proceedings links in lieu of unverified DOIs.

## Assays and data provenance

| Key | Record | Evidence used |
| --- | --- | --- |
| white2011 | [Figure 5d and adjacent text](https://pmc.ncbi.nlm.nih.gov/articles/PMC3210067/) | Equal methyl counts can coexist with different PAMPA results across regioisomers and stereoisomers. The plotted percent transported is a different endpoint from log apparent permeability. |
| li2023 | [Database paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10091415/) | The compilation covers multiple sources and assay types. Its reported total of 7,334 cyclic peptides covers all assay types. The reference list identifies the versioned Townsend preprint. |
| townsend2020 | [ChemRxiv v1](https://doi.org/10.26434/chemrxiv.13335941.v1) | The title page, abstract and PAMPA results identify the investigators and the hexa- and heptapeptide series. |
| kelly2021 | [PubMed record and abstract](https://pubmed.ncbi.nlm.nih.gov/33381960/) | The lariat series shares Townsend, Naylor, Pye, Schwochert and Lokey with the preceding work. This overlap warrants separate reporting of publication and laboratory separation. |
| thorpe2024 | [Figure 2 and Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11348715/) | Related panels in the same study. The table distinguishes diffusion percentage and log apparent permeability. Multiple reconstructed choices can share a paper and structural context. |

## Representations and edit ranking

| Key | Record | Evidence used |
| --- | --- | --- |
| rogers2010 | [PubMed record](https://pubmed.ncbi.nlm.nih.gov/20426451/) | Atom-centred circular features. The implementation and settings for any benchmark should be recorded separately. |
| qian2026 | [CycDelta preprint v1](https://www.biorxiv.org/content/10.64898/2026.09.18.752569v1) | Direct prediction of within-source permeability differences using a multimodal residue graph. This is prior work on the prediction target. |
| yu2026 | [Published article](https://doi.org/10.1186/s13321-026-01311-5) | The ncAA-Scan evaluation ranks single edits within scaffolds. A refitted model on frozen features has its own evaluation protocol. |
| chen2026 | [Published article](https://doi.org/10.1186/s13321-026-01315-1) | The random-split regression comparison and within-family ranking comparison answer different questions. The latter shows no clear average gain for the site-conditioned summary. |

## Measurement allocation and decision value

| Key | Record | Evidence used |
| --- | --- | --- |
| huan2024 | [Acta Numerica survey](https://doi.org/10.1017/S0962492924000023) | Design criteria including the determinant of information and their statistical objectives. |
| guo2019 | [SIAM proceedings](https://epubs.siam.org/doi/10.1137/1.9781611975673.49) | Greedy D-optimal experimental design for pairwise comparison labels. Here a measured numerical difference also carries magnitude. |
| xu2019 | [PubMed record](https://pubmed.ncbi.nlm.nih.gov/31613620/) | Allocates measurement cost to individual values and pairwise differences using A-, E- and D-optimality. The measurement network permits shared endpoints. |
| fiez2019 | [NeurIPS proceedings](https://proceedings.neurips.cc/paper/2019/hash/8ba6c657b03fc7c8dd4dff8e45defcd2-Abstract.html) | Measurement and decision sets may differ. The paper studies sequential pure exploration. |
| camilleri2021 | [ICML proceedings](https://proceedings.mlr.press/v139/camilleri21a.html) | Extends experimental design for pure exploration to high-dimensional and kernel spaces with discrete allocations. |
| frazier2009 | [INFORMS article](https://pubsonline.informs.org/doi/10.1287/ijoc.1080.0314) | Expected benefit of measurement for a best-choice decision under correlated Gaussian beliefs. |
| wu2016 | [NeurIPS proceedings](https://papers.nips.cc/paper_files/paper/2016/hash/18d10dc6e666eab6de9215ae5b3d54df-Abstract.html) | Extends knowledge-gradient methods to batches. |
| ding2022 | [Naval Research Logistics article](https://onlinelibrary.wiley.com/doi/10.1002/nav.22028) | Integrated knowledge gradient for choices conditional on covariates. A shared measurement serving many decisions has precedent. |
| huang2024 | [NeurIPS proceedings and DOI](https://proceedings.neurips.cc/paper_files/paper/2024/hash/c59f05d7ab3638b138cc61f32e1a7cd1-Abstract-Conference.html) | Bayesian experimental design driven by the utility of downstream decisions. |

## Interpreting comparisons

The method-specific question is whether a shared, restricted set of observed differences reduces the measured shortfall across parent-specific choices. To attribute a change in shortfall to the allocation, hold the candidate pool, budget, kernel and scoring rule fixed. To attribute it to the scoring rule, replay exactly the same purchases. A split by publication, a split by research group and a split by chemical family each test a distinct source of dependence. A claim of independent validation requires checking the actual records and the provenance of all models used for selection.
