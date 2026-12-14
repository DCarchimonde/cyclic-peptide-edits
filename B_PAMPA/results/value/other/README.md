# Alternate permeability endpoints and the shared-backbone check

No screened candidate meets both requirements of a new author group and a backbone distinct from prior PAMPA records. [The review queue](results/needs_review.csv) is empty. No quantitative endpoint was extracted for evaluation. A review of Inayoshi et al. below corrects a previous description of that study.

## Scope and frozen outputs

The [inventory](results/candidate_inventory.csv) is an upper bound before protocol, censoring and quality checks. It groups two or more distinct positional variants by an observed or inferred parent. Removing exactly one backbone N-methyl from each variant must give the same stereospecified parent at distinct N sites. The edited bonds must lie in the same macrocycle. We use the project's reversible graph checks. The connectivity control removes all matched methyls and stereochemistry and compares against the PAMPA rows of CycPeptMPDB, SWE and historical NPMMP. The screen does not rank products or impute labels.

| Source | Screen | Candidate parent groups |
|---|---|---:|
| CycPeptMPDB | Nonempty assay fields only, separate Caco-2, MDCK, RRCK and report | 19 |
| SWE macrocycles | Separate sources, assays, directions, units and other endpoint labels | 2 |
| Historical NPMMP Others | Papp rows, same grouping | 0 |
| Five ACS supplements | Whole-file structural upper bound, including records that may lack assays | 0 |
| Ovadia Fig. 2 | Structural transcription, one Caco-2 series | 51 |

The two SWE panels duplicate Le Roux. The 19 archive panels include 18 Caco-2 and one MDCK. Four Caco-2 backbones from [Hewitt et al.](https://doi.org/10.1021/ja508766b) link to the development authors through Lokey and Pye. The remaining archive sources already appear in the existing author inventory. The SWE screen additionally allows the literal label “Pabb” as a possible source typo. The five supplemental files cover 156 rows, including all 40 in the [PEGASUS MDCK file](https://doi.org/10.1021/acs.jmedchem.5c01836.s002). [Input addresses, hashes and per-file counts](results/freeze.json) accompany the outputs.

## What Ovadia adds

[Ovadia et al.](https://doi.org/10.1021/mp1003306) present a template in Fig. 1 and 54 numbered structures in Fig. 2. Starting at the D-alanine at upper left and following the backbone clockwise fixes a common numbering. The [structure table](results/ovadia_structure_queries.csv) records the 154 parent–variant relationships for 51 possible parents. Of these, 43 parents are themselves drawn. The 18 binary, 22 ternary, 4 four-option, 6 five-option and 1 six-option groups reuse the same 54 variants on **one** stereospecific backbone.

The backbone ID `bb_6644c5294333833b78` matches [Marelli et al.](https://doi.org/10.1002/chem.201501270). Ovadia compounds 11 and 10 match archive records 1019 and 1021 respectively as complete stereochemical graphs. Ovadia and Marelli share Horst Kessler. Ovadia and [Ghosh](https://doi.org/10.1038/s41467-023-41748-y) share Jayanta Chatterjee. In an enlarged author network the Ovadia paper thus also connects the latter two reports. The PAMPA-only author inventory does not include this paper.

The panels are usable as an outcome-free archive for possible **within-backbone Caco-2 sensitivity analysis**. Before any separate scoring step, freeze a model and query rule, exclude the entire matching backbone and linked authors from any reference set, specify how to handle missing or indistinguishable plotted values, and record the prediction hash. An independent reader could then recover available Caco-2 figure values with uncertainty from Fig. 3 and join by printed compound ID. A pooled accuracy estimate treating the 51 overlapping choices as independent would be invalid. No such scores were calculated. This series has no quantified PAMPA sibling panel.

## Correction to the Inayoshi screen

[Inayoshi et al., 10.1002/anie.3948218](https://pmc.ncbi.nlm.nih.gov/articles/PMC13638126/) include **both linear oligomers and cyclic compounds**. The main oligo-NSA/NSG series has capped termini. Figure 6a compares MDM2in analogues differing at several positions. Figure 6b,d reports a PAMPA comparison of two cyclic cyclosporin derivatives, CsAA and CsAA-NSG. The two differ in Cα substitution and in the placement of alkyl substituents. Removing one amide methyl per alternative cannot restore a shared parent. There is no eligible site-choice panel. This refines the earlier “linear capped oligomers” entry without changing eligibility.

The [article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC13638126.1/PMC13638126.1.xml) snapshot SHA-256 was `d4dbca6ba5c7b666c6fbc38f6cf539b5078b943fb505a0f20bfe236c78a0a55d`. The [supporting information](https://pmc-oa-opendata.s3.amazonaws.com/PMC13638126.1/ANIE-65-e3948218-s001.pdf) snapshot SHA-256 was `47e62ad8a2e74b9f171e5017169ace0df1cb448efd14c822a2ed8cf09cef02d7`.

## Replay

Set PYTHONPATH to the project's B_PAMPA/scripts directory so that the established graph procedures and source pins can be imported. Run with a directory of the files named in freeze.json or add `--download` to retrieve missing files. If a live record differs from its recorded hash, use the original snapshot. The optional image check takes the original Ovadia PDF and reads only the structure diagram on page 481. It requires NumPy, Pillow and PyMuPDF. The main screen uses RDKit, as in the project.

```bash
python other_screen.py --inputs inputs --out replay
diff -r results replay
python verify_fig2.py mp1003306.pdf
```
