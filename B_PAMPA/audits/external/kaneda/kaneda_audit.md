# Why the Kaneda pair must be excluded

CycPeptMPDB records 2287 and 2288 carry the reported permeabilities for compounds 15 and 16 on the graphs of compounds 16 and 17. Removing this menu from both references and queries preserves the requirement for measured positional alternatives. Reassigning the numbers alone cannot restore the menu.

[Kaneda et al., ACS Med. Chem. Lett. 2018, 9, 365–369](https://doi.org/10.1021/acsmedchemlett.8b00028) identify the substitutions and ring sizes in the [text accompanying Figure 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC5900340/#fig4). The [supporting information](https://doi.org/10.1021/acsmedchemlett.8b00028.s001) specifies the Gly4 and D-Phe3 analogues on S10–S11 and the mass assignment of 15 on S18. Table S1 on S6 reports the PAMPA column in units of 10⁻⁶ cm/s. Figure 5 and S19 identify a single pH 7.4 PAMPA system using a Corning Gentest pre-coated plate through the Drug Discovery Initiative at the University of Tokyo.

| Author ID | Structural evidence relative to 1a | Neutral formula from sodium adduct | PAMPA (10⁻⁶ cm/s) | log10(cm/s) |
|---|---|---|---:|---:|
| 15 | N-methyl-β-alanine at position 4, 27-membered ring | C47H75N5O10 | 12.4 | −4.90658 |
| 16 | Gly4, 26-membered ring | C45H71N5O10 | 3.8 | −5.42022 |
| 17 | D-Phe3, 26-membered ring | C45H71N5O10 | absent from S1 | unavailable |

The mirror gives −4.91 for “compound.15” (2287) and −5.42 for “compound.16” (2288), consistent with log10 of the printed numerical values minus six. Both graphs are 26-membered C45H71N5O10. At residues 3 and 4, record 2287 has a substituted nitrogen followed by NH, matching 16. Record 2288 has NH followed by a substituted nitrogen, matching 17. The 0.51364 log-unit difference compares a ring expansion with a Gly4 analogue. The intended 16 versus 17 comparison has no reported second permeability.

## Reproduction

Run `python audit_kaneda.py data/raw/litefold_pampa.jsonl` with the script path adjusted to its location. It requires RDKit and Poppler pdftotext. An optional `--pdf` argument accepts the original [ACS Figshare file 10728775](https://ndownloader.figshare.com/files/10728775).

| Input | SHA-256 |
|---|---|
| ACS supplementary PDF | `b0cc5606552c6a22b59bc0cd6a379bb43d7b7d99c5632a385ef4d32f0d7f46c5` |
| PAMPA mirror JSONL | `af478487cffd11d79d0554662fccff40d4bdba9377d70d9ea6087a46db33db20` |
