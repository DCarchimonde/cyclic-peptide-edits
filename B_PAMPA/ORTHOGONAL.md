# Cell-based permeability data and the eight-pair design

No single screened cell-assay study supports eight binary support panels and a query on another backbone. The three endpoints were screened separately. No numerical outcome entered selection or scoring.

| Assay | CycPeptMPDB assay rows | NPMMPD Papp rows | Distinct panel signatures | Distinct backbones | Most binary backbones in one group |
|---|---:|---:|---:|---:|---:|
| Caco-2 | 1,332 | 1,245 | 18 | 15 | 4 |
| MDCK | 64 | 405 | 1 | 1 | 1 |
| RRCK | 186 | 4 | 0 | 0 | 0 |

The table counts distinct structural signatures within each assay. A signature contains the inferred parent and its set of observed positional variants. Each pair shares a parent after removing one amide N-methyl from each variant at different sites. The edited amide and its two adjacent backbone bonds must share a macrocycle of at least nine atoms. The parent may be unmeasured. A backbone is the stereospecified graph after removing all matched methyl groups. These counts give an upper bound before checking protocols, censoring or missing quantitative values.

For CycPeptMPDB, each source and assay form a separate group. For NPMMPD, groups also separate reported endpoints, standardized endpoints and units, including direction and inhibitor status. Efflux ratios are excluded. The two [Le Roux](https://doi.org/10.1021/acs.jmedchem.0c00013) Caco-2 panels occur twice across the archives and contribute once each. The sole MDCK panel is from Kelly.

Only four Caco-2 backbones are absent from the 7,298-row PAMPA reference. They all come from [Hewitt et al.](https://doi.org/10.1021/ja508766b), whose authors include Cameron Pye and R. Scott Lokey, coauthors on both development studies. None of the four parents is measured for Caco-2 in the archive. All four backbones match PAMPA after stereochemistry is removed. In the [original supplement](https://doi.org/10.1021/ja508766b.s001), Table S8 on page S65 contains the same 18 compound IDs as the database. Figure S4 on page S64 gives aggregate PAMPA hit counts for mixtures. It supplies no compound-level PAMPA lookup for these pairs.

## Duplicate and coverage checks

The [PepADMET snapshot](https://github.com/Chemit797/PepADMET-Dataset/tree/b353216c2896f079321483ca5da09fe599c7bb6a) contains a byte-identical copy of the [8,466-row CycPeptMPDB archive](https://zenodo.org/records/23486930). All PepLand source–SMILES pairs with a populated assay are already present under the same assay, including 606 Caco-2, 38 MDCK, 161 RRCK and 6,869 PAMPA pairs. The unified 1,311-row Caco-2 file adds no new SMILES.

The historical [NPMMP-DB](https://github.com/Macrocycle-Cell-Permeability/NPMMP-DB/tree/d6ef4dcaea859b33353048885dab4599de34e541/Data/csv) source, citation, endpoint, standardized endpoint, unit and SMILES tuples for these Papp assays all reappear in the [current release](https://swemacrocycledb.com/download/). A repeat screen using the archive's standardized structures and a separate sensitivity check with stereochemistry ignored both return only the same two Le Roux panels.

Four original supplements have zero eligible panels even when every structure in each individual file is included, regardless of whether that compound has an assay result. The files were [Koch](https://doi.org/10.1021/acs.jmedchem.4c01956.s003) with 24 rows, [Bockus](https://doi.org/10.1021/acs.jmedchem.5c00253.s002) with 34, [Openy](https://doi.org/10.1021/acs.jmedchem.5c01901.s002) with 40 and [Tyagi](https://doi.org/10.1021/acs.jmedchem.6c00830.s001) with 30.

The 54-member polyalanine library reported by [Ovadia](https://doi.org/10.1021/mp1003306) and discussed by [Beck](https://doi.org/10.1021/ja303200d) varies methyl positions on one stereochemical template. Pages 483 and 485 report undetected transport for the subset tested by PAMPA. Table 1 reports the markers alone. See [the full-text review](audits/external/literature/README.md). This literature lead cannot provide distinct support and query backbones and is excluded from the counts.

## Reproduction

Run from the B_PAMPA directory with Python, RDKit and Poppler's pdftotext available. The script verifies input hashes and downloads missing files into the selected cache. The 6,941 PAMPA rows tagged version 1.0 reproduce the exact multiset of source and SMILES pairs in the processed reference. The script checks its digest. Pass `--prior data/processed/pampa.csv` to repeat the comparison against a local copy.

```sh
python scripts/orthogonal_screen.py --cache cache/orthogonal --out results/orthogonal
```

The summary records source URLs, hashes, software version, primary file checks and archive overlap. The two CSVs report group counts and the structural IDs of matched panels. Overlap columns count matching options per panel. Development covers Townsend and Kelly. Prior covers the 6,941-row table. Current covers the 7,298 populated PAMPA rows in the 8,466-row release. A flat match ignores stereochemistry.
