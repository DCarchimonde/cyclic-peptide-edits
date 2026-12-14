# Audit of public PAMPA releases

The June 2026 [NPMMP download](https://swemacrocycledb.com/download/) contains 198 rows with no exact structural match in the two prior archives. Only one multi-site group includes any of those rows. It recovers [Thorpe et al. (2024)](https://doi.org/10.1039/d4sc02758b), a study already examined by this project. No new group qualifies for independent evaluation.

| Public table | Rows | Rows unmatched in either prior archive | Multi-site groups involving an unmatched structure |
|---|---:|---:|---:|
| NPMMP file bundled with AIO | 3,878 | 91 | 1, Thorpe |
| NPMMP, June 2026 | 3,985 | 198 | 1, Thorpe |
| AIO processed PAMPA | 10,108 | 51 | 0 within the NPMMP source |

The first two tables are successive releases and share records. The [AIO archive](https://doi.org/10.5281/zenodo.23486930) accompanies [Wen et al.](https://doi.org/10.64898/2026.11.18.767182). Its processed PAMPA file marks 6,716 rows as CycPeptMPDB and 3,392 as NPMMP. All 51 unmatched rows belong to the latter source. Checking the bundled source table separately recovers the older Thorpe group lost during processing.

## Which structures were counted

The references are the 7,298 rows of the [pinned LiteFold CycPeptMPDB PAMPA table](https://huggingface.co/datasets/LiteFold/CycPepMPDB/tree/0a897997d32c66c1570490d77b15ffbc4abf3410/tables) and the 3,767 rows of the [March 2025 NPMMP GitHub release](https://github.com/Macrocycle-Cell-Permeability/NPMMP-DB/blob/d6ef4dcaea859b33353048885dab4599de34e541/Data/csv/PAMPA.csv). A row is unmatched if its canonical isomeric SMILES occurs in neither reference. This measures representation overlap. It cannot by itself establish independent experiments.

Within each NPMMP publication, source, endpoint and unit, the check groups distinct products sharing a common parent after reversible removal of one backbone N-methyl group. Each bond from the amide carbonyl through the nitrogen and alpha carbon to the next carbonyl must lie in the same ring of at least nine atoms. An explicit group requires the observed parent and at least two distinct sites. An inferred group lacks a parent record. The screen uses no numerical response values. The accompanying CSV separates records by provenance and reports candidate groups involving an unmatched product or observed parent.

The project stereochemistry check excludes 2,334 rows in the June release. A separate diagnostic drops stereochemistry, pools all publications and endpoints, and allows unspecified centers. This deliberately permissive search still returns only one explicit group involving unmatched rows, with no additional inferred groups. These pooled structures never enter scoring.

## A misleading three-way match

The [Williams-Noonan et al. table](https://github.com/masterwhook/membrane-permeability-predictions/blob/cd5726cee48297fd785629ecfd2cc4a0968152fc/data/Combined_Data_Set_1-4.csv) combines assays. We checked whether its PAMPA field was populated. Among the six explicit groups, only Set 1 compound 2 and variants 3, 8 and 9 had no exact reference match anywhere in the group. Yet Set 1 compounds 1–9 all match the same-numbered [Barlow et al. (2020)](https://doi.org/10.1021/acschembio.0c00218) entries by connectivity and all nine differ in stereochemical representation. The [2022 modeling study](https://doi.org/10.1021/acs.jcim.2c00809) does not establish a separate experiment for these compounds. The group is excluded as unresolved reuse.

## Reproduction

From the B_PAMPA directory run

```bash
python scripts/public_source_recheck.py --download
```

The script verifies SHA-256 before parsing. If the live NPMMP file changes, supply the June 2026 copy as `cache/public_source_recheck/swe.csv`. Local inputs take precedence. See `public_source_status.json` for URLs, hashes, software version and counts. This report contains no assay values or raw structures.
