# Public physicochemical property data

The acquisition date was 15 December 2026. The two CSV files retain the original bytes. The SHA-256 digests refer to these exact files, before any eligibility, grouping, splitting or transformation. Both downloads were repeated and their digests checked. Neither the acquisition script nor the optional metadata audit calculates any model score or label statistic.

| File | Records | Identifier | Structure | Outcome |
|---|---:|---|---|---|
| raw/AqSolDB.csv | 9,982 | ID | SMILES | Solubility, aqueous log S in molar units |
| raw/Lipophilicity.csv | 4,200 | CMPD_CHEMBLID | smiles | exp, octan-1-ol/water log D at pH 7.4 |

## Aqueous solubility

Sorkun MC, Khetan A, Er S. [AqSolDB, a curated reference set of aqueous solubility and 2D descriptors for a diverse set of compounds](https://doi.org/10.1038/s41597-019-0151-1). *Scientific Data* 6, 143 (2019). See [Table 2 and the curation method](https://pmc.ncbi.nlm.nih.gov/articles/PMC6687799/).

The file was retrieved as [results/data_curated.csv](https://raw.githubusercontent.com/mcsorkun/AqSolDB/8e02b548fd9a78778ff89a5aa9a460d1a289cc3a/results/data_curated.csv) from the [authors' repository](https://github.com/mcsorkun/AqSolDB/tree/8e02b548fd9a78778ff89a5aa9a460d1a289cc3a) at commit 8e02b548fd9a78778ff89a5aa9a460d1a289cc3a. The repository MIT notice is retained in LICENSE_AqSolDB.txt. The [Harvard Dataverse deposit](https://doi.org/10.7910/DVN/OVHAW8) declares [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) in its [DataCite record](https://api.datacite.org/dois/10.7910/DVN/OVHAW8). The file pinned here is the authors' GitHub distribution. We did not compare its bytes to the Dataverse export.

The authors curated measurements from nine sources and selected a value for compounds occurring more than once. A higher log S means greater solubility. Conditions and source protocols vary. The field Group describes measurement reliability. Group, SD and Occurrences carry information about the observations and should be excluded from structural predictors and candidate definitions. MolLogP is a calculated descriptor. The experimental label in this file is Solubility.

## Lipophilicity

The [DeepChem MoleculeNet CSV](https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/Lipophilicity.csv) is the benchmark input. See the [DeepChem data loader and field definitions](https://github.com/deepchem/deepchem/blob/master/deepchem/molnet/load_function/lipo_datasets.py) and Wu Z et al. [MoleculeNet, a benchmark for molecular machine learning](https://doi.org/10.1039/C7SC02664A). *Chemical Science* 9, 513–530 (2018).

AstraZeneca deposited the physicochemical data as [CHEMBL3301361](https://doi.org/10.6019/CHEMBL3301361). The [assay CHEMBL3301363](https://www.ebi.ac.uk/chembl/explore/assay/CHEMBL3301363) reports octan-1-ol/water distribution at pH 7.4 by the shake-flask method. A larger log D indicates stronger partitioning into the organic phase. Any ranking direction is a study preference. [ChEMBL](https://www.ebi.ac.uk/chembl/) supplies its data under [CC BY-SA 3.0 Unported](https://creativecommons.org/licenses/by-sa/3.0/). Keep this attribution and license with the ChEMBL-derived data and their adaptations. The raw benchmark CSV is unchanged.

The audit of [ChEMBL 37 assay metadata](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL3301363.json) found 4,200 LogD7.4 activity records. Of the 4,200 unique benchmark IDs, 4,180 match current assay molecule IDs directly. We have not resolved the other 20 identifiers. Both relation fields are empty in the ChEMBL records. The benchmark uses the supplied numbers without asserting that all source measurements are uncensored. This metadata comparison does not change eligibility or replace benchmark structures or outcomes.

## Reproducing the downloads

Run the following from this directory with Python 3.9 or newer. Only standard-library modules are needed.

- Run `python fetch.py` to obtain missing files and check existing ones without overwriting them.
- Run `python fetch.py --offline` to check local hashes, column names and record counts only.
- Run `python fetch.py --dir fresh` for a second copy in a new directory.
- Run `python check_az.py` to repeat the optional online ChEMBL identifier and metadata comparison while version 37 is available. This check requests no activity values. It is independent of the model evaluation.
- The original hashes are embedded in fetch.py and listed in SOURCES.sha256.

The acquisition scripts preserve original row order. Data preprocessing and scoring are separate steps in the accompanying analysis.
