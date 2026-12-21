# MoleculeACE EC50 data provenance

## Retrieval and checks

Run `python -B fetch_ec50.py` with the accompanying `benchmark_tree.json`, `ec50_manifest.tsv` and `ec50_SHA256SUMS.txt`. Python's standard library is sufficient. The default destination `raw/` here holds unmodified copies of the **current curated** CSVs downloaded from the [benchmark directory](https://github.com/molML/MoleculeACE/tree/7e6de0bd2968c56589c580f2a397f01c531ede26/MoleculeACE/Data/benchmark_data) at commit `7e6de0bd2968c56589c580f2a397f01c531ede26`. The files originated directly in that directory. The upstream subfolder also named `raw` contains earlier processing inputs and is excluded.

The [repository tree](https://api.github.com/repos/molML/MoleculeACE/git/trees/7e6de0bd2968c56589c580f2a397f01c531ede26?recursive=1) was complete. The included JSON records the paths, byte lengths and Git blob IDs of all files immediately under the benchmark directory. Only two endpoint types occur among the 30 current tables, 23 Ki and seven EC50. The upstream historical and raw subdirectories each contain another version of the same 30 tasks. Other CSVs contain metadata and prior benchmark results. The downloader selects all seven EC50 files by name, checks Git SHA-1 and byte length, then checks the existing SHA-256 manifest and row counts. It reads header names and counts records without interpreting score values. For a separate local integrity check use `sha256sum -c ec50_SHA256SUMS.txt` from this directory.

## Population and scores

The [source target metadata](https://github.com/molML/MoleculeACE/blob/7e6de0bd2968c56589c580f2a397f01c531ede26/MoleculeACE/Data/benchmark_data/metadata/datasets.csv) identify three G protein-coupled receptor (GPCR) and four nuclear receptor (NR) tasks. Counts below refer to rows before study-specific eligibility checks.

| Target ID | Target | Class | Rows |
|---|---|---|---:|
| CHEMBL2047 | Farnesoid X receptor | NR | 631 |
| CHEMBL218 | Cannabinoid receptor 1 | GPCR | 1,031 |
| CHEMBL235 | Peroxisome proliferator-activated receptor gamma | NR | 2,349 |
| CHEMBL237 | Kappa opioid receptor | GPCR | 955 |
| CHEMBL239 | Peroxisome proliferator-activated receptor alpha | NR | 1,721 |
| CHEMBL3979 | Peroxisome proliferator-activated receptor delta | NR | 1,125 |
| CHEMBL4616 | Ghrelin receptor | GPCR | 682 |
| Total | | | 8,494 |

Use the `smiles` column for the molecular graph. The `y [pEC50/pKi]` field is pEC50 in these seven tables, with a larger value indicating a smaller EC50. It uses the negative base-10 logarithm of the molar concentration. The original `y` field has a different numerical origin. Keep the source's outcome-derived activity-cliff flag and the supplier split out of a structure-only partition.

CHEMBL237 also occurs in the Ki task set. The EC50 tables represent a new response type in the same benchmark. They are not seven previously unseen targets. The literature-derived measurements may span protocols and source documents. The data do not establish cross-laboratory transfer, exact source-level repeatability or prospective blinding. The upstream [retrieval code](https://github.com/molML/MoleculeACE/blob/7e6de0bd2968c56589c580f2a397f01c531ede26/MoleculeACE/benchmark/data_fetching/fetch_chembl.py) defaults to equality relations. The final CSVs do not provide all original per-measurement qualifiers for an independent censoring audit.

## Attribution and terms

- van Tilborg D, Alenicheva A, Grisoni F. [Exposing the Limitations of Molecular Machine Learning with Activity Cliffs](https://doi.org/10.1021/acs.jcim.2c01073) and [correction](https://doi.org/10.1021/acs.jcim.3c01576). The correction addresses cliff labeling and benchmark partitions.
- [MoleculeACE](https://github.com/molML/MoleculeACE) software is released under the [MIT licence](https://github.com/molML/MoleculeACE/blob/7e6de0bd2968c56589c580f2a397f01c531ede26/LICENCE), retained in `MoleculeACE_LICENCE`.
- Measurements derive from [ChEMBL](https://www.ebi.ac.uk/chembldb/), release 29. The database specifies [Creative Commons Attribution–ShareAlike 3.0 Unported](https://creativecommons.org/licenses/by-sa/3.0/). Credit both providers, identify changes and observe the applicable terms for adapted datasets. The raw downloads can be reconstructed from the supplied manifest.
