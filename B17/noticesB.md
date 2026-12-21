## OpenADMET–ExpansionRx and Biogen validation inputs

The paths below are relative to the analysis archive. V denotes either `research/initial/Validation` or `research/extension/R13/Validation`. Repeated copies serve different analysis scripts and do not represent independent observations.

### OpenADMET–ExpansionRx

Credit to J. Ainsley, A. Good, E. Bourque, L. Vogeti, R. Skerlj, T. Wang, M. Ledeboer, W. P. Walters, M. Castellanos and H. MacDermott-Opeskin, Expansion Therapeutics and OpenADMET. *OpenADMET-ExpansionRx blind challenge data* (2026), [full release](https://doi.org/10.5281/zenodo.21504733). The analysis used the [OpenADMET model-ready split](https://doi.org/10.57967/hf/9687), [revision 6b898ccc43d10d25b230fb09e22a6e30c30022b5](https://huggingface.co/datasets/openadmet/openadmet-expansionrx-challenge-data/blob/6b898ccc43d10d25b230fb09e22a6e30c30022b5/README.md), licensed under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).

Local source filenames map `expansion_data_train.csv` to `V/raw/train.csv` and `expansion_data_test.csv` to `V/raw/test.csv`. The authors selected eligible records, removed duplicates and historical overlaps, grouped compounds by scaffold, transformed five endpoint scores using the inverse hyperbolic sine with the preference signs specified in V/PROTOCOL.md, and computed forecasts, recommendations and performance measures. The challenge labels were public at the time of this retrospective comparison. No endorsement by the data providers is implied.

### Biogen public panel

C. Fang, Y. Wang, R. Grater, S. Kapadnis, C. Black, P. Trapa and S. Sciabola. *Prospective Validation of Machine Learning Algorithms for Absorption, Distribution, Metabolism, and Excretion Prediction: An Industrial Perspective*. J. Chem. Inf. Model. 2023, 63, 3263–3274. [Article](https://doi.org/10.1021/acs.jcim.3c00160) · [Repository and dataset information](https://github.com/molecularinformatics/Computational-ADME/tree/b00df003de117ce9e5b381afd886095c5f2af2d5) · [Original CSV](https://raw.githubusercontent.com/molecularinformatics/Computational-ADME/b00df003de117ce9e5b381afd886095c5f2af2d5/ADME_public_set_3521.csv).

The public panel contains 3,521 commercially sourced compounds. Three logged endpoints were filtered and grouped by scaffold for retrospective modeling. Preference signs were applied in the analysis. The private prospective studies were not used. For local reconstruction, obtain the source file as `V/raw/biogen.csv`. The repository's MIT notice, Copyright (c) 2020 molecularinformatics, is reproduced in `V/discovery/LICENSE`. The repository notice covers software and associated documentation. We do not claim a separate license for redistribution of the underlying database. Obtain the original CSV directly from its provider.

### File integrity

The retrieval scripts in `V/src/sources.py` check the following SHA-256 values for source files.

| Local file | SHA-256 |
| --- | --- |
| train.csv | `c5214ad8c8a4d7d4d09082fcce24fe16c97a980a1e0873b91b8c8e474b79f6e4` |
| test.csv | `e21c0ef19795317216287e924e00ca3ef9388b7032a7fa4c7f27e2580372c85e` |
| biogen.csv | `2cfabc2667740c224487876c33b23124159ef43294e0f9e4d926cb6276c95a3b` |
