# Data sources and provenance

## New public measurement tables

**OpenADMET and ExpansionRx.** [Challenge dataset and model-ready split](https://huggingface.co/datasets/openadmet/openadmet-expansionrx-challenge-data/blob/6b898ccc43d10d25b230fb09e22a6e30c30022b5/README.md), version 6b898ccc43d10d25b230fb09e22a6e30c30022b5. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The challenge had already released the labels. These analyses were not entries in that blind challenge.

**Fang C, Wang Y, Grater R, Kapadnis S, Black C, Trapa P, Sciabola S.** [Prospective Validation of Machine Learning Algorithms for Absorption, Distribution, Metabolism, and Excretion Prediction: An Industrial Perspective](https://doi.org/10.1021/acs.jcim.3c00160). J Chem Inf Model 2023, 63, 3263–3274. [Public panel](https://github.com/molecularinformatics/Computational-ADME/tree/b00df003de117ce9e5b381afd886095c5f2af2d5). See discovery/LICENSE for the MIT notice, copyright 2020 molecularinformatics. Only the commercial public set is used. None of their private prospective evaluations entered the present study.

Derived files contain canonical digests, row indices, ranks, fitted summaries, decisions, aggregate and group-level transformed outcomes. Structures were filtered, grouped and ranked. The reported score scale was changed as described in PROTOCOL.md. The raw tables are obtained separately. Original source licenses and attribution apply. No endorsement by either provider is implied.

## Retrieval

Run python -B src/sources.py or store the unmodified bytes at the paths below. Preserve line endings and any byte-order marks. The script checks SHA-256 even if it falls back from the pinned ExpansionRx revision to the live path. A mismatch stops analysis.

- [raw/train.csv](https://huggingface.co/datasets/openadmet/openadmet-expansionrx-challenge-data/resolve/6b898ccc43d10d25b230fb09e22a6e30c30022b5/expansion_data_train.csv)  
  SHA-256 c5214ad8c8a4d7d4d09082fcce24fe16c97a980a1e0873b91b8c8e474b79f6e4

- [raw/test.csv](https://huggingface.co/datasets/openadmet/openadmet-expansionrx-challenge-data/resolve/6b898ccc43d10d25b230fb09e22a6e30c30022b5/expansion_data_test.csv)  
  SHA-256 e21c0ef19795317216287e924e00ca3ef9388b7032a7fa4c7f27e2580372c85e

- [raw/biogen.csv](https://raw.githubusercontent.com/molecularinformatics/Computational-ADME/b00df003de117ce9e5b381afd886095c5f2af2d5/ADME_public_set_3521.csv)  
  SHA-256 2cfabc2667740c224487876c33b23124159ef43294e0f9e4d926cb6276c95a3b

## Other inputs

- The historical 27,163-key exclusion ledger is documented separately in overlap/README.md. Full rebuilding of that older ledger requires the prior studies and source caches. Frozen-ledger application and all analyses of the new evaluation are possible without them.
- The constructed game, solver tests and contamination enumerations contain synthetic scenarios only. They are never added to an experimental endpoint.
- Linked literature and priority comparisons are in prior/utility.md and prior/other.md. The search is targeted. The distinct algebraic ingredients have precedents and the review does not establish universal priority.
- Journal guidance was checked on 14 December 2026. Live links on the final page of the Chinese report point to the respective publisher guidelines. Recheck current rules before an actual submission.
