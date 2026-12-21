# Biogen public ADME measurements

## Provenance and scope

Fang C, Wang Y, Grater R, Kapadnis S, Black C, Trapa P, Sciabola S. Prospective Validation of Machine Learning Algorithms for Absorption, Distribution, Metabolism, and Excretion Prediction: An Industrial Perspective. J Chem Inf Model 63, 3263–3274 (2023). [DOI](https://doi.org/10.1021/acs.jcim.3c00160) · [PubMed 37216672](https://pubmed.ncbi.nlm.nih.gov/37216672/).

The [authors’ repository](https://github.com/molecularinformatics/Computational-ADME/tree/b00df003de117ce9e5b381afd886095c5f2af2d5) describes a released collection of 3,521 commercial compounds tested in internal in vitro assays. The 120 prospective in-house datasets discussed in the paper are a different resource. The public file supports retrospective evaluation. It supplies no new prospective observations for this study.

Raw source [ADME_public_set_3521.csv](https://raw.githubusercontent.com/molecularinformatics/Computational-ADME/b00df003de117ce9e5b381afd886095c5f2af2d5/ADME_public_set_3521.csv). SHA-256 2cfabc2667740c224487876c33b23124159ef43294e0f9e4d926cb6276c95a3b. Size 388,279 bytes. The CSV header identifies SMILES as the structure column. Six experimental columns correspond to log properties in the original units. The clearance fields refer to intrinsic clearance, the efflux ratio to MDR1-MDCK B-A/A-B, the solubility to mass concentration at pH 6.8 and the binding columns to percent unbound. In particular, the unbound measurements should not be interpreted as percent bound. For analyses on the supplied log scale there is no need to convert to molar concentration or to apply another logarithm.

The source provides one field per endpoint and molecule. A lexical check found only ordinary numerical tokens and missing entries, without explicit inequality markers or replicate-level records. Neither this representation nor the README establishes absence of censoring, reporting limits, substitution or rounding upstream. Their consequences cannot be identified from this inventory. Treat ties as equal reported scores and distinguish a reported maximum from a population optimum.

## Eligibility inventory

Inventory uses only structure, measurement availability and token format. Within each endpoint, remove disconnected structures, entries lacking carbon and every repeated non-isomeric canonical SMILES key. Group by nonempty Murcko scaffold from the remaining non-isomeric structure, retaining atom types. Sizes one and two supply training molecules and calibration groups, respectively. Sizes three through eight supply potential test groups. Larger groups are outside the inventory. The following counts precede any exclusions for overlap with other archives. Endpoints share a commercial compound library.

| Measurement | Present | Missing | Singletons | Pairs | Groups 3–8 | Products in those groups |
|---|---:|---:|---:|---:|---:|---:|
| Human microsome clearance | 3087 | 434 | 2420 | 172 | 56 | 223 |
| MDR1-MDCK efflux ratio | 2642 | 879 | 2124 | 145 | 41 | 157 |
| Solubility | 2173 | 1348 | 1718 | 119 | 41 | 160 |
| Human plasma unbound fraction | 194 | 3327 | 163 | 9 | 4 | 12 |
| Rat plasma unbound fraction | 168 | 3353 | 139 | 8 | 3 | 12 |
| Rat microsome clearance | 3054 | 467 | 2389 | 171 | 56 | 224 |

Run python -B biogen_manifest.py with mask.py alongside it to download and verify the public CSV, original README and LICENSE in a fresh biogen_source directory. Supply a cache directory as the first argument to reuse verified files. The reference inventory uses RDKit 2026.09.3.

## Source terms

The [README](https://github.com/molecularinformatics/Computational-ADME/blob/b00df003de117ce9e5b381afd886095c5f2af2d5/README.md) describes the intent to enrich public-domain ADME datasets. The [MIT notice](https://github.com/molecularinformatics/Computational-ADME/blob/b00df003de117ce9e5b381afd886095c5f2af2d5/LICENSE) covers software and associated documentation, and requires preservation of copyright and permission notices in copies or substantial portions of the Software. A separate database-specific license was not identified in these two files. The audit can be shared as original code, aggregate counts and a URL to the pinned source.
