# Do generated distances improve positional choices?

This retrospective representation check retains the complete earlier [positional inventory](../../advance/positions/PROTOCOL.md) and the fixed [analysis plan](PROTOCOL.md). The earlier outcomes had been examined. No target measurements entered the regression or the construction of the new candidate lists. Choosing between two purchases and evaluating the recommendation use the same reported readings. These comparisons do not establish transfer to peptides or to a separate assay.

## Guide to the comparison

In the graph arm, an atom pair is characterized by the number of bonds on its shortest connecting path. In the spatial arm, an atom pair is characterized by its distance in a generated conformer. We kept the atom typing, fingerprint length, count transformation, training subset and regression penalty fixed. A distance in a generated conformer can change when the geometry is sampled again. Using only a single draw for fitting and evaluation tests the stability of the complete procedure.

- [SangsterLogP](https://doi.org/10.1038/s41597-026-07357-2) gives 378 groups and [AqSolDB](https://doi.org/10.1038/s41597-019-0151-1) gives 79. We replicated all baseline choices. The tasks share 172 test products, have distinct response scales and are fitted separately. AqSolDB retains the earlier exclusion of all 1,196 entries matching Delaney by connectivity.
- All 1,270 and 291 test entries had at least one generated conformer. Exactly four Sangster entries supplied one. No group used the fallback. Across training and testing for both tasks, 13,271 distinct connectivities yielded 11,827 double and 196 single embeddings, 40 embedding failures and 1,208 exclusions over 35 heavy atoms. The local feature cache is keyed by the SHA-256 of canonical non-isomeric SMILES. Training uses only the singleton responses of each property. Geometry is computed without reading outcomes. The two tasks have separate training counts because some identities recur.
- The main comparison tests the additional distance descriptor conditional on a radius-three Morgan fingerprint. The mean two-purchase changes in regret, spatial minus graph pairs, were −0.00148 and −0.00127. The [linked intervals](out/contrast.csv) both include zero. Spatial features alone lowered partitioning regret to 0.05000 from 0.07143 for graph pairs alone. The prior structural diversity rule obtained 0.04851. There is no consistent advantage over the original fingerprint or its common-subset control.
- The [stability check](out/stability.csv) refits one model using only the first geometry from each structure and another using only the second, reusing the first if necessary. The initial selections changed in 67 and nine groups. The unordered pairs changed in 85 and 11. These are changes in the entire fitting and prediction process. They do not measure uncertainty in the physical ensemble or assay.

## Decisions and outputs

The [orders](frozen/orders.csv) record two within-group zero-based product indices in descending predicted order separated by a dot. Read as text. The first index is the recommendation before any measurement. Index against the idx field of each group in the earlier frozen positional files. A reading of the first and second candidates allows the better measured choice. Their order is immaterial to that comparison. The [manifest](frozen/manifest.json) records the order hash, training counts and convergence checks.

| Column | Features and training |
|---|---|
| full | Morgan counts on every original singleton record |
| common | Morgan counts on the subset with a generated geometry |
| path / mean | Graph or averaged spatial atom pairs alone on the common subset |
| plus_path / plus_mean | Morgan combined with one of those two pair representations on the common subset |
| plus_draw1 / plus_draw2 | Morgan with a single geometry's spatial pair counts, common subset |

In the [summary](out/summary.csv), the pool named common refers to successfully embedded test groups. This coincides with all groups here. The method called common refers to training data. The tables report expected regret using measured outcomes directly. Resampling keeps predictions fixed and uses 10,000 draws of the 88 and 12 linked scaffold blocks. The [group losses](out/group.csv) are sufficient to reconstruct the means and paired contrasts. The intervals are descriptive.

## Reproduction

Use the [reference environment](../../REPLAY.md) with RDKit 2026.09.3 and LF line endings. Start in B_PAMPA.

~~~sh
python -B synthesis/general/struct/verify.py
bash synthesis/general/struct/replay.sh
~~~

The first command checks hashes, compares all baseline recommendations against the original frozen positional plans, verifies paired recommendations and reconstructs the summary statistics from the 7,312 stored losses. It requires only the Python standard library. It does not refit models or rerun resampling.

The second downloads the checksum-pinned original records, creates a fresh work directory, recalculates both geometry and topological features, fits predictions before evaluation and compares archived plans and scores byte for byte. To reuse local data, supply two arguments to that script, first a source cache containing Datasets.xlsx and aq_orig.csv, then a transfer cache containing esol. Geometry generation and floating-point fits can differ by build or platform. The per-structure pseudorandom seed uses the first seven hexadecimal digits of SHA-256 of the string struct-v1| followed by the connectivity key. Explicit hydrogens were used for [ETKDGv3](https://doi.org/10.1021/acs.jcim.0c00025) embedding. No extra geometry relaxation or energy weighting was used. The small number of conformers and removal of stereochemistry limit interpretation.
