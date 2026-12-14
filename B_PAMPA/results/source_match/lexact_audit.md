# Reconciling the L'Exact records after prediction lock

The [2023 journal record](https://pubmed.ncbi.nlm.nih.gov/37400050/) describes 56 new macrocycles. The [first author's doctoral thesis](https://hdl.handle.net/11143/20348) contains a manuscript with the same title and authors on PDF page 65. Supplementary Table 1 on PDF page 94, printed page 83, has 58 distinct ML identifiers. This set agrees exactly with the IDs attributed to the journal article in [NPMMP-DB](https://doi.org/10.6084/m9.figshare.26964259.v1). The agreement supports the database's source attribution. The report does not resolve which entries, if any, the authors excluded from the count of new syntheses. The thesis and database represent the same experiment.

## Audit trail

The audit uses the options file from commit 3a931e69d76bae15d8ff113fbf87c55ab5a3eaee. Records are numbered from one after the CSV header. Each of the 14 distinct selected structures is identified independently of the database's original ID and the response value. The procedure traces the existing molecular graph from the linker end shown in Figure 6, checks four S stereocentres, then uses the ordered side chains and N-substitution pattern to match exactly one table sequence. Both original and standardized graph strings must give the same identity. All 14 graph-derived IDs match. The source means and accompanying plus/minus figures agree exactly with the raw database strings. The standardized log values equal the negative of the table entries.

The six parent menus use three groups under the study's amide-specific grouping rule. These groups span two underlying residue orders. ML49 retains the methyl on its non-amide linker nitrogen under that rule and shares its residue order with ML06. The six menus share measurements and come from a single external study.

## Figures and measurement limits

PDF page numbers include the cover. Supplementary Figure 1A on page 95 shows ML06 and ML46 through ML55. Its rasterized bar heights agree with the table within 0.019 log units. Figure 3 on page 76 covers ML03 and ML06. Figure 5 on page 78 covers the same eleven selected IDs as Supplementary Figure 1A. Their centre-line readings agree within 0.004 and 0.006, respectively. The estimates in the CSV are graphical checks only. Values are stored to three decimals for auditing pixel and vector extraction.

Figure 6 on page 79 gives a different summary for the three records in the ML03 menu. The source scale is negative log permeability.

| ML identifier | Supplementary Table 1 | Figure 6 | Figure minus table mean |
| --- | ---: | ---: | ---: |
| ML03 | 7.74 ± 0.46 | 7.59 ± 0.2 | −0.15 |
| ML42 | 6.47 ± 0.02 | 6.47 ± 0.1 | 0.00 |
| ML43 | 7.53 ± 0.12 | 7.52 ± 0.1 | −0.01 |

The table provides one common source across all 14 records, consistent with the frozen database endpoint. Substituting all Figure 6 means leaves the order of its two candidates unchanged and changes their gap from 1.06 to 1.05 log units. The parent cancels in first-choice regret. The source of the discrepancy is unknown.

The methods and captions on pages 73, 75, 76, 78, 79 and 103 describe the PAMPA measurements. Figures 3, 5 and 6 report three runs in triplicate. The floating bars in Figures 3 and 5 span the minimum and maximum. The table does not define the accompanying plus/minus figure, so the CSV preserves it without assigning an uncertainty model. No inequality or censoring flag appears for any of the 14 records. The thesis methods and table do not identify a numerical PAMPA detection limit. The horizontal guide in Supplementary Figure 1A supplies no such identification.

## Reproduction

Obtain the [author's thesis PDF](https://usherbrooke.scholaris.ca/server/api/core/bitstreams/90ef1b64-e206-4fda-a0b3-f77c3f4206ae/content) and use the locked project directory as the root. Supply the NPMMP file at cache/b60/PAMPA.csv and the frozen options at results/transfer_freeze/options.csv relative to that root. The script checks SHA-256 hashes of all three inputs. Run from the directory containing the audit script, substituting the local paths.

    python audit_lexact.py --root /path/to/B_PAMPA --pdf /path/to/l_exact_marion_PhD_2023.pdf --out audit

The output files are lexact_records.csv and lexact_checks.json. The latter includes package versions and file digests. Only the selected records are tabulated.
