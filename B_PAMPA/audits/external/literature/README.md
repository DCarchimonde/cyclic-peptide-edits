# Additional literature and mirror audit, 2026-12-14

The question was whether a new laboratory reported at least two distinct products of the same cyclic parent, each carrying one extra backbone amide N-methyl group at a different position, with individually linked PAMPA observations. No new panel was verified in this audit. The full text of Ovadia et al. resolved the outstanding assay question.

## Records

- `publication_manifest.tsv` pins 20 article XML documents, 14 conference posters and eight University of Tokyo dissertations or summaries. It is a retrieval record for a selected subset of search hits.
- `term_counts.tsv` counts keyword mentions in extracted text. It includes references, background and captions. Image-only labels can be missed. Counts are used for triage and cannot establish measurement or absence of an assay.
- `si_manifest.tsv` and `supplement_screen.tsv` cover seven supplementary PDFs and six CSV files. Five CSVs supply SMILES. In each table independently, no two eligible distinct graphs share a parent after deleting one eligible N-methyl group. The cytotoxicity file has no SMILES field and is blank in the results.
- `review.tsv` records selected structural and endpoint checks, unresolved downloads, and qualitative exposure during literature retrieval. The Ovadia, Vorherr and Nielsen articles are additional bibliographic leads outside the pinned files.
- `graph_overlap.tsv` compares the stereochemical RDKit graphs in PCPpred and CycPerm with both project references. Rows in different tables overlap. The PCPpred parent CSV also has the same bytes as the corresponding files in CycSite and PepADMET-Dataset. Its Git blob ID is `3ba672927641be7a7fd2adf32c73f790b704e407`.

The code uses only structure columns for graph comparisons. The literature audit did not extract a response vector or run a validation score. Search excerpts containing outcome information are flagged in the review.

## Reproduction

Run in this directory with Python 3, RDKit and Poppler's pdftotext. Supply the project data root containing `raw/litefold_pampa.jsonl` and `processed/pampa.csv`. Downloads are local cache files. The two reference inputs, two main mirror inputs 42 publication files and 13 supplements are checked by SHA-256. Re-running the optional alias check downloads two additional CSV files.

```sh
python audit_mirrors.py --data /path/to/B_PAMPA/data --cache /tmp/assay-recheck --out overlap-replay.tsv --check-aliases
python check_publications.py --cache /tmp/assay-recheck --out counts-replay.tsv
python check_supplements.py --scripts /path/to/B_PAMPA/scripts --cache /tmp/assay-recheck --out supplements-replay.tsv
cmp supplement_screen.tsv supplements-replay.tsv
cmp graph_overlap.tsv overlap-replay.tsv
cmp term_counts.tsv counts-replay.tsv
```

Cached documents can be supplied under their manifest filenames if a public host becomes unavailable. Text tokenization can vary with Poppler versions.

## Full-text follow-up

[Ovadia et al.](https://doi.org/10.1021/mp1003306) report Caco-2 results on the 54-member series. Their results on p. 483 and discussion on p. 485 describe undetected transport in a selected subset tested by lecithin PAMPA. Table 1 on p. 485 lists seven assay markers. The numeric values in Figures 3–5 describe other systems. There is no quantitative PAMPA comparison for the target series. We left both the number of selected peptides and the individual PAMPA limits unspecified. A local copy can be checked with `python verify_ovadia.py /path/to/article.pdf`. The output is in `ovadia.json`. No article is redistributed.

[Agehara et al.](https://doi.org/10.26434/chemrxiv.15002828/v1) describe a DNA-encoded library. Supplementary Table S3 on p. 12 lists the building blocks at each varying position. The methylated tyrosine ether changes a side chain. The table provides no variable backbone N-methylation sites. This screen used `260504_del-pampa_si.pdf` with SHA-256 `e50f425b322422e826900e9cdda0b3b0c4b87a7423baa90b882931ee9522345f`.
