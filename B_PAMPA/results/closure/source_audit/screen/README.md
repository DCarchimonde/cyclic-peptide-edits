# Targeted public source follow-up

No new independent or blind single-edit panel was admitted. The eight disposition rows include re-checks of known studies. The patent review used the Google Patents text sections and the family identifiers in the table. The separate PDF manifest records source-file hashes. No inference of exhaustive patent coverage is intended.

The offline JATS audit checks only related-article elements. Of 40 unique article snapshots, three carried a preprint link. The separate Europe PMC check queried 55 DOIs from the archived project and matched 50 PubMed-indexed records. The three comment/correction fields linked the same three preprints. The remaining five DOIs were unmatched in this query. The absence of an indexed link does not rule out an erratum or a source-table discrepancy. Records across both searches overlap.

To replay the Europe PMC metadata lookup from the supplied DOI list, use `python check_notices.py --out fresh_notices.tsv`. For the JATS link check, supply the unmodified XML files whose hashes appear in links.tsv to `python audit_local_links.py XML_DIRECTORY --out fresh_links.tsv`. Article content and patent PDFs are excluded. These retrieval checks are independent of the numerical replay.
