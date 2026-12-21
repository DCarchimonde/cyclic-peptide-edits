# ChEMBL 37 document metadata

The distribution copy keeps all 110 document identifiers, years, DOIs, document types and PubMed identifiers in the six document pages. The other fields, including 109 nonempty abstracts, and redundant page metadata are omitted. The roster reads these four document fields only: document_chembl_id, year, doi and doc_type. Activity and assay records, final rosters, outcome values, plans and scores are unchanged by this step.

[EMBL-EBI ChEMBL](https://www.ebi.ac.uk/chembl/) release 37, [CC BY-SA 3.0 Unported](https://creativecommons.org/licenses/by-sa/3.0/). The reduced metadata is shared under this same license. This notice is specific to the ChEMBL data.

The historical raw.sha256 and SCREEN.sha256 stay intact. They are provenance records, not new freeze dates. The extra capture_public.sha256 covers the 30 pages as distributed, including the six reduced pages. Run python -B verify.py here for the retained inputs. The distribution verifier selects the corresponding manifest for a complete original or reduced capture. To compare a fresh download with the historical snapshot, fetch it in a separate directory and check raw.sha256 there. The service may have changed since release 37. Do not combine pages from different versions.
