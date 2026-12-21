# Source audit of strict PappExtra group 102

Post hoc audit. In the inclusive roster this was group 105. The [publication](https://doi.org/10.1021/acsmedchemlett.4c00625) is Xiao et al., ACS Medicinal Chemistry Letters 16, 454–463 (2025), PMID [40104804](https://pubmed.ncbi.nlm.nih.gov/40104804/), PMCID [PMC11912272](https://pmc.ncbi.nlm.nih.gov/articles/PMC11912272/), ChEMBL document CHEMBL6103672. The question is whether an influential record was copied from an unrelated column.

Both the frozen ChEMBL 37 activity capture and a separate [live ChEMBL query for CHEMBL6152970](https://www.ebi.ac.uk/chembl/api/data/activity.json?molecule_chembl_id=CHEMBL6152970&limit=1000) returned an apical-to-basolateral Papp of 44.9 × 10⁻⁶ cm/s and a basolateral-to-apical Papp of 28.6 × 10⁻⁶ cm/s for the same compound. The activities share record ID 4681736. Original and standardized forward values, equality qualifiers and units agree. The assays specify human Caco-2 cells, 10 µM, 1 hour and LC-MS/MS. Taking the reverse-to-forward ratio gives 0.637, a calculated quantity. The database assigns 44.9 to the forward measurement, with no basis here to reclassify it as the efflux ratio.

| Molecule | Forward activity | Forward Papp | Reverse activity | Reverse Papp |
|---|---:|---:|---:|---:|
| CHEMBL6147051 | 29169000 | 0.9 | 29169014 | 3.3 |
| CHEMBL6163495 | 29169001 | 5.1 | 29169015 | 5.2 |
| CHEMBL6147083 | 29169002 | 2.2 | 29169016 | 4.0 |
| CHEMBL6152970 | 29169008 | 44.9 | 29169022 | 28.6 |

Both Papp columns are in 10⁻⁶ cm/s. The full [forward assay](https://www.ebi.ac.uk/chembl/api/data/activity.json?assay_chembl_id=CHEMBL6108843&limit=1000) and [reverse assay](https://www.ebi.ac.uk/chembl/api/data/activity.json?assay_chembl_id=CHEMBL6108844&limit=1000) each have 14 entries in the capture. Eleven of the fourteen forward scores are in the range 30.9–68.6. Thus 44.9 is unusually large within the four-member scaffold group but lies well inside the series of reported forward values.

**Primary supporting information.** The authors’ [Supporting Information](https://ndownloader.figshare.com/files/52335177), Figshare [record 28408995](https://api.figshare.com/v2/articles/28408995/files), file ml4c00625_si_001.pdf, MD5 f278c58d0926d0f6d6a72c8bccc3bc7c, was retrieved and checked. Supplement pages S17–S18 (PDF pages 19–20) confirm that forward and reverse Papp were assessed separately under the conditions in the assay record. Text extraction from all 25 pages did not identify either 44.9 or 28.6 as compound-level numeric entries. This confirms the endpoint and direction definitions but does not establish that the table cell was copied correctly.

Database agreement is not an independent remeasurement. The main paper table could not be retrieved from the accessible NCBI, EBI or publisher endpoints during the audit. A curator-level transposition or transcription error remains unverified. Retain the frozen value and distinguish the analysis omitting this group as a sensitivity check. Data source and adaptation credit to EMBL-EBI ChEMBL 37, [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/).
