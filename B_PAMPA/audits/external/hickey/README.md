# Hickey 2016 · PAMPA source verification

**Compound 13 has the higher reported effective permeability.** Its log₁₀ Pₑ exceeds that of compound 14 by 0.5, corresponding to approximately 3.16-fold on the linear scale. This comparison uses the two rounded points in [Hickey et al., ACS Supporting Information, Supplementary Table 14, pp. S19–S20](https://ndownloader.figshare.com/files/5286466#page=19).

| Compound | Site on the thiophenol-opened scaffold | CycPeptMPDB ID | Published −Log Pₑ | Database log₁₀(Pₑ / (cm s⁻¹)) | Recovery |
|---|---|---:|---:|---:|---:|
| 12 | Parent | 1832 | 5.8 | −5.8 | 24.8% |
| 13 | Gly N-methylated to Sar | 1833 | 5.6 | −5.6 | 26.9% |
| 14 | Phe N-methylated to MePhe | 1834 | 6.1 | −6.1 | 12.4% |

## Assay and units

The authors give one PAMPA procedure on S19 for the table. It uses 10 µM analyte, 1.8% w/v lecithin in dodecane, 10 mM phosphate buffer at pH 7.4, 0.1% DMSO, PBS and 16 h at room temperature with shaking at 150 rpm. Quantification used LC/MS. Both products appear together on S20 without censor marks. The table establishes a common reported protocol. It does not identify plates, batches, replicate counts or uncertainty for this pair. The low and unequal recoveries warrant reporting the result with a sensitivity analysis omitting this study.

The ACS table specifies the negative sign through its heading “−Log Pₑ”. The [CycPeptMPDB paper, Data Collection](https://pmc.ncbi.nlm.nih.gov/articles/PMC10091415/) establishes the database scale by equating −6 with 10⁻⁶ cm/s. The [pinned LiteFold mirror](https://huggingface.co/datasets/LiteFold/CycPepMPDB/tree/0a897997d32c66c1570490d77b15ffbc4abf3410/tables) and the project snapshot match all three signed values exactly. The snapshot specifies `PAMPA_log10_cm_per_s` and `eq`. All three recovery percentages also match the mirror's `R_PAMAP` field. The SI heading itself does not print the physical unit. The database convention supplies it.

## Identity

[ACS SI, pp. S13–S15](https://ndownloader.figshare.com/files/5286466#page=13) identifies 12–14 as the thiophenol-opened series. The [drawings on S45–S47](https://ndownloader.figshare.com/files/5286466#page=45) show a common phenylthio substituent and exocyclic tert-butyl amide. Manual transcription of all three drawings yielded exact canonical isomeric graph matches in both database copies. The two products each lose one ring N-methyl to recover 12. The respective parent N indices are 53 and 49 in zero-based RDKit canonical order. Compound 8 shares the abbreviated PLLGF sequence but has a different linker. Compound 15 contains both methyl groups.

## Sources and replay

[Primary article](https://doi.org/10.1021/acs.jmedchem.6b00222) · [ACS SI DOI](https://doi.org/10.1021/acs.jmedchem.6b00222.s001) · [Figshare metadata](https://api.figshare.com/v2/articles/3385708). The measurements were checked directly in the authors’ SI. The full main article was inaccessible. The PDF downloaded from ACS Figshare matches the cached file byte for byte and its MD5 matches the publisher metadata. These database copies describe one published experiment.

From the B_PAMPA directory, use the repository Python environment with RDKit and Poppler's `pdftotext`. Set AUDIT to this directory and choose a fresh output filename.

```bash
python "$AUDIT/verify_hickey.py" --out hickey_replay.json
```

The script downloads the SI and database paper and verifies their hashes. Use `--si`, `--db-paper` and `--mirror` to supply local copies. [hickey_check.json](hickey_check.json) records checksums, assignments and the numeric comparison.
