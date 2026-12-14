# Do the three legacy panels support quantitative site comparisons?

**Yes, within each series.** The six Le Roux records agree exactly with the authors’ supplementary table after reversing the sign of −log₁₀ Pe. Lee’s six records follow the same order as the means in the corresponding author’s thesis. Four differ by 0.01 when the thesis means are converted to log₁₀ cm/s and rounded to two decimals. Use within-series contrasts. The two laboratories report different permeability conventions and used separate assays.

| Source and database parent | Product IDs in descending order of mean permeability | Difference between largest and second largest means in log₁₀ cm/s |
|---|---|---:|
| Le Roux 2471 | 2488, 2490 | 0.10 |
| Le Roux 2499 | 2502, 2504 | 0.10 |
| Lee 2289 | 2291, 2290, 2293, 2292, 2294 | 0.03885 from thesis, 0.05 from database |

## Le Roux

The [author CSV](https://doi.org/10.1021/acs.jmedchem.0c00013.s001) separates PAMPA −LogPe from Caco-2 efflux. The [supplementary PDF](https://doi.org/10.1021/acs.jmedchem.0c00013.s002) gives the molecular structures in Table T7 on S10, repeats the first series’ values in Table T2 on S7 and describes a common PAMPA assay on S15. Parent 5 and products 22/24 have −log₁₀ Pe of 4.6, 4.6 and 4.7. Parent 33 and products 36/38 give 4.6, 4.5 and 4.6. Neither panel has a censoring flag. The three sources of structure information agree for all six IDs, including stereochemistry.

Both differences are one reporting increment. The assay description supports comparison of the reported values. The files do not establish a shared physical plate or provide per-compound replicate errors for these differences. During the wider check, compounds 39 and 43 (database IDs 2505 and 2509) showed a stereochemical discrepancy between author SMILES and database SMILES. Neither enters these comparisons.

## Lee

The parent and five highlighted N-methyl sites were read from [Laura K. Buckton’s UNSW dissertation](https://hdl.handle.net/1959.4/60620), Figure 3.15, printed p. 127, PDF p. 156. Chapter 3 identifies [Lee et al. 2018](https://doi.org/10.1002/pep2.24063) on p. 100, attributes series V to Leo Lee on p. 124, and separates the parent’s PAMPA and Caco-2 values on p. 125. Figure 3.15 gives PAMPA means and SEM for at least two independent experiments. Section 5.1.10 on pp. 188–189 documents the method.

| Database ID | Site | Thesis number | PAMPA mean ± SEM, 10⁻⁶ cm/s | Database log₁₀ cm/s |
|---|---|---:|---:|---:|
| 2289 | Parent | 4 | 2.97 ± 0.03 | −5.52 |
| 2290 | Asn | 47 | 5.45 ± 0.12 | −5.27 |
| 2291 | Lys | 51 | 5.96 ± 0.72 | −5.22 |
| 2292 | Phe | 50 | 5.06 ± 0.24 | −5.29 |
| 2293 | Tyr | 49 | 5.17 ± 0.22 | −5.28 |
| 2294 | Ser | 48 | 4.84 ± 0.13 | −5.32 |

All six database values are reproduced by taking log₁₀ of the one-decimal displays in [Marine Drugs Figure 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC8229464/figure/marinedrugs-19-00311-f004/), subtracting 6 and rounding to two decimals. The largest absolute difference from the direct thesis conversion is 0.00725 log units or less. That review’s reference 68 points to an unrelated article, so the attribution rests on Buckton’s chapter. The Wiley article PDF returned HTTP 403. Its compound numbering 9–13 remains the database annotation. The assignments here use the thesis drawings and residue identities. The thesis reports the leading Lys mean 0.51 above Asn, with SEM 0.72 for Lys alone. The observed ordering does not establish a statistically resolved best site.

## Reproduce

Run with RDKit, Python 3 and Poppler (tested with pdftotext 25.03.0). The script checks both project data files, validates site-specific graph matches against the identified parent, parses both primary tables, and checks the manually transcribed secondary figure values. It leaves all original measurements unchanged.

```sh
python -B source_check.py --root /path/to/B_PAMPA --cache /tmp/pampa-source-audit --out /tmp/record_check.tsv
cmp record_check.tsv /tmp/record_check.tsv
```

The script pins Le Roux’s CSV and PDF, the project mirror, and the review image by SHA-256. UNSW regenerates its PDF cover on download. The script instead checks extracted chapter text on PDF pp. 129–156, identical in two independent downloads. Use the same Poppler build for byte-level comparison.
