# Marelli 2015 | Two mirrored comparisons in one study

All four PAMPA means and both directions in the locked benchmark agree with [Marelli et al., Table 1, p. 8025](https://doi.org/10.1002/chem.201501270) ([page image](https://eurekamag.com/research/057/759/057759902.pdf#page=3)). The endpoint is log₁₀ effective permeability in cm/s at pH 7.4. Footnote b reports four measurements per compound and gives means and standard deviations. The neighboring Caco-2 columns report directional apparent permeability on a different scale.

| Archive ID | Paper ID | N-methyl positions | PAMPA mean ± SD |
|---|---|---|---|
| 1019 | 1 | 1,6 | −8.3 ± 0.1 |
| 1020 | 1\* | 1,6 | −8.2 ± 0.0 |
| 1021 | 2 | 1,5 | −8.2 ± 0.2 |
| 1022 | 2\* | 1,5 | −8.3 ± 0.1 |

Taking position 5 minus position 6 gives **+0.1** for IDs 1021 minus 1019 and **−0.1** for 1022 minus 1020. The two contrasts cancel exactly at published precision. Each gap is one reporting increment. An SD printed as 0.0 may reflect rounding. The [authors](https://pubmed.ncbi.nlm.nih.gov/25917866/) describe each enantiomeric pair as having essentially the same passive permeability. These four point estimates support the benchmark's literal ordering, with little evidence for a reproducible ordering across mirror images.

## Independence

The table contains four compound-specific summaries. Inverting every stereocentre takes 1019 to 1020 and 1021 to 1022. The benchmark compares 1019 with 1021 and 1020 with 1022. The comparisons use disjoint observations and distinct stereospecific backbones. The two inferred parents share one backbone after removing stereochemistry. Treat these comparisons as one study cluster for inference. The published table does not establish independent experimental runs or provide replicate covariance.

Only the four target IDs match their exact stereochemical graphs in both the 7,298-row PAMPA mirror and the 8,466-row cross-assay file. Removing N-methyl groups also links IDs 1023 and 1024 from the same paper and Wang 2015 compound 50 (ID 1094). Wang 50 shares a backbone, carries an upper bound of −8 and is absent from the locked inventory. No other locked study shares the Marelli backbone after removing stereochemistry.

Marelli cites [Ovadia et al.](https://pubmed.ncbi.nlm.nih.gov/21375270/), whose earlier hexaalanine library had PAMPA measurements on selected analogues. The reports share an author. The earlier abstract cannot establish row-level overlap or measurement reuse. Keep them in the same provenance review if those data enter the benchmark.

## Reproduction

The numerical transcription comes from the visual table. The script independently checks molecular positions, mirror relationships, archive aliases, the two inferred parents, locked group membership and contrast signs. It leaves the scored data unchanged. Run from B_PAMPA with the [AIO-Perm archive](https://zenodo.org/records/23486930) available locally.

```bash
python scripts/audit_marelli.py --aio cache/aioperm.zip --out results/multicentre/marelli.json
```

Omitting `--aio` skips the second archive check. The two archives index overlapping CycPeptMPDB data and add no experimental replications.
