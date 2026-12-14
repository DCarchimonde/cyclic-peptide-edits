# Additional retrospective source screen, 14 December 2026

The 18 supplementary CSV files in `input.tsv` come from 15 articles. The screen checks every supplied structure before examining whether a numerical value is available. A positive result at this stage requires at least two distinct eligible graphs for one parent within a file. The six files with a PAMPA header contain 170 parseable rows and 89 eligible graphs summed within files. None supplies such a parent. The seven structural groups in the Thorpe calcium-leak table have a different endpoint. These counts describe only the specified files.

`review.tsv` gives separate article, thesis and repository checks, some overlapping with the CSV screen. `other_sources.tsv` records hashes of additional documents. Fagundez et al. [Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC6331169/) gives seven numerical measurements. The one scaffold with three comparable members has a single sequence of edits and no choice between two sites on the same parent. It cannot quantify the performance of the site-ranking rule.

Run from this directory with the project Python environment and a path to the B_PAMPA scripts.

```sh
python screen.py --scripts /path/to/B_PAMPA/scripts --cache /tmp/b_pampa_csv --out /tmp/screen.tsv
diff -u output.tsv /tmp/screen.tsv
```

The strict column uses the project eligibility and reversible edits with the in-ring filter. The exploratory last column counts distinct constitutional products after ignoring stereochemistry and relaxing ring requirements. Different stereoisomers can collapse in this column. All counts are per file. No label values are used to compute the counts.
