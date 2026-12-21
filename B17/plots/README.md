# Rebuild the figures

Use Python 3.12 and run these commands from the B17 directory after preparing the
`research/` tree. The plotting scripts work offline once dependencies and inputs
are present. They use archived decisions, measurements, statistical summaries
and the theoretical examples specified in the code. They do not refit the models.

```sh
python -m pip install -r plots/requirements.txt
python -B plots/Run_All.py --check-only
python -B plots/Run_All.py
```

The public archive supports 18 of 20 figures. The runner reports missing local
inputs for Fig4 and FigS2 separately and exits with an error for any missing
public file, checksum mismatch or rendering failure. To require all 20, use
`python -B plots/Run_All.py --require-all`. To make only one figure, run its
script directly, for example `python -B plots/Fig9.py`.

The scripts write one PDF, one 600 dpi LZW TIFF and one 600 dpi JPEG per figure
to `plots/output/`. Rerunning replaces files for figures rendered in that run.
Previously rendered files for skipped figures remain in place. The filenames
follow the integrated study numbering, including FigS1 through FigS11.
Use `ACCENT` and `FONT_SCALE` near the top of each script to adjust styling.

## Input map and local reconstruction

[Data_Map.csv](Data_Map.csv) lists the 79 distinct input files, including four
local extracts, with one row per figure and input. All paths start at B17.
Keep the original file bytes and line endings for SHA-256 verification.
Respect the individual data providers' terms when obtaining local inputs.

| Figure | Required local files | Extraction script |
| --- | --- | --- |
| Fig4 | `comparisons.csv`, `example.json`, `structure.json` under `research/initial/data/f1/` | `research/initial/plots/extract1.py` |
| FigS2 | `positions.json` under `research/initial/data/f4/` | `research/initial/plots/extract4.py` |

To reconstruct those extracts, follow the study's source instructions for the pinned
B_PAMPA checkout and reproduce its prerequisite outputs. Fig4 requires the edit
pairs and double-edit analysis. FigS2 requires the position analysis, the
`synthesis/general` extension and its outputs, and the SangsterLogP
`Datasets.xlsx` cache. In a separate working copy use these commands, replacing
the paths with your checkout and cache directories.

```sh
python -B research/initial/plots/extract1.py /path/to/B_PAMPA
python -B research/initial/plots/extract4.py /path/to/B_PAMPA /path/to/cache
python -B plots/Run_All.py --check-only --require-all
```

The extraction scripts also regenerate some public tables. Run them in a separate
copy to preserve the original files. Keep local extracts out of version control.
