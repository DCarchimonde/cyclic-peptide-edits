# Lower regret can mean fewer exact hits in molecular screening

**B17 · Code, data and reproducibility checks** · [Figure sources](plots/README.md) · [Independent statistical checks](research/audit/statreview/README.md) · [Local inputs](LOCAL_INPUTS.tsv)

How should a fixed measurement budget be split across groups of candidate molecules? An exact hit selects a compound tied for the best recorded score in its group. Regret measures the shortfall from that score. The two criteria can rank experimental designs differently because the size of a miss varies across groups.

| Retrospective comparison | Measurements | Exact hits | Mean regret |
| --- | ---: | ---: | ---: |
| Whole, complete a group or skip it | 148 | 50/74 | 0.368 |
| Flexible, allow partial measurement | 148 | 46/74 | 0.314 |

The example uses the 74 ExpansionRx Caco-2 permeability groups. Regret is on the inverse hyperbolic sine scale. Paired 95% intervals for both differences included zero. Neither primary comparison met its internally specified interval criterion. The archive preserves the analyses of both gains and losses.

## Start here

Download the repository or clone it. In a terminal, change into **B17**. Use Python 3.12 with assertions enabled. A short working path is useful on Windows. The following example works in Anaconda Prompt.

```sh
conda create -n b17_replay python=3.12 pip -y
conda activate b17_replay
python -B verify.py --integrity-only
python -m pip install -r research/requirements.txt
python -B verify.py
```

The first check uses only the Python standard library. After dependency installation the default replay works offline. It verifies [file digests](MANIFEST-SHA256.txt), runs the three analyses below, checks the public ChEMBL capture and inspects figure inputs. Look for **B17_REPLAY_OK**. A clean public checkout reports 18/20 complete figure inputs. Use a fresh checkout for integrity checks after editing code.

| Step | Standalone command from B17 | What is checked |
| --- | --- | --- |
| Initial follow-up | `python -B research/initial/Validation/verify.py` | 484 endpoint–group combinations, budgets, 117 policy records and summary intervals |
| Calibration (R13) | `python -B research/extension/R13/reproduce.py` | 29 panels, 290 policy records and four statistical summary files |
| Extensions (E17) | `python -B research/extension/E17/reproduce.py` | Frozen decisions and scores against 18 archived tables |
| Permeability panel | `python -B research/extension/E17/m15/transfer/verify.py` | 484 candidates, 121 groups, 108 source documents and overlap checks |
| Mathematical checks | `python -B verify.py --audit` | Default replay plus examples, boundaries and calibration calculations |

These counts describe different analyses. Some reuse the same observations. The default replay works from recorded outcomes and stored predictions. Full refits and upstream data acquisition are separate steps. The reference environment is Linux. On Windows, use WSL for historical shell workflows. Platform-specific numerical libraries can affect exact comparisons.

## Find a result

| Question | Where to look |
| --- | --- |
| Which groups determined the difference? | [Joint misses](research/audit/statreview/joint_misses.csv), [individual cases](research/audit/statreview/cases.csv), [paired summaries](research/audit/statreview/paired.csv) |
| How do the plans change when reallocated inside each resample? | [Replanned intervals](research/audit/statreview/replanned.csv) and [independent implementation](research/audit/statreview/rebudget.py) |
| What underlies the earlier peptide and property analyses? | [Initial study](research/initial), [S25–S31 extension](research/initial/Extension/B_PAMPA/synthesis/general), [reference revision](https://github.com/DCarchimonde/cyclic-peptide-edits/tree/f9bbc24347b44dd432848908f0207aeef86be6d0/B_PAMPA/synthesis) |
| How are the two allocation costs calibrated? | [R13 implementation](research/extension/R13/src), [independent calculations](research/audit/mathreview) |
| Where are the additional properties, transfer, decomposition and algorithm comparisons? | [E17](research/extension/E17) modules m14–m17 and the [additional panel plan](research/extension/E17/ADDENDUM.md) |
| Which inputs produced a figure? | [20 scripts and rendering instructions](plots/README.md), [file map with hashes](plots/Data_Map.csv) |

For the [independent numerical replay](research/audit/statreview/README.md), use its own instructions and a new output directory. The study folders preserve earlier naming, numbering and historical notes. Some notes refer to previous reports, manuscript files and intermediate graphics outside this code release. The top-level `plots/` directory uses the integrated figure numbers.

## Figures and local inputs

```sh
python -B plots/Run_All.py --check-only
python -B plots/Fig9.py
python -B plots/Run_All.py
```

Outputs go to `plots/output/` as PDF, TIFF and JPEG. The public distribution includes all 20 scripts and 75 of 79 distinct plotting inputs. The four local extracts for Fig. 4 and Fig. S2 have [reconstruction instructions](plots/README.md#input-map-and-local-reconstruction). For earlier results use a **separate** checkout of the [pinned B_PAMPA tree](https://github.com/DCarchimonde/cyclic-peptide-edits/tree/f9bbc24347b44dd432848908f0207aeef86be6d0/B_PAMPA), then copy the included [general](research/initial/Extension/B_PAMPA/synthesis/general) directory into its `synthesis/` directory. Follow the source-specific instructions before extraction. The historical script `check_records.py` also requires local Fig. 4 data.

If you already have legitimate access to the four extracts, the following command accepts a folder containing the Fig4 and FigS2 subdirectories. It verifies all four digests before copying, refuses conflicting files and does not access the network.

```sh
python -B import_plot_inputs.py /path/to/grouped/data
python -B plots/Run_All.py --require-all
```

## Optional refits

Review [source terms](noticesB.md) before fetching missing files. [LOCAL_INPUTS.tsv](LOCAL_INPUTS.tsv) lists six unbundled paths. Four are the plotting extracts above. Two refer to the same Biogen table used independently by two pipelines. Work in a separate copy for refits. These commands are outside the default offline check.

```sh
python -B research/initial/Validation/src/sources.py
python -B research/extension/R13/Validation/src/sources.py
python -B research/initial/Validation/verify.py --raw
python -B research/extension/R13/reproduce.py --raw
python -B research/extension/E17/reproduce.py --full
```

E17 uses the archived R13 forecasts for the earlier tasks. To reconstruct the earlier peptide and physical-property analyses from source, follow the pinned checkout and its replay instructions above. Local extracts, unpublished manuscripts and submission correspondence are outside this distribution.

## Attribution and reuse

Read the separate notices for [ChEMBL and other benchmarks](noticesA.md), [OpenADMET and Biogen](noticesB.md), [earlier data sources](noticesC.md) and [upstream terms](noticesC/). Six ChEMBL document pages contain [reduced metadata](research/extension/E17/m15/transfer/REDISTRIBUTION.md). The public verifier uses the reduced capture manifest. Original download digests remain historical records. Each upstream license applies to its own material. No blanket license is granted for this collection.

When reporting a replay, record the Git commit, environment, commands and local inputs used. Link to the B17 directory **at that commit** to distinguish it from the earlier B_PAMPA analysis.
