# Which groups should be measured?

[Article](../paper/Manuscript.pdf) · [Supplement](../paper/Supplement.pdf) · [中文导读](RESULTS_ZH.md) · [Parent analyses](../README.md)

The decision unit is a group of candidates. Regret is the best score minus that of the recommendation, with scores oriented so higher is better. A single product is charged once when reused in an eligible shared component. The transfer experiments use disjoint groups within a task. Measurements in different properties have different units and are charged separately.

| Section | Question | Evidence and boundaries |
|---|---|---|
| S16 | What if only expected positive pairwise differences are bounded? | [Proof](forest/forest.tex), [algorithm](forest/forest.py), [independent checks](forest/out/validation.json). The adverse law is simultaneous. The adaptive result requires disjoint groups, unrestricted levels, arbitrary cross-group dependence and selection from purchases or a default on a skip. |
| S17 | Does the moment objective help? | [Protocol](forest/PROTOCOL.md), [all arms](forest/out/summary.csv), [identity check](forest/identity.json). Risk estimates improved in all six tasks and mean observed regret worsened in all six. Working ceilings have no empirical coverage guarantee. |
| S18 | Is the difference in the counts or the order? | [Swap and calibration](calibration/out/summary.csv). The field flex_counts means integrated counts with forest order. Four further properties were selected for follow-up. |
| S19 | Can every group receive a guaranteed share of gain? | [Fair allocation](fair/README.md). Four or eight schedules with exact integer costs and a rational certificate for the rounded objective. |
| S20 | Does feedback help when products are shared? | [Overlapping groups](overlap/README.md). A general result up to three purchases and separate certificates for the 845 development components under local caps. |
| S21 | Can the recommendation withstand an unknown repeat? | [Robust recommendation](price/README.md). Guarantees concern the excess between two worst risks at a common completion. Individual repeats may deteriorate. |
| S22 | Do different residue orders receive different fingerprints? | [Cyclic heptapeptides](peptide/README.md). Six groups, 20 products, 15 numerical log readings, three complete triples. Same authorship network as the development sources. |
| S23 | Do positional predictions survive stronger controls? | [Protocol](positions/PROTOCOL.md), [comparison](positions/out/summary.csv), [contrasts](positions/out/delta.csv). Separate singleton fits for log P and solubility. |
| S24 | What changes with a positional predictor and all available subsets? | [Plans and results](positions/bridge/), [derivation](positions/bridge.tex). Post-score analysis. mix0 is Gaussian expected gain and mix4 is the forest endpoint. Intermediate steps increase the forest weight by one quarter. |

## Source chronology

The six earlier tasks were known. The positional and equal-formula comparisons used the primary [SangsterLogP sheet](https://doi.org/10.5281/zenodo.19387552) and [chemicals 1.5.2](https://pypi.org/project/chemicals/1.5.2/). The [initial source reader](forest/provenance/) missed two CAS joins. The corrected reader normalized hyphens before scoring. The six task inventories share chemical identities. Calibration and four additional properties followed that comparison. The positional ridge check was added after finding complete ties. The additional [AqSolDB](https://doi.org/10.7910/DVN/OVHAW8) comparison excluded the whole Delaney input by connectivity. Source hashes identify exact input versions.

The ridge allocation sweep followed both positional results. Its first endpoint uses all subsets, the pair-derived scale and the same Gaussian quadrature draws within each group. In S17 the integrated policy searched prefixes with the earlier descriptor model. Comparing the endpoints between sections cannot isolate a pure representation effect. For this reason the comparisons within S24 use the same fitting and acquisition inputs. The permutation, protection and repeat analyses have their own chronological records. No external party blinded these studies.

## Reproduction

Start from B_PAMPA in a full checkout with LF endings, using the [reference Python environment](../REPLAY.md). For the static checks run the command below. It verifies archived decisions, budgets, gains, selected input hashes, combinatorial certificates, matched identities and saved contrasts. The overlap inventory check reads historical files. Leave Python assertions enabled.

~~~sh
bash synthesis/advance/check.sh
~~~

For numerical regeneration of the forest, calibration, position and mixture analyses, run the next line. It creates a new directory under runs, retrieves the stated external inputs, and checks outputs byte for byte. Source availability, exact upstream bytes and numerical dependencies matter. The chemicals wheel is read as an archive. It need not be installed.

~~~sh
bash synthesis/advance/replay.sh
~~~

Existing caches may instead be passed as three arguments in order, for the Sangster workbook, chemicals wheel and AqSolDB file together, then the previous transfer cache, then the retention cache. When supplying a retention cache, first verify its source hashes using the retention replay. For full numerical reproduction of S19–S22 use the four linked module instructions above. [Figure code](../paper/advance_figures.py) reads archived tables and the verified permutation transcription. See [PDF build commands](../REPLAY.md#figures-and-pdf-files).
