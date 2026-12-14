# What reference measurements can resolve in cyclic peptide ranking

[English manuscript](manuscript/Reference_Selection.pdf) · [Standalone NumPy implementation](scripts/panel_allocation.py) · [Usage example](PANEL_ALLOCATION.md) · [Decision radius and proof](manuscript/theory.md) · [Replication](#replication)

## What the comparison establishes

Changing only the reference order reduced mean first-choice loss versus greedy and exchange D-optimal selection on both complete historical collections in the repeated five-fold experiment. Direct reuse of the same measurements in one independent study improved just one of four comparisons. The paper treats those two decisions separately.

| Collection and use | Parents | Greedy D-opt | Exchange D-opt | Geometry weighted |
|---|---:|---:|---:|---:|
| Townsend, internal allocation | 636 | 0.14115 | 0.14437 | **0.12848** |
| Kelly, internal allocation | 458 | 0.20956 | 0.20334 | **0.17109** |
| L'Exact, reuse from Townsend | 6 | **0.27567** | 0.33641 | 0.28282 |
| L'Exact, reuse from Kelly | 6 | **0.41411** | 0.43007 | 0.45635 |

Loss is the difference in recorded log10 permeability between the best option and the recommendation. Smaller values are better. Each of the eight prefixes costs 2 to 16 individual measurements. Internal means weight parents equally. The external comparison weights three amide-demethylated backbone groups equally, then parents within group. Both reuse rows concern the same study and six overlapping choices.

- [Paired effects and diagnostic arms](results/reliability_design/leading/comparisons.csv) report the four primary development contrasts under the original kernel. Filter primary to True. A cost of zero in the means tables denotes an average across positive budgets.
- [Mechanism and deletion experiments](STRUCTURE_STRATA.md) show a reversal when both query and reference sets contain only Townsend six-unit structures. [Holding out each sublibrary](PROTOCOL_GENERALIZATION.md) supports both Kelly contrasts and neither Townsend contrast under the original criterion.
- [The 11-weight grid](results/weight_ablation/comparisons.csv) uses the same features throughout. Every constant weight missed at least one criterion. The data used to design the rule also informed the choice of representations and weight.
- [External lock](https://github.com/DCarchimonde/cyclic-peptide-edits/commit/3a931e69d76bae15d8ff113fbf87c55ab5a3eaee) stores the protocol, 600 reference orders and 672 option probabilities before external scoring. This commit and the subsequent analysis were published together. The original [six-menu specification](scripts/secondary_seal.py) predates the new allocator.
- [External scoring](results/locked_transfer/means.csv) and [source reconciliation](results/source_match/lexact_audit.md) account for all 14 distinct compounds. A broader grouping leaves two residue orders. The source is independent of the two measurement donors. The study laboratory contributed to other reports in the wider archive. These six menus cannot support a third eight-pair local allocation experiment.
- [Decision geometry](results/reference_radius/joint.csv) gives the exact minimax result under the unit-ball model and noiseless observations. The bounds use all 144 joint actions. Every binary contrast in the donor collection still leaves 95.6% or 91.1% of the initial joint radius. This diagnostic was computed after the external comparison. Its units are specific to the feature model.
- [Numerical theorem checks](results/radius_theorem/status.json) cover single and joint choices. [The standalone verification](results/panel_allocation/status.json) recovers every primary order and all 373,760 prefix scores.

## Replication

Use the repository root's B_PAMPA directory as the working directory. The standalone selector requires only NumPy. The numerical study used CPython 3.12.16 on Linux with one numerical thread per process. The archive includes the existing benchmark inputs. The following commands assume a separate Python environment.

~~~sh
python -m pip install -r requirements-reference.txt
python scripts/replay_reference_study.py
python scripts/replay_reference_study.py --external --jobs 4 --out runs/replay_01
~~~

The first invocation checks the SHA-256 manifest. The last invocation reruns the primary allocation, decoder check, family analyses, single-sublibrary evaluation, weight grid, theorem checks, external freeze and scoring, source reconciliation and span analysis. A new run requires a fresh output path. Omit --external for development results and synthetic checks without external downloads. The script reads fixed archive inputs, writes fresh outputs and compares normalized table bytes to the archived reference. Last-bit differences on another numerical stack may trip exact file comparison. Numerical checks in the individual scripts provide independent tolerances.

External replication verifies three public downloads by SHA-256 before use. A local copy at each path below is also supported.

| Path relative to B_PAMPA | Public input |
|---|---|
| cache/b60/PAMPA.csv | [NPMMP-DB pinned extract](https://raw.githubusercontent.com/Macrocycle-Cell-Permeability/NPMMP-DB/d6ef4dcaea859b33353048885dab4599de34e541/Data/csv/PAMPA.csv) |
| data/raw/litefold_pampa.jsonl | [CycPeptMPDB mirror for the overlap check](https://huggingface.co/datasets/LiteFold/CycPepMPDB/resolve/0a897997d32c66c1570490d77b15ffbc4abf3410/tables/peptide_cycpeptmpdb_CycPeptMPDB_Peptide_Assay_PAMPA.csv.jsonl) |
| cache/reference_study/thesis.pdf | [L'Exact dissertation](https://usherbrooke.scholaris.ca/server/api/core/bitstreams/90ef1b64-e206-4fda-a0b3-f77c3f4206ae/content) |

The main archived input hashes are in [support_design.py](scripts/support_design.py). The original predictor columns are part of the historical table schema. Removing those columns after loading gave identical schedules for all five B114 stages. See the [replay record](results/reliability_design/verification.json). For the final method, the standalone selector takes only structural arrays, menu indices and eligible references.

To generate the four vector figures and compile the paper, use a standard TeX Live installation with pdfLaTeX and BibTeX.

~~~sh
python manuscript/draw_figures.py
cd manuscript
pdflatex -halt-on-error main.tex
bibtex main
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
~~~

## Experiments and source discovery

[Development log](DEVELOPMENT_LOG.md) records alternatives, model selection, robustness checks and commands. [Public source audit](results/public_source_recheck/README.md), [literature screen](audits/discovery/source_review.tsv), [patent record](audits/discovery/patent_check.md) and [additional searches](results/public_source_recheck/additional_sources.csv) describe the search for an independent source. The source links for the final analyses are in the [bibliography](manuscript/refs.bib), [external bibliography](manuscript/extra.bib) and [theory references](manuscript/theory.bib).
