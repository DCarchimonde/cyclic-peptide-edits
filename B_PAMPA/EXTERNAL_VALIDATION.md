# Reference selection outside the development libraries

[English paper, 18 pages](manuscript/Reference_Selection_External.pdf) · [LaTeX source](manuscript/external.tex) · [Selector](scripts/panel_allocation.py) · [Corrected results](results/multicentre/reviewed/estimates.csv) · [Reproduction](#reproduction)

## 先看结论

在开发集以外，按作者团队整组留出。每轮用其余团队的文献构成参考库，给留出团队所有候选排出同一份参考测量顺序。主分析的首选损失是候选中最高的实测 log₁₀ 通透性与首选值之差，越小越好。每个预算使用 1 至 8 对参照。按预算、同骨架内的候选组、同一来源内的骨架、同一团队内的来源、团队逐层等权。

| 参考选择方式 | 首选损失 | 最优选项命中率 |
|---|---:|---:|
| 本文方法 | **0.080625** | **56.42%** |
| 贪心 D-opt | 0.107943 | 44.70% |
| 交换 D-opt | 0.108099 | 45.23% |
| 全部预算共用一条顺序，精确最大化累计对数行列式 | 0.107474 | 45.23% |
| 每个预算各自精确最大化对数行列式 | 0.106224 | 45.49% |
| 按候选组平均剩余半径选参照 | 0.096680 | 46.61% |
| 随机抽取参考顺序，512 次 | 0.133393 | 41.96% |
| 不使用参照，在候选中等概率选择 | 0.122978 | 45.27% |

对贪心和交换 D-opt 的平均损失分别下降 25.31% 和 25.42%。8 个团队中 4 胜、3 负、1 平。Marelli 和 Sherbrooke 同时优于两种 D-opt 及等概率选择。Thorpe 是相对 D-opt 改善最大的一组，等概率选择在这组更好。删去任一团队的评分，平均方向不变。若把团队从参考库也删掉再重选，6 对预算下有 5/8 次仍然胜出。8 个预算中，12 个分子的预算是唯一一次主方法落后于两个常用 D-opt 对照。

按年份回放时，先汇总截至当年的文献，只测试此前未出现的团队。三个可行截止年份中，本方法有两次比两种 D-opt 更好，但三次都落后于等概率选择。2021 和 2023 两次只测试同一个 Thorpe 团队。原先直接复用 Townsend、Kelly 已选参照的外验继续保留，4 个比较中只赢 1 个。

## What was tested

The decision is which pairs of reference measurements to acquire for a known set of structures. Prediction uses the same zero-prior ridge decoder for every ordering policy. Each purchase reveals a within-publication difference. No model fitting or tuning on held-out responses enters the allocation. The earlier [development and reuse study](REFERENCE_STUDY.md) documents how the algorithm was chosen on Townsend and Kelly, including negative results. Those libraries share investigators. Their 1,094 parents contribute to neither side of the main cross-team calculation.

The [author map](results/multicentre/author_clusters.tsv) and [source notes](results/multicentre/authors.md) define the independence criterion. We tested disjoint author groups or assignees and checked whole molecules and demethylated backbones both with and without stereochemistry. The corrected analysis comprises nine papers and one patent family, eight team clusters, 17 stereospecific backbones, 16 connectivities and 23 menus. There are 52 option slots for 46 distinct products. Seventeen menus have a parent record. Three Sherbrooke studies stay together. The six L'Exact menus from the prior reuse test also enter this cluster. The references span 8–15 distinct backbones depending on the fold.

Each fold is independent of its own target measurements when constructing a panel. Folds share reference material. Team identity approximates publication provenance, and Thorpe acknowledges protocol advice from a development investigator. Some archived labels were visible during earlier research and source reconciliation. No single screened outside study contained eight eligible binary reference backbones plus a disjoint query. This retrospective pooled experiment does not resolve that single-study question.

## Study history and interpretation

| Stage | Evidence and decision |
|---|---|
| B124–B125 | [Order and protocol snapshot](https://github.com/DCarchimonde/cyclic-peptide-edits/commit/dc26f9f432f3789bd9ef93385bafed2b257f621d) assembled the initial 24 menus and froze structural choices before the first cross-team scoring. The [protocol](results/multicentre/protocol.md) specifies both primary controls and the averaging rule. |
| B126 | [Exact controls and scoring code](https://github.com/DCarchimonde/cyclic-peptide-edits/commit/6e7fd2ba567544c10e12516e2eb136d7cb761be5) preceded calculation of the initial losses. The stored commits were published together. They record computational ordering within a retrospective study. |
| Superseded screen | [Readout](results/multicentre/readout/) and [influence](results/multicentre/influence/) include Kaneda. The preliminary 0.09621 versus 0.16709 comparison is invalid. [Figure 4 and Table S1](audits/external/kaneda/kaneda_audit.md) show that values for 15 and 16 had been attached to structures 16 and 17. Compound 17 lacks a reported value. |
| B127 | [Rebuild](scripts/reviewed_external.py) removed Kaneda from both roles without changing the algorithm. Use [reviewed](results/multicentre/reviewed/) for primary reporting. The underlying schedules changed from the earlier snapshot. [Independent scoring](results/multicentre/REPLICATION.md) checked 5,761 rows including the reflection diagnostic. |
| B128 | [Golosov](results/multicentre/recovered/provenance.json) contributed one separate decision after reconciliation. The authors' [27-row file](https://doi.org/10.1021/acs.jmedchem.0c01505.s002) differs from the mirror for 2a, 2b and 6a. The common parent is inferred. Table 1 gives −4.6 and −5.1 for 2a and 2b. The separate [eight-prefix replay](results/multicentre/recovered/losses.csv) gave 0.250 versus 0.375 for both controls. Uniform choice has loss 0.250. One menu appears at all budgets. |
| B129 | [Minimax solver](scripts/minimax_certificate.py) and [certificates](results/multicentre/minimax/) cover 323,299 admissible subsets across 64 problems. [Independent subset counts](scripts/external_contrasts.py) check coefficients of the product of one polynomial per backbone and count the joint actions. |
| Further checks | [Precision and source removals](results/multicentre/scenarios/scenarios.csv), [calendar](results/multicentre/calendar/eligibility.csv), [calendar verification](results/multicentre/CALENDAR_CHECK.md) and [contrasts](results/multicentre/contrasts.json) are sensitivity analyses performed after the main readout. |

The two ordinary D-optimal schedules coincided in seven of eight folds. We therefore optimized total prefix log determinant exactly with a last-element dynamic program and solved separate fixed-budget volume problems. Optimizing the proposed criterion exactly recovered its eight schedules. The comparison measures regret, not a higher determinant. In the [reflection analysis](results/multicentre/reviewed/reflections.csv) a single sign per team acts on all of that team's contrasts as both query and reference. For either control 113 of 256 patterns were at least as favourable under this symmetry diagnostic. We report the archive means as descriptive results.

[Calendar estimates](results/multicentre/calendar/estimates.csv) include every distinct feasible historical cutoff. A new year requires at least eight stereospecific binary backbones among the earlier records and at least one later team that had not appeared previously. The 2020 cutoff serves Golosov and Thorpe with one order. Subsequent cutoffs reuse Thorpe. When all nine groups including Golosov exchange roles in a sensitivity analysis, regret is 0.09825 versus 0.10788 for each D-optimal policy. This nine-group result reuses the separate case.

### What the radius means

Section 2 derives a randomized terminal recommendation attaining the exact minimax regret over a Hilbert unit ball. Section 12 adds a single energy constraint on scores and all reference errors. The all-zero observation path bounds every deterministic sequential acquisition rule at a fixed terminal budget. The theorem allows a randomized final decision. A counterexample separates randomization of the purchases from randomization of the final choice.

With ridge parameter 0.25 in the augmented model, the best possible residual radius at eight pairs is 96.70% to 99.98% of the initial value across teams. The largest numerical gap between upper and lower bounds is below 6.48 × 10⁻⁸. These quantities measure worst-case ambiguity under the assumed feature geometry. Observed log regret uses a common ridge decoder and actual recorded outcomes.

### Source records

[Chugai](audits/external/chugai/README.md) · [Marelli](audits/external/marelli/MARELLI.md) · [Wang](configs/wang2015_pampa.csv) · [Hickey](audits/external/hickey/README.md) · [Lee and Le Roux](audits/external/leeroux/README.md) · [Barlow](audits/external/barlow/barlow_audit.md) · [Thorpe](audits/external/structures/README.md) · [L'Exact](results/source_match/lexact_audit.md) · [Ly](https://doi.org/10.1021/acs.jmedchem.3c02162)

The [additional literature screen](audits/external/literature/README.md) explains the exclusion of the Ovadia series after checking pp. 483 and 485. Table 1 gives marker values only. Selected peptides showed no detectable PAMPA transport. Other screens cover [patents](audits/external/patents/README.md), [ChEMBL and PubChem](DATABASE_EXTENSION.md), and [other assays](ORTHOGONAL.md). Their search spaces overlap. The original publisher PDFs and transient cache files are excluded from this update.

## Reproduction

Use a fresh checkout with LF line endings or a GitHub source archive. From B_PAMPA on CPython 3.12, run the following commands with assertions enabled. Both manifest checks work offline. The study used Python 3.12.16 on Linux with the versions in [requirements-reference.txt](requirements-reference.txt). Numerical libraries use one thread per process.

~~~sh
python -m pip install -r requirements-reference.txt
python scripts/replay_reference_study.py
python scripts/replay_external.py --verify
python scripts/exact_prefix.py
python scripts/replay_external.py --download --history --workers 3 --out runs/external_01
python scripts/check_calendar.py --out runs/calendar_check.json
python scripts/external_contrasts.py --out runs/contrasts.json
~~~

Use a new output directory for each replay. The [run log](results/multicentre/replay.log) records comparison of the eleven jobs with the distributed tables. The [separate calendar check](results/multicentre/calendar_check.json) reconstructs 1,998 rows. The fixed purchase records serve as inputs to independent scoring. The replay also regenerates the designs and checks them separately. Exact byte comparison can detect platform-level precision or text differences. Omit the history flag to skip rebuilding the original screen. Raw files absent from the checkout are downloaded only with the download flag and checked by SHA-256. A changed upstream release requires the original pinned version.

| Local path | Origin |
|---|---|
| data/raw/litefold_pampa.jsonl | [CycPeptMPDB archive](https://huggingface.co/datasets/LiteFold/CycPepMPDB/resolve/0a897997d32c66c1570490d77b15ffbc4abf3410/tables/peptide_cycpeptmpdb_CycPeptMPDB_Peptide_Assay_PAMPA.csv.jsonl) |
| cache/b60/PAMPA.csv | [NPMMP-DB](https://raw.githubusercontent.com/Macrocycle-Cell-Permeability/NPMMP-DB/d6ef4dcaea859b33353048885dab4599de34e541/Data/csv/PAMPA.csv) |
| cache/swePAMPA.csv | [SWE download](https://swemacrocycledb.com/download_file_pampa/) |
| data/raw/ly2024_smiles.csv | [Ly supplementary CSV](https://pmc-oa-opendata.s3.amazonaws.com/PMC10946398.1/jm3c02162_si_002.csv) |
| cache/PMC11348715.1.xml | [Thorpe XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC11348715.1/PMC11348715.1.xml) |
| cache/jm0c01505_si_002.csv | [Golosov structures](https://acs.figshare.com/ndownloader/files/26619818) |

### Build the paper

The earlier paper and its manifest remain unchanged. Run from B_PAMPA with pdfLaTeX and BibTeX installed.

~~~sh
python manuscript/draw_external.py
cd manuscript
pdflatex external.tex
bibtex external
pdflatex external.tex
pdflatex external.tex
~~~

The output is external.pdf. The distributed copy is named Reference_Selection_External.pdf. The earlier four vector figures are included in the repository and can be regenerated by manuscript/draw_figures.py.
