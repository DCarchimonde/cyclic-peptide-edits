# Equal-formula panels in six additional PAMPA sources

The protected update reduced mean log regret from 0.242141 to 0.099944 under the source-wise budget. Both simpler allocation controls achieved slightly lower regret. The pooled 10-read plan reached 0.036864, exactly matching the exposure control. This experiment separates two questions. Moving probability away from a directly measured inferior option improves the original recommendation under the stated observation model. Choosing which options to measure involves an additional prediction problem.

## Target population

The [analysis specification](https://github.com/DCarchimonde/cyclic-peptide-edits/tree/a7f030ffe62b9cc0352f1dd1ddb2d9c3b84bc309/B_PAMPA/results/value) and direct purchase schedules were archived before this scoring run. The source databases had been screened in previous studies. This is a retrospective extension to a broader choice among equal-formula macrocycles with ring amides. The original methylation-site task has a different target population.

| Publication or patent | Archive | Menus | Options | Reported utility |
|---|---|---:|---:|---|
| [García-Pindado 2018](https://doi.org/10.1002/bip.23112) | CycPeptMPDB mirror | 1 | 3 | PAMPA log₁₀ cm/s |
| [Wang 2021](https://doi.org/10.1021/acs.jmedchem.1c00775) | CycPeptMPDB mirror | 1 | 2 | PAMPA log₁₀ cm/s |
| [Lee 2022](https://doi.org/10.1016/j.bmc.2022.116862) | CycPeptMPDB mirror | 6 | 17 | PAMPA log₁₀ cm/s |
| [Hekking 2024](https://doi.org/10.1021/acs.jmedchem.3c02206) | SWE | 1 | 2 | Log Peff |
| [Luesch 2025](https://patents.google.com/patent/WO2025085756A1/en) | SWE | 2 | 4 | Log Papp |
| [Cooper 2026](https://doi.org/10.1021/jacs.6c01490) | SWE | 5 | 12 | Log Peff |

We examined 7,298 CycPeptMPDB records, 3,767 NPMMP records and 3,985 SWE records, including overlaps. All 18 SWE options fall within the 198 rows previously flagged as unmatched in results/public_source_recheck/public_source_delta.csv. The older NPMMP Miyachi groups recur in SWE and share author keys with the earlier publications. The screen excludes repeated canonical records, graphs with unspecified potential stereochemistry, and non-point readings according to the filed rules. The eligibility filter requires a macrocycle with at least nine atoms and at least three amide matches involving atoms on macrocycles. Group sizes after filtering are two or three. A formula match can include positional and stereochemical variation.

The historic block contains 7,771 stereo-independent graph keys derived from source molecules, single demethylations and stripped cores. It includes the 18 earlier source keys, independently supplied Golosov and Ly structures and the Thorpe reconstruction. The screen checks candidate graphs and derived keys against the block. No retained target matches it. Structural separation applies to these graph definitions.

For the authorship audit we compared normalized surname and first initial from Crossref, including the Hosono journal version as well as its preprint. The patent comparison uses the [US member of the earlier Chugai family](https://patents.google.com/patent/US9409952B2/en) and the Luesch record. We found no shared author or inventor key between retained sources or with the earlier roster. Name normalization can miss aliases or merge distinct people. Wang 2021 and Golosov share a Novartis affiliation. Distinct publication teams do not establish independent laboratories or instrumentation.

For each menu the greater recorded log value is preferable. All 18 standardized SWE values agree with log₁₀(raw value) − 6 to within 5 × 10⁻¹⁰. The Hekking and Luesch files specify 10⁻⁶ cm/s for raw data. The Cooper raw unit column is empty. We checked the [publisher supplement](https://doi.org/10.1021/jacs.6c01490.s001) after scoring. Table S2 on pages 45–46 exactly reproduces all 12 archived raw means, and Figure S12 on page 47 identifies the scale as 10⁻⁶ cm/s. We retain the specified omission of this study. Only differences within a source-specific menu enter regret. The extraction verifies archive fields and does not establish experimental comparability across sources.

### Post hoc check of measurement variation

Cooper Table S3 on page 48 contains the authors’ filtered observations. The 12 matched compounds provide 34 numerical well values, two to five per compound across one to four experiments. Six compounds have observations in only one experiment. The recalculated arithmetic means and sample standard deviations agree with Table S2 to its printed precision. The median within-compound coefficient of variation was 18.2%, ranging from 1.8% to 123.8%. Nine of twelve compounds span more than 0.10 log₁₀ units across wells. For those compounds a single common value cannot place all individual well readings within ±0.05. These ranges do not quantify error in a reported mean.

For a ranking check we restricted each menu to experiments with at least one available observation per option and averaged available values per option within experiment. Five of six menu-by-experiment winners match the archive winner. One three-option menu changes its winner in its only shared experiment. Only one menu had two shared experiments. Its winner agreed in both. This is the binary menu purchased in the local kernel plan, whose prior already picked that winner. The same readings contribute to the archived means, limiting the check to descriptive repeatability.

## Fixed-budget results

Each publication has weight 1/6 and its menus share that weight equally. The local allowance is one quarter of options rounded up with a minimum of two reads per source. The resulting allowance is 16 of 40. The pooled allowance is ten of forty with no source minimum. Each purchase has unit cost. The following are the original forward-order results at radius zero.

| Prior | Allocation | Local reads | Local regret | Pooled reads | Pooled regret |
|---|---|---:|---:|---:|---:|
| Product kernel | None | 0 | 0.242141 | 0 | 0.242141 |
| Product kernel | Protected design | 14 | 0.099944 | 10 | 0.036864 |
| Product kernel | Exposure | 14 | 0.098555 | 10 | 0.036864 |
| Product kernel | Complete menus | 13 | 0.096333 | 9 | 0.099944 |
| Uniform | None | 0 | 0.218596 | 0 | 0.218596 |
| Uniform | Protected design | 15 | 0.071068 | 10 | 0.055204 |
| Uniform | Exposure | 15 | 0.101346 | 10 | 0.085759 |
| Uniform | Complete menus | 13 | 0.101902 | 9 | 0.086188 |

All three allocation strategies use the same protected decision after the readings. The primary kernel prior has higher regret than uniform choice before purchases. Its hit rate increased from 0.411111 to 0.744444 locally and 0.827778 in the pooled analysis. All local gains for this prior arose in García-Pindado, Wang and Hekking. Wang and Hekking each have one binary menu and the local budget buys both options. These two sources explain almost the entire local gain. The remaining four sources had local regret of 0.151166 before measurement and 0.149916 afterwards.

At error radius 0.05, the hypothetical protected lower bound on improvement was 0.116364 locally and 0.171111 pooled. This bound assumes all purchased errors are within that radius. The archived observations alone cannot verify the assumption.

## Source and tie sensitivity

| Included sources | Status | Prior regret | Protected local regret | Protected pooled regret |
|---|---|---:|---:|---:|
| CycPeptMPDB only | Specified | 0.151667 | 0.050000 | 0.050000 |
| SWE only | Specified | 0.332616 | 0.149888 | 0.149888 |
| Omit Cooper | Specified | 0.276333 | 0.105696 | 0.105696 |
| Omit Wang | Post hoc | 0.230570 | 0.119933 | 0.044237 |
| Omit Wang and Cooper | Post hoc | 0.270416 | 0.132120 | 0.132120 |
| Omit Wang and Hekking | Post hoc | 0.151166 | 0.149916 | 0.055296 |

Omissions keep the kernel prior and the other sources' local plans fixed. Pooled omissions rebuild the allocation at one quarter of retained options rounded up. The last row removes both fully affordable two-option sources. These analyses share observations.

The specified reversal of inventory order changed local kernel exposure regret from 0.098555 to 0.027142 and completion regret from 0.096333 to 0.027975. The protected design retained its 0.099944 result. To isolate this sensitivity we subsequently enumerated all feasible source-wise and pooled allocations at radius zero. Among objectives within 10⁻¹² of the maximum we kept all sets with minimum cost, giving each such set equal probability. The local calculation uses the Cartesian product of the six independent sets of optimizers. There are 110,592 feasible local combinations and 185,685 pooled subsets in this analysis. A single purchase in a menu is excluded as in the original design.

| Kernel plan | Local optima | Local mean regret | Local range | Pooled optima | Pooled mean regret |
|---|---:|---:|---:|---:|---:|
| Protected design | 1 | 0.099944 | 0.099944–0.099944 | 1 | 0.036864 |
| Exposure | 700 | 0.060459 | 0.009722–0.099944 | 1 | 0.036864 |
| Complete menus | 30 | 0.064237 | 0.027975–0.099666 | 2 | 0.068404 |

The primary local kernel design therefore loses to every tied minimum-cost completion optimizer. Under the uniform prior, local regret averaged over ties was 0.071346 for the protected design, 0.073893 for exposure and 0.094633 for completion. The empirical ranking depends on the prior and cost convention.

## Reproduction

Use the environment and pinned input preparation in EXTERNAL_VALIDATION.md. Run these commands from B_PAMPA. Keep generated structures and outcome files local. The distributed records identify source options and decisions without redistributing the source files.

~~~sh
mkdir -p runs/formula/checked
python scripts/formula_screen.py --roster results/value/formula/formula_authors.csv --metadata runs/formula/metadata.csv --audit runs/formula/checked/screen.csv
python scripts/formula_decision.py freeze --metadata runs/formula/metadata.csv --out runs/formula/frozen
python scripts/formula_outcomes.py --metadata runs/formula/metadata.csv --outcomes runs/formula/outcomes.csv --audit runs/formula/checked/units.json
python scripts/formula_decision.py score --outcomes runs/formula/outcomes.csv --frozen results/value/formula/frozen --out runs/formula/checked
python scripts/formula_ties.py --metadata runs/formula/metadata.csv --outcomes runs/formula/outcomes.csv --frozen results/value/formula/frozen --results runs/formula/checked
python scripts/formula_cooper.py --download --manifest results/value/formula/frozen/manifest.csv --out runs/formula/checked/cooper.json
python scripts/formula_source_checks.py --metadata runs/formula/metadata.csv --outcomes runs/formula/outcomes.csv --frozen results/value/formula/frozen --results runs/formula/checked
~~~

The optional Cooper check retrieves the pinned source PDF in memory. For offline use, supply the same PDF with --pdf instead of --download. The frozen order file is used for scoring. The second command independently regenerates plans for comparison. The source table and official schedules carry cryptographic checksums. The independent score calculation follows each unit of prior probability through the protected update and checks regret, gains, lower bounds, hits and changed-menu counts. All 5,688 rows matched to within 10⁻¹⁵. The additional tie enumeration recomputes the acquisition objective with scalar Gaussian functions and pairwise RDKit similarities.
