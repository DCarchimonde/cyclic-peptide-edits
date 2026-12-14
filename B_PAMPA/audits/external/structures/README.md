# Rechecking omitted PAMPA site choices

The June 2026 NPMMP release adds one **distinct Thorpe backbone** to the study's previous two menus. It still leaves Thorpe with only two backbones across three menus. Every other source in these tables outside Townsend and Kelly has at most three eligible backbones. The target comparison needs eight distinct binary reference backbones and a separate query in a single study.

## Source findings

- [Thorpe et al., Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11348715/#tab1) reports log Papp with SD for 1.4 and two products, adjacent 1.2 and alternating 1.3. The ring has four esters and four amides. Series 4 and 5 have eight amides. The old B40 implementation in `scripts/thorpe_panels.py` covers 4.5 and 5.5. The three free N atoms of 1.4 give two products. Canonical zero-based positions 26 and 54 both give 1.2, and 40 gives 1.3. NPMMP labels the raw endpoint “Minus_Log Papp” but all three value fields match the sign of the printed **log Papp**. Do not negate them. Use the printed log Papp column throughout. The separate percent-diffusion discussion is inconsistent for 1.4.
- [Ghosh et al., Fig. 4b and Supplementary Tables 1–2](https://doi.org/10.1038/s41467-023-41748-y) describe measurements of the parent 10 and synthesized 10g–10k. The [source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10539501.1/41467_2023_41748_MOESM4_ESM.zip) shows three finite positive measurements per compound and no explicit censor markers. The reported Avg differs from the arithmetic mean at relative tolerance 1e-6 for 10, 10g, 10h and 10k. All six graphs overlap the Hosono set, and four also occur in Wang. Treat them as same-structure measurements.
- [US9409952B2](https://patents.google.com/patent/US9409952B2/en) belongs to the [WO2013100132A1 family](https://patents.google.com/patent/WO2013100132A1/en). Table 11-1 identifies DP-701/702 as positional isomers. Both are point measurements in Table 11-5 under one iPAMPA Pe procedure. Plate assignments are unavailable. The common parent is inferred. Record 667 also refers to Ohta. The older protocol-review table already includes the pair. The patent lists five IDs absent from the mirror. A literal token comparison including them still found only DP-701/702. Wrapped tokens and inconsistent spelling limit that diagnostic.

## Full Thorpe reconstruction

The structure-only script `thorpe_inventory.py` transcribes [Fig. 2B](https://pmc-oa-opendata.s3.amazonaws.com/PMC11348715.1/d4sc02758b-f2.jpg) in figure order, with M for NMe, H for NH and O for ester oxygen. It canonicalizes 28 labels to 25 distinct structures on six demethylated backbones. All seven NPMMP graphs and six B40 graphs match. Figure 2B gives MW 851.56 for 2.1, while the assigned graph gives 852.12. The discrepancy does not involve a two-site choice.

- Only 1.4, 4.5 and 5.5 are observed parents with two options. The products 4.2 and 5.2 also share four possible unobserved parents. The four reconstructions reuse the same measured pair.
- Within series 2 and 3 the 2.4 → 2.2/2.3 alternatives would exchange NH and O, and 3.4 → 3.2/3.3 would exchange NMe and O. These changes alter the ring heteroatoms. The cross-series 2.2 → 3.2 and 2.3 → 3.3 each need two methyl changes, and 2.4 → 3.4 needs three. Only 2.1 → 3.1 is a single N-methyl change across the two series, leaving one option.

## Structural audit

`screening.py` uses structures and identity fields only. It removes atom maps and collapses equivalent canonical isomeric graphs within each source. The strict screen requires connected stereospecified macrocycles and a reversible backbone N-methyl edit with the three consecutive C(O)–N–Cα–C(O) bonds in a common ring of at least nine atoms. Each of at least two distinct products must map to a different N atom of the same canonical parent. The parent can be absent. Source-level counts are upper bounds before assay, censoring, sublibrary and query exclusions. There is no scoring.

| Table | Rows | Source groups including development | Strict menus outside development | Sources with menus | Largest binary backbone count in one source |
|---|---:|---:|---:|---:|---:|
| LiteFold CycPeptMPDB | 7,298 | 42 | 25 | 14 | 3 |
| NPMMP March 2025 | 3,767 | 29 | 8 | 2 | 2 |
| NPMMP June 2026 | 3,985 | 46 | 12 | 4 | 3 |

The source counts use the original structure column. The standardized NPMMP column gives the same totals. Overlapping releases and columns are kept separate. Neither NPMMP column nor LiteFold yielded eight binary backbones in a source under any diagnostic.

- `results/source_bounds.csv` separates strict, alpha (drops the common-ring condition), amide (any neutral N-methyl amide), any_N (neutral N-methyl including linkers), unassigned (also allows missing stereo), and flat (connectivity only). The first two strip all matching alpha-amide methyls to identify backbones. Broader diagnostics strip all neutral N-methyls. Binary counts use exactly two products. Observed counts require a parent record. The separate sequence scan normalizes recognized N-methyl tokens and circular rotations. None of its 25 LiteFold groups adds an unconfirmed site choice.
- `results/strict_menus.csv` provides record IDs and one canonical N index per distinct product. The three overlap columns show counts of unique matches in the order whole graph, demethylated backbone, stereo-stripped graph, stereo-stripped backbone. Each includes the parent, even when inferred. The prior-secondary overlap column uses LiteFold's Ly, Hosono and Ghosh source records. The source flag also covers NPMMP's Ly, Thorpe and L’Exact papers. A publication flag can coexist with a previously untested backbone. A blank parent record denotes an inferred parent. A flagged ID has an upstream Same_Peptides_ID cross-reference.
- `matched_prior_pair_edges` counts links in the pre-existing project edits and protocol-review tables using source and canonical IDs. Their inclusion criteria used response quality. Missing edges therefore do not establish usable new quantitative measurements. In particular, the structural searches recover Ramalho 2376 → 2378/2379 and Golosov 5645 → 5647/5650. Each study supports at most one strict backbone. Golosov 5647 → 5646/5649 loses one option under the common-ring check. Furukawa has 144 backbones with an observed single option and no strict two-site menu.
- `source_checks.py` separately verifies the three publications above. Only this targeted verification inspects selected measurement fields. `results/source_checks.json` gives provenance, field conventions, mapping multiplicity and censor markers. It contains no effect estimates or ranking.

## Reproduction

Use the project checkout at `8773a08697f50b9e4fdfcf8fba8f80ceb8c1abbb` with the repository Python dependencies and openpyxl. From B_PAMPA, set AUDIT to this directory. Materialize the pinned [LiteFold](https://huggingface.co/datasets/LiteFold/CycPepMPDB/tree/0a897997d32c66c1570490d77b15ffbc4abf3410/tables) file at `data/raw/litefold_pampa.jsonl`, [March NPMMP](https://github.com/Macrocycle-Cell-Permeability/NPMMP-DB/blob/d6ef4dcaea859b33353048885dab4599de34e541/Data/csv/PAMPA.csv) at `cache/b60/PAMPA.csv`, and [June NPMMP](https://swemacrocycledb.com/download_file_pampa/) at `cache/public_source_recheck/swe.csv`. Checksums are in `results/status.json`. The live download may change.

```bash
python "$AUDIT/screening.py" --out runs/site_source_replay
python "$AUDIT/thorpe_inventory.py" --out runs/site_source_replay
python "$AUDIT/source_checks.py" --out runs/site_source_replay/source_checks.json
```

The last script fetches the article XML, original workbook archive and US patent. For offline replay use `--local` with a folder containing the matching files named as in `source_pins`. All scripts accept `--root` and `--june` for alternate paths. Use an empty output directory.
