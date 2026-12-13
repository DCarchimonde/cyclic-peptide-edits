# Can another published study run the eight-pair comparison?

The sources checked here did not yield eight eligible reference backbones plus a separate query set. No external endpoint was scored.

## B97 workbook

[Koch et al., J. Med. Chem. 2024](https://doi.org/10.1021/acs.jmedchem.4c01956) identify JT-7 and JF-10c as newly synthesized series in the Experimental Section. The [versioned workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11571107.1/jm4c01956_si_002.xlsx) mixes assays and prior series. Its 16,689,278 bytes match both B90 hashes. Worksheet 4 alone expands to 155,209,541 bytes, exceeding B90's 64 MiB per-member cap.

B97 checked 12 sheets, found eight named SMILES columns and recovered no two-site choices in any single column under the reversible-edit definition, including with inferred parents. The original [status](book26_status.json) remains `REVIEW`. The follow-up below explains the two skipped cells.

| Series | Structure check | What the sheet supports |
|---|---|---|
| JT-7, sheet 6 | X20 and X48 contain `n/a`. None of 186 available strings has the target N-methyl motif. | No PAMPA header detected. No site choice recoverable from those structures. |
| JF-10c, sheet 9 | 54 entries reduce to 42 distinct stereochemical graphs. All 42 match the existing 7,298-record mirror. | PAMPA heading present. Zero eligible two-site choices. |

See [column coverage](book26_sheets.csv), [graphs and overlap](book26_groups.csv) and [follow-up counts](source_checks.json). The checks cover named columns. Repeated structures across columns cannot be counted as independent compounds.

## B65 secondary series

[L’Exact et al., BBA Biomembranes 2023](https://pubmed.ncbi.nlm.nih.gov/37400050/) describe PAMPA on semipeptidic macrocycles and report 56 synthesized compounds. [NPMMP-DB](https://github.com/Macrocycle-Cell-Permeability/NPMMP-DB/blob/d6ef4dcaea859b33353048885dab4599de34e541/Data/csv/PAMPA.csv) assigns 58 distinct compound IDs and graphs to this DOI under one assay description. The database identifies the original endpoint as minus log Peff and its standardized endpoint as log Peff. The source of the two-count difference and row-level censoring remain unresolved.

Rechecking all 14 parent-to-variant links in B65 yielded six menus on three stripped backbones. ML06 links to ML46, ML47 and ML48, which themselves appear as parents. ML50, ML51 and ML53 each occur in two menus. [Ly et al., Table 5](https://doi.org/10.1021/acs.jmedchem.3c02162) cite ML102 from this paper. ML102 is outside the six menus. The shared investigators with [Le Roux et al.](https://pubmed.ncbi.nlm.nih.gov/32453569/) and database overlap checks alone cannot establish measurement independence. The [frozen panels](../../scripts/secondary_seal.py) remain secondary site-ranking examples.

## Two more identity checks

The [B91 workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13661285.1/41589_2026_2237_MOESM3_ESM.xlsx) allows a more precise reading of supplementary Fig. S21. On sheet 33, the caption in A1 together with A4 and A15 assigns panel a to PAMPA and panel b to Caco-2. The same three peptide labels appear in each section (23, 30 and 30a). The [article](https://doi.org/10.1038/s41589-026-02237-7) describes the tagged methylated analog 23b-CA in a separate cell assay. Its label is absent from the PAMPA set. These names alone establish no same-parent site comparison.

[Ghosh et al., Fig. 4](https://doi.org/10.1038/s41467-023-41748-y) do report a five-way PAMPA comparison. In the pinned mirror, 10 and 10g–10k match the six stereochemical graphs in the existing [Hosono panel](../hosono_panel/README.md), in the order CP1, MP3, MP4, MP5, MP1, MP2. Four also match 2015_Wang. The [identity report](source_identity.json) records the exact matches in those two source groups. The database label `2020_Hosono` denotes the snapshot group. Structure overlap rules out a new scaffold test regardless of whether the studies measured these structures separately.

## Reproduce

From `B_PAMPA`, run the standalone follow-up using the public sources. The second command checks identities, and the third reproduces the historical B97 inventory. Both require `data/processed/pampa.csv` and the [pinned LiteFold mirror](https://huggingface.co/datasets/LiteFold/CycPepMPDB/resolve/0a897997d32c66c1570490d77b15ffbc4abf3410/tables/peptide_cycpeptmpdb_CycPeptMPDB_Peptide_Assay_PAMPA.csv.jsonl) at `data/raw/litefold_pampa.jsonl`.

```bash
python scripts/source_followup.py --out runs/source_check
python scripts/source_identity.py --out runs/source_check
python -c "import sys,pathlib; sys.path.insert(0,'scripts'); import workbook_26 as b; print(b.main(pathlib.Path('runs/book97'),1))"
```

For local inputs, the first command accepts `--workbook` and `--npmmp`, and the second accepts `--book91`. All require matching SHA-256 digests. Use a fresh output directory. Only structure and metadata checks run. The workbook and NPMMP table stay outside the reports.
