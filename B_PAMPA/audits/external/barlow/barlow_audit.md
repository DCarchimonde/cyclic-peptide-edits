# Barlow 2020 | PAMPA records 2395, 2396 and 2400–2402

All five values are quantitative Papp measurements from the same reported PAMPA protocol. The mirror matches every site assignment and rounded log value. The paper draws one shared side-chain stereocentre inconsistently. Preserve the mirror convention for a locked database replay and test the effect of omitting this entire source when requiring unambiguous stereochemistry.

## Assay and identity

[Barlow et al., ACS Chemical Biology 2020](https://doi.org/10.1021/acschembio.0c00218), Figure 1 and pp. 2072–2073, place all five compounds in the original N-methylation series. Figure 1A shows 2 and 3. Figure 1B shows 7–9. The polar analogues and cleavable derivatives appear separately in Table 2. [Supporting information](https://doi.org/10.1021/acschembio.0c00218.s001), Table S2 on pp. 3–5, gives the quantitative values and uncertainty. Page 10 describes a single cell-free Pion Stirwell assay with acceptor-side LC–MS UV readout. The Caco-2 assay has its own section. For each of these five compounds Table S2 reports 100% remaining in a separate 24-hour pH 7.4 buffer stability test. The PAMPA column measures the designated compound. It does not report a cleavage product or a stability-adjusted value.

| Compound | Mirror ID | Sites from Figure 3 | Papp ± SEM (10⁻⁶ cm/s) | log10(cm/s) | Mirror |
|---|---|---|---:|---:|---:|
| 2 | 2395 | 4 | 1.0 ± 0.2 | −6.00000 | −6.00 |
| 3 | 2396 | 2, 4 | 5.5 ± 0.2 | −5.25964 | −5.26 |
| 7 | 2400 | 2, 3 | 3.6 ± 0.2 | −5.44370 | −5.44 |
| 8 | 2401 | 3, 4 | 4.9 ± 0.6 | −5.30980 | −5.31 |
| 9 | 2402 | 1, 4 | 5.4 ± 0.2 | −5.26761 | −5.27 |

Table S2 reports three independent experiments per mean. The gap between 3 and 9 is 0.1 on the linear scale, smaller than either SEM. The score reflects reported means with no claim of a resolved ordering. Compound 2 is the recorded parent for 3, 8 and 9. The other two menus reuse products within this same backbone.

## Two annotation discrepancies

The formula and methyl positions in the characterization panels on S12, S13 and S17–S19 agree with the mirror. For 7, Table S2 prints a molecular weight of 556. Panel S17 reports C30H55N5O5 and a protonated peak at m/z 566.4285, consistent with its dimethylated isomers.

At the isoleucine side-chain carbon, Figure 3 shows the left structure as S and the cyclic product as R. Figure 1 also depicts R. The S2 drawings leave this centre unspecified. The mirror encodes S throughout. To check the drawings, assign priorities α-carbon, ethyl, methyl, hydrogen. In both Figure 3 drawings methyl recedes and hydrogen points toward the viewer. The α-carbon to ethyl to methyl sequence is clockwise on the left and counterclockwise on the right, requiring inversion in both cases. The N-methyl positions agree across sources. The measured material's absolute configuration at this centre remains unverified.

## Reproduction

Run `python audit_barlow.py data/raw/litefold_pampa.jsonl` with the script path adjusted as needed. RDKit and Poppler pdftotext are required. Use `--article` and `--si` for local copies. The script verifies source hashes, table entries, conversion, graph features and the orientation of manually transcribed figure coordinates. The drawing and mass panels were read visually.

| Source | SHA-256 |
|---|---|
| [Article via Monash](https://researchmgt.monash.edu/ws/portalfiles/portal/670445915/319509223-oa.pdf) | `6955f087c1e41f281c33cb3c5248bb1b70e06fc3a858e30fae12991a92bc740a` |
| [ACS supporting PDF](https://ndownloader.figshare.com/files/23992142) | `6197e01918c55f9bccb1765d52e09bd8821174eb2c8d474c74b70b1306d74116` |
| CycPeptMPDB PAMPA mirror JSONL | `af478487cffd11d79d0554662fccff40d4bdba9377d70d9ea6087a46db33db20` |
