# Historical structure filter

This folder identifies a frozen set of 27,163 distinct non-isomeric molecular graphs for exclusion from subsequent evaluations. No subsequent evaluation data were read to create the set. The file contains SHA-256 digests of canonical SMILES, one lowercase hexadecimal digest per line, in ascending order with LF endings. No raw structures or scores are included. Hashing provides deterministic matching, not molecule confidentiality.

## Use

Run **python -B verify.py** here for an offline integrity check. To test a valid input string, use RDKit 2026.09.3 and compare the following digest with the set of lines in old.txt.

~~~python
from hashlib import sha256
from rdkit import Chem
m = Chem.MolFromSmiles(smiles)
assert m is not None and m.GetNumAtoms()
graph = Chem.MolToSmiles(m, isomericSmiles=False)
finger = sha256(graph.encode('utf-8')).hexdigest()
~~~

Do not include a newline in the SMILES when hashing. Enantiomers, many other stereoisomers and isotopologues can collapse to a common key. A different salt, protonation state, tautomer or multicomponent representation can give a distinct key. No neutralization, fragment selection, tautomer merging or scaffold exclusion is implied.

## Coverage

The sections refer to the earlier study *Lower regret can mean fewer exact hits in molecular screening*. Archived structures enter this filter in the order shown. Counts in the right column are cumulative unions.

| Historical source | Distinct keys so far |
|---|---:|
| S13–S14 held-out thermal, solubility, lipophilicity and retention decisions | 3,105 |
| S17, S18 and S23 held-out physical-property and positional decisions | 13,601 |
| S28 scaffold and secondary formula tests, 1,274 distinct keys before overlap | 14,723 |
| Entire S28 input files, including fitting, calibration and excluded rows | 17,837 |
| Entire DeepDTA Davis and KIBA ligand inventories and PKIS2 Table S4 | 20,507 |
| All 642 FreeSolv source entries | 20,707 |
| CycPeptMPDB PAMPA and both ends of 4,322 edits | 23,056 |
| Rzepiela, Golosov, Ly, NPMMP, SWE, LiteFold, Thorpe and S22 structures | 27,163 |

There are 637 non-isomeric keys among 645 PKIS2 records. The previous assay study kept 640 distinct isomeric compounds. The distinction follows from the identity rule. Counting the full KIBA catalogue is deliberately more conservative than excluding only the 32 ligands in the earlier ranking comparison. The full S28 sources include entries used outside the evaluated groups. Historical physical-property fitting libraries were not comprehensively screened. A match-free evaluation excludes exact overlap with this list under the specified identity rule. It does not establish that scaffolds, laboratories, parent series, or all molecules ever used for training are independent.

## Rebuilding the historical list

The current evaluation can use old.txt directly. A source-level reconstruction additionally requires a local copy of [the B_PAMPA archive](https://github.com/DCarchimonde/cyclic-peptide-edits/tree/f9bbc24347b44dd432848908f0207aeef86be6d0/B_PAMPA) with the earlier S25–S31 extension applied under synthesis/general. Supply the previous caches in the locations listed by the sources field in audit.json, with exactly the recorded checksums. This includes 54 historical input or plan files. External tables retain their original licenses and are not distributed here. The earlier replay instructions under synthesis/REPLAY.md, synthesis/advance/README.md, synthesis/advance/peptide/overlap.py, synthesis/general/bio/README.md, synthesis/general/panel/source.py and synthesis/general/independent/replay.py identify the external inputs. For the FreeSolv snapshot see results/value/freesolv/audit.json. Use the prior Python 3.12 environment with assertions enabled and openpyxl, pandas, SciPy, scikit-learn and RDKit installed.

~~~sh
python -B rebuild.py /path/to/B_PAMPA output
cmp old.txt output/old.txt
cmp audit.json output/audit.json
~~~

The rebuild reads historical plans and source records only. It checks the two earlier non-isomeric union counts, compares predicted S28 group membership to the recorded indices and checks the intersections of all ten S28 test inventories with the earlier 13,601-key set. The source-level rebuild exports per-inventory counts and checksums in audit.json. The file old.txt has SHA-256 d87c3c17db67b8a1a6bc597194811ac0e8e7c7697923d7eb6ff8b2fe666b216a.
