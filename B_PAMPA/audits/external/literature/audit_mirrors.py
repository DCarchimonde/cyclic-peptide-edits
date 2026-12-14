"""Retrospective graph overlap check. Only SMILES fields enter the analysis."""
import argparse, csv, hashlib, io, json, urllib.request
from collections import Counter
from functools import lru_cache
from pathlib import Path
from zipfile import ZipFile
from rdkit import Chem, rdBase

SOURCES = {
    'PCPpred_dataset.zip': ('https://raw.githubusercontent.com/raghavagps/PCPpred/7aa953bb4f5986e2c8a50f4e07ff3457fb025636/dataset.zip', '86ece92d4fa1fe1400cad7e3629199d7f6306ad9c0816da4fb3f7ce2a1b82607'),
    'CycPerm_dataset.csv': ('https://raw.githubusercontent.com/YuHsin-Chen1221/CycPerm/923294fcf8f9f488535fb8d8a74588d735635cf7/data/pampa/dataset.csv', '173feddad5d5a9517b17857133142fb812b16ecf053bc4f4c1f7f56508a150f7'),
}
ALIASES = {
    'CycSite': 'https://raw.githubusercontent.com/leochenminrui/CycSite/73332f97403a0cf6ac90a629636243ffe29037b2/data/raw/CycPeptMPDB_Peptide_Assay_PAMPA.csv',
    'PepADMET-Dataset': 'https://raw.githubusercontent.com/Chemit797/PepADMET-Dataset/b353216c2896f079321483ca5da09fe599c7bb6a/cycpeptmpdb/CycPeptMPDB_Peptide_Assay_PAMPA.csv'
}
REF = {'raw/litefold_pampa.jsonl':'af478487cffd11d79d0554662fccff40d4bdba9377d70d9ea6087a46db33db20','processed/pampa.csv':'7993ebce90c21d5542e65ac3a6a62aab5b83b712d3d6ebed1bdeec21f3307f9f'}

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def files(directory):
    directory.mkdir(parents=True, exist_ok=True)
    for name,(url,pin) in SOURCES.items():
        path=directory/name
        if not path.is_file():
            with urllib.request.urlopen(url,timeout=75) as response:
                path.write_bytes(response.read())
        if digest(path)!=pin:
            raise ValueError(f'Changed input {name}')

def project(handle,field):
    reader=csv.reader(io.TextIOWrapper(handle,encoding='utf-8-sig',newline=''))
    column=next(reader).index(field)
    for row in reader:
        if row:
            yield row[column]

@lru_cache(maxsize=None)
def canonical(s):
    m=Chem.MolFromSmiles(s)
    return None if m is None else Chem.MolToSmiles(m,canonical=True,isomericSmiles=True)

def summarize(name,values,ref,mirror):
    counts=Counter(canonical(x) for x in values)
    graphs=set(counts)-{None}
    return (name,sum(counts.values()),counts[None],len(graphs),len(graphs&ref),
            len(graphs&mirror),len(graphs-ref-mirror),rdBase.rdkitVersion)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data',type=Path,required=True,help='B_PAMPA/data')
    p.add_argument('--cache',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--check-aliases',action='store_true',help='Retrieve and byte-compare two additional CSV mirrors')
    a=p.parse_args()
    files(a.cache)
    for path,pin in REF.items():
        if digest(a.data/path)!=pin:
            raise ValueError(f'Changed reference {path}')
    with (a.data/'raw/litefold_pampa.jsonl').open() as f:
        mirror={canonical(json.loads(r)['row']['SMILES']) for r in f}
    with (a.data/'processed/pampa.csv').open('rb') as f:
        ref=set(map(canonical,project(f,'smiles')))
    rows=[]
    with ZipFile(a.cache/'PCPpred_dataset.zip') as archive:
        if a.check_aliases:
            raw=archive.read('dataset/CycPeptMPDB_Peptide_Assay_PAMPA (5).csv')
            for alias,url in ALIASES.items():
                with urllib.request.urlopen(url,timeout=100) as source:
                    if source.read()!=raw:
                        raise ValueError(f'Mismatched alias {alias}')
                print(f'{alias} byte-identical')
        for name in ['CycPeptMPDB_Peptide_Assay_PAMPA (5).csv','Train.csv','Test.csv']:
            with archive.open('dataset/'+name) as f:
                rows.append(summarize('PCPpred/'+name,project(f,'SMILES'),ref,mirror))
    with (a.cache/'CycPerm_dataset.csv').open('rb') as f:
        rows.append(summarize('CycPerm/data/pampa/dataset.csv',project(f,'processed_smiles'),ref,mirror))
    with a.out.open('w',newline='') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(['table','rows','invalid','distinct_graphs','in_snapshot','in_mirror','outside_union','rdkit'])
        writer.writerows(rows)

if __name__=='__main__':
    main()
