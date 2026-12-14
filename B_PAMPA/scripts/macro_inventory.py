"""Prepare the structure-only inventory of a separate public macrocycle study."""
import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path
import urllib.request
import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from pair_chemistry import eligible, ROOT, identity
import formula_screen as fs
import formula_decision as fd

URL = 'https://api.figshare.com/v2/file/download/36375526'
SHA = '4c75af7cbace883dfb0bc0106fc68df99dddb765f37a88938721548982445cad'


def fetch(path, download):
    if not path.exists() and download:
        with urllib.request.urlopen(URL, timeout=90) as reader:
            raw = reader.read()
        if hashlib.sha256(raw).hexdigest() != SHA:
            raise ValueError('Wrong source file')
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(raw)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == SHA


def block(formula_file):
    assert fd.digest(formula_file) == fd.SHA
    history = set(fs.thorpe()[0].values())
    old = pd.read_csv(ROOT / 'results/multicentre/author_clusters.tsv', sep='\t')
    old_dois = set(old.url.str.lower().str.split('doi.org/').str[-1])
    history.update(pd.read_csv(ROOT/'cache/jm0c01505_si_002.csv', usecols=['SMILES String'])['SMILES String'].str.strip())
    history.update(pd.read_csv(ROOT/'data/raw/ly2024_smiles.csv', usecols=['SMILES'])['SMILES'])
    with (ROOT/'data/raw/litefold_pampa.jsonl').open() as lines:
        for line in lines:
            row = json.loads(line)['row']
            if row['Source'] in set(old.source):
                history.add(row['SMILES'])
    for filename in ['swePAMPA.csv', 'b60/PAMPA.csv']:
        t = pd.read_csv(ROOT/'cache'/filename, usecols=['Source','SMILES'])
        history.update(t[t.Source.str.strip().str.lower().isin(old_dois)].SMILES)
    masks = set()
    for s in sorted(history):
        masks.update(fs.signatures(s))
    assert len(masks) == 7771
    for s in pd.read_csv(formula_file, usecols=['variant_smiles']).variant_smiles:
        masks.update(fs.signatures(s))
    return masks


def prepare(path, formula, out):
    df = pd.read_csv(path, dtype=str, usecols=['Compound','SMILES'], keep_default_na=False)
    assert len(df) == 3600 and df.Compound.is_unique
    masks = block(formula)
    mols = [Chem.MolFromSmiles(s) for s in df.SMILES]
    assert all(m is not None for m in mols)
    keys = [Chem.MolToSmiles(m, isomericSmiles=False) for m in mols]
    counts = Counter(keys)
    status = Counter()
    rows = []
    for k,(m,key) in enumerate(zip(mols, keys)):
        if counts[key] > 1:
            status['repeated_connectivity'] += 1
            continue
        why = eligible(m)
        if why:
            status[why] += 1
            continue
        s = Chem.MolToSmiles(m)
        if fs.signatures(s) & masks:
            status['historical_overlap'] += 1
            continue
        rows.append(dict(source='2022_Rzepiela', group_id=identity('2022_Rzepiela:'+CalcMolFormula(m),'r'),
                         pair_id='a%04d'%(k+1), variant_smiles=s))
    z = pd.DataFrame(rows).sort_values(['group_id','pair_id']).reset_index(drop=True)
    n = z.groupby('group_id').pair_id.transform('size')
    train = z[n==1]
    query = z[n.between(2,12)]
    status.update(singleton=len(train), eligible=len(query), oversize=int((n>12).sum()))
    assert sum(status.values()) == len(df)
    assert set(query.group_id).isdisjoint(train.group_id)
    assert set(query.pair_id).isdisjoint(train.pair_id)
    out.mkdir(parents=True,exist_ok=True)
    for title, tbl in [('metadata',query),('singles',train)]:
        tbl.to_csv(out/(title+'.csv'),index=False,lineterminator='\n')
    info = dict(source_sha256=SHA, original_rows=len(df), structure_keys=len(counts),
                blocked_keys=len(masks), screening=status, rdkit=rdBase.rdkitVersion,
                sizes=dict(sorted(Counter(query.groupby('group_id').size()).items())),
                groups=query.group_id.nunique(), unique_products=query.pair_id.nunique(),
                metadata=fd.digest(out/'metadata.csv'), singles=fd.digest(out/'singles.csv'))
    (out/'inventory.json').write_text(json.dumps(info, sort_keys=True, indent=2)+'\n')
    print(json.dumps(info,indent=2))


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--csv', type=Path, default=ROOT/'cache/jm1c02090_si_001.csv')
    parser.add_argument('--download',action='store_true')
    parser.add_argument('--formula',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    if not __debug__:raise RuntimeError('Enable assertions.')
    fetch(args.csv, args.download)
    prepare(args.csv,args.formula,args.out)
