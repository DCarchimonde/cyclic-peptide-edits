"""One-time numerical extraction for Figure 4. Plot-only users need fig4.py and data/f4.
To repeat extraction, run python -B plots/extract4.py /path/to/B_PAMPA /path/to/cache
using the synthesis/general study extension and SangsterLogP Datasets.xlsx cache."""
from pathlib import Path
import sys, json, csv, hashlib, shutil, math
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor
base=Path(__file__).resolve().parents[1]
b=Path(sys.argv[1]).resolve()
cache=Path(sys.argv[2]).resolve()
dest=base/'data'/'f4'
dest.mkdir(parents=True,exist_ok=True)
p=b/'synthesis/advance/positions'
s=b/'synthesis/general/struct'
sys.path.insert(0,str(p))
from lock_site import sang,files
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def read(f):return list(csv.DictReader(f.open()))
assert sha(cache/'Datasets.xlsx')==files['Datasets.xlsx']
m=json.loads((p/'frozen/manifest.json').read_text())
assert sha(p/'frozen/site.json')==m['site']['hash']
for q in ['site','aq']:
    assert m[q]['old_ties']==m[q]['menus'] and m[q]['new_top_ties']==0
r=sang(cache)
sample=json.loads((p/'frozen/site.json').read_text())[0]
g=read(s/'frozen/orders.csv')
assert g[0]['group']=='0' and g[0]['src']=='site' and len(sample['idx'])==8
parent='O=c1cc(-c2ccccc2)oc2ccccc12'
mol=Chem.MolFromSmiles(parent)
positions={}
for k in [2,9,8,7,12,13,14,15]:
    mm=Chem.RWMol(mol)
    mm.AddBond(k,mm.AddAtom(Chem.Atom(8)),Chem.BondType.SINGLE)
    Chem.SanitizeMol(mm)
    positions[Chem.MolToSmiles(mm)]=k
assert len(positions)==8
items=[]
for idx in sample['idx']:
    sm,y,_=r[idx];k=Chem.MolToSmiles(Chem.MolFromSmiles(sm))
    items.append(dict(index=idx,logP=-y,atom=positions[k],key=k))
assert len(set(o['atom'] for o in items))==8
Chem.Kekulize(mol);rdDepictor.Compute2DCoords(mol)
sites=np.array(mol.GetConformer().GetPositions())[:,:2]
th=np.pi-np.arctan2(*(sites[3]-sites[4])[::-1])
sites=sites@np.array([[np.cos(th),np.sin(th)],[-np.sin(th),np.cos(th)]])
sites-=sites.mean(axis=0)
bonds=[(x.GetBeginAtomIdx(),x.GetEndAtomIdx(),x.GetBondTypeAsDouble()) for x in mol.GetBonds()]
obj=dict(parent=parent,selection='site group 0, first archived group and unique group of size eight',
         entries=items,atoms=[a.GetSymbol() for a in mol.GetAtoms()],bonds=bonds,coords=sites.round(7).tolist(),
         rings=[list(a) for a in mol.GetRingInfo().AtomRings()],
         ties={t:{a:m[t][a] for a in ['old_ties','new_top_ties','menus','products']} for t in ['site','aq']})
(dest/'positions.json').write_text(json.dumps(obj,indent=2)+'\n')
shutil.copyfile(s/'frozen/orders.csv',dest/'orders.csv')
for f in ['summary','contrast','stability']:
    shutil.copyfile(s/('out/'+f+'.csv'),dest/(f+'.csv'))
h={}
for f in [cache/'Datasets.xlsx',p/'frozen/manifest.json',p/'frozen/site.json',s/'frozen/orders.csv',s/'out/group.csv',s/'out/summary.csv',s/'out/contrast.csv',s/'out/stability.csv']:
    h[str(f.relative_to(b/'synthesis')) if f.is_relative_to(b/'synthesis') else f.name]=sha(f)
(dest/'inputs.json').write_text(json.dumps(h,indent=2)+'\n')
for row in read(s/'out/group.csv'):
    if row['src']=='site' and row['group']=='0' and row['per_group']=='2':
        sel=g[0][row['policy']].split('.')
        v=[items[int(i)]['logP'] for i in sel]
        assert abs(float(row['regret'])-(min(v)-min(o['logP'] for o in items)))<1e-8
print([(o['atom'],o['logP']) for o in items]);print(sites.round(2))
