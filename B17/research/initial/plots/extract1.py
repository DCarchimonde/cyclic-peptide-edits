"""Optional. Reconstruct derived Fig. 1 inputs using the pinned B_PAMPA tree.
Usage: python plots/extract1.py /path/to/B_PAMPA
"""
import sys, json, csv
from pathlib import Path
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem import rdDepictor
import pandas as pd
import numpy as np
from xml.etree import ElementTree as ET
base=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(base/'synthesis'/'archive'))
from double import reconstruct,evaluate,serialize
dest=Path(__file__).resolve().parents[1]/'data'/'f1'
dest.mkdir(exist_ok=True,parents=True)
s=reconstruct()
assert serialize(evaluate(s))==(base/'synthesis/archive/double_by_parent.csv').read_text()
d=pd.read_csv(base/'results/pairs/edits.csv')
rec=lambda s:int(s.split(':')[1])
x=d[d.parent_id=='mol_421b7b5ed208774e9f'].sort_values('parent_n_idx')
assert x.parent_record_ids.map(rec).tolist()==[5085]*3 and x.parent_residue_1based.tolist()==[3,4,6]
assert x.variant_record_ids.map(rec).tolist()==[5094,5098,5099] and np.allclose(x.variant_y,[-5.85,-5.73,-5.34])
idx=x.parent_n_idx.tolist()
mol=Chem.MolFromSmiles(x.parent_smiles.iloc[0]);rdDepictor.Compute2DCoords(mol)
draw=rdMolDraw2D.MolDraw2DSVG(1100,920)
o=draw.drawOptions()
o.useBWAtomPalette();o.bondLineWidth=4.2;o.padding=.038;o.fixedFontSize=43
draw.DrawMolecule(mol,highlightAtoms=idx,highlightAtomColors={i:(.68,.89,.91) for i in idx},highlightBonds=[],highlightAtomRadii={i:.46 for i in idx})
draw.FinishDrawing();svg=ET.fromstring(draw.GetDrawingText())
structure=[]
for n in svg:
    tag=n.tag.split('}')[-1]
    if tag=='ellipse':structure.append([int(n.attrib['class'].split('-')[1]),*[float(n.attrib[k]) for k in ['cx','cy','rx','ry']]])
    elif tag=='path':
        style=dict(u.split(':') for u in n.attrib.get('style','').split(';') if u)
        width=float(style.get('stroke-width','0').rstrip('px'))
        assert not 'stroke-dasharray' in style
        structure.append([n.attrib.get('class',''),width,style.get('fill',n.attrib.get('fill'))!='none',n.attrib['d']])
    else: assert tag=='rect'
case={'parent':5085,'y0':float(x.parent_y.iloc[0]),'singles':[dict(site=int(a.parent_residue_1based),atom=a.parent_n_idx,id=rec(a.variant_record_ids),y=a.variant_y) for a in x.itertuples()],'doubles':[]}
for i,j in [(1,2),(0,2),(0,1)]:
    v=next(t for t in s if t['parent']==x.parent_id.iloc[0] and {t['single_a'],t['single_b']}=={x.variant_id.iloc[i],x.variant_id.iloc[j]})
    pair=d[(d.parent_id.isin([v['single_a'],v['single_b']]))&(d.variant_id==v['double'])]
    assert len(pair)==2 and pair.variant_record_ids.nunique()==1
    case['doubles'].append(dict(sites=[case['singles'][k]['site'] for k in (i,j)],id=rec(pair.variant_record_ids.iloc[0]),y=float(v['y_double'])))
(dest/'example.json').write_text(json.dumps(case,indent=2)+'\n')
(dest/'structure.json').write_text(json.dumps(structure,indent=1)+'\n')
z=pd.read_csv(base/'synthesis/archive/double_by_parent.csv').query('n>2').copy()
z.insert(0,'id',z.parent.map(d.drop_duplicates('parent_id').set_index('parent_id').parent_record_ids).map(rec))
assert z.id.nunique()==23
z[['id','source','n','additive','random_pair','random_challenger','top_two']].to_csv(dest/'parents.csv',index=False,lineterminator='\n')
with (dest/'comparisons.csv').open('w',newline='') as f:
    w=csv.writer(f,lineterminator='\n'); w.writerow(['source','additive','observed'])
    for t in s:w.writerow([t['source'],format(t['y_double']-t['excess_vs_additivity'],'.2f'),format(t['y_double'],'.2f')])
