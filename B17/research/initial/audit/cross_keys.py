"""Recompute exact structure and scaffold counts in both test panels. Supply existing paths to the original B_PAMPA archive, its runs/bio cache, the validation folder with raw tables, and the output folder."""
import hashlib,collections,csv,json,sys
from pathlib import Path
from rdkit import Chem,RDLogger
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
if not __debug__:raise RuntimeError('Enable Python assertions')
RDLogger.DisableLog('rdApp.*')
archive,cache,validation,out=map(Path,sys.argv[1:5])
out.mkdir(exist_ok=True,parents=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def rows(path,sep=','):
 with path.open('r',encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter=sep))
def structure(s):
 m=Chem.MolFromSmiles(s)
 k=Chem.MolToSmiles(m,isomericSmiles=False)
 return sha(k.encode()),sha(MurckoScaffoldSmiles(mol=Chem.MolFromSmiles(k)).encode())
def info(groups):
 s=[z[0] for z in groups];k=[i for z in groups for i in z[1]]
 return dict(group_instances=len(s),distinct_scaffolds=len(set(s)),slots=len(k),distinct_keys=len(set(k)),scaffold_multiplicities=dict(sorted(collections.Counter(collections.Counter(s).values()).items())),key_multiplicities=dict(sorted(collections.Counter(collections.Counter(k).values()).items())))
def overlap(a,b):
 return dict(shared_typed_scaffolds=len(set(z[0] for z in a)&set(z[0] for z in b)),shared_keys=len(set(i for z in a for i in z[1])&set(i for z in b for i in z[1])))
def unit(data,idx):
 s=[data[j].get('mol') or data[j].get('Drug') or data[j].get('X') or data[j].get('SMILES') for j in idx]
 k,h=zip(*(structure(z) for z in s));assert len(set(h))==1 and len(set(k))==len(k)
 return h[0],k
F=archive/'synthesis/general/bio/frozen'
assert sha((F/'manifest.json').read_bytes())=='9dbf62e16726abfb5b1bd4c57b71726133eec6487f670334274c4078924d080e'
m=json.loads((F/'manifest.json').read_text())
groups={};names=list(m['sources'])
for src in names:
 name,digest=m['sources'][src];p=cache/name;assert sha(p.read_bytes())==digest
 data=rows(p,',' if src=='bace' else '\t')
 file=F/(src+'_scaffold.json')
 assert sha(file.read_bytes())==m['tasks'][src+'_scaffold']['sha']
 g=groups[src]=[unit(data,w['idx']) for w in json.loads(file.read_text())]
 assert info(g)['distinct_scaffolds']==len(g)
old=sum(groups.values(),[])
assert sha((validation/'raw'/'test.csv').read_bytes())=='e21c0ef19795317216287e924e00ca3ef9388b7032a7fa4c7f27e2580372c85e'
assert sha((validation/'raw'/'biogen.csv').read_bytes())=='2cfabc2667740c224487876c33b23124159ef43294e0f9e4d926cb6276c95a3b'
assert sha((validation/'BEFORE_SCORES.sha256').read_bytes())=='27c02523c142cf49f99bd950a359e90d3f97edddda700f814f838b0ba921fd5a'
for line in (validation/'BEFORE_SCORES.sha256').read_text().splitlines():
 digest,path=line.split('  ')
 if path.startswith('inputs/'):assert sha((validation/path).read_bytes())==digest
for src in ('Papp','KSOL','Efflux','HLM','MLM','BioER','BioHLM','BioSOL'):
 a=json.loads((validation/'inputs'/(src+'.json')).read_text())
 d=rows(validation/'raw'/a['file'])
 g=groups[src]=[unit(d,w['ids']) for w in a['targets']]
 assert [list(w[1]) for w in g]==[v['keys'] for v in a['targets']]
 assert info(g)['distinct_scaffolds']==len(g)
new=sum((groups[k] for k in groups if k not in names),[])
result={'original':info(old),'new':info(new),'shared':overlap(old,new),'all':info(old+new),'within_source':{src:info(g) for src,g in groups.items()}, 'pairwise':{a+'__'+b:overlap(g,h) for a,g in groups.items() for b,h in groups.items() if a<b}}
H={g[0] for g in old}
result['remove_new_groups_1_based']={src:[i+1 for i,g in enumerate(gset) if g[0] in H] for src,gset in groups.items() if src not in names}
A=groups['Papp'];B=groups['Efflux']
assert len(A)==len(B)==74
assert all(x[0]==y[0] and set(x[1])==set(y[1]) for x,y in zip(A,B))
pair=[json.loads((validation/'inputs'/(k+'.json')).read_text())['targets'] for k in ('Papp','Efflux')]
assert all(set(x['ids'])==set(y['ids']) for x,y in zip(*pair))
result['papp_efflux_matched']={'same_group_sets_and_source_rows':len(A),'same_full_ranking':sum(x[1]==y[1] for x,y in zip(A,B))}
stayers=[g for g in new if g[0] not in H]
result['new_after_deletions']=info(stayers)
result['after_deletion_shared']=overlap(old,stayers)
assert result['after_deletion_shared']==dict(shared_typed_scaffolds=0,shared_keys=0)
(out/'cross_keys.json').write_text(json.dumps(result,indent=2)+'\n')
for k in ['original','new','shared','all']:print(k,result[k])
