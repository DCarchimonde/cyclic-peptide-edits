"""Run from transfer directory with R13 sibling of E17, after raw downloads."""
from fetch import *
from pathlib import Path
import csv, re, sys
from collections import Counter,defaultdict
from rdkit import Chem,RDLogger
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
from functools import lru_cache
RDLogger.DisableLog('rdApp.*')
R=root.parents[2]/'R13'
assert (R/'Validation').is_dir(),R
def h(k):return hashlib.sha256(k.encode()).hexdigest()
def load(p):return json.loads(p.read_bytes())
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def emit(p,b):
 path=root/p
 if path.exists():assert b==path.read_bytes(),path
 else:path.write_bytes(b)
def write(p,rows):
 import io
 f=io.StringIO(newline='')
 w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows);emit(p,f.getvalue().encode('utf8'))
@lru_cache(None)
def sm(s):
 if not s or '.' in s:return '',''
 m=Chem.MolFromSmiles(s)
 if m is None or not any(a.GetAtomicNum()==6 for a in m.GetAtoms()):return '',''
 k=Chem.MolToSmiles(m,False)
 return k,MurckoScaffoldSmiles(mol=Chem.MolFromSmiles(k))
units={"10'-6 cm/s":1.,'10^-6 cm/s':1.,'ucm/s':1.,'nm/s':.1}
def field_check(a):
 d=a['assay_description'].lower()
 if not ('caco' in d and re.search('apical (?:side )?to bas(?:olateral|al)',d)):return 'description'
 if 'human' not in d and a['target_organism']!='Homo sapiens':return 'human'
 if re.search('inhibit|treated|passive|presence|overexpress|knock|transfect|silenc|mutant|engineer|tc7',d):return 'special'
 if a['type']!='Papp' or a['standard_type']!='Papp' or a['relation']!='=' or a['standard_relation']!='=' or a['standard_value'] is None:return 'type_or_censor'
 if a['standard_units'] not in units or a['standard_units']!=a['units']:return 'units'
 if a['data_validity_comment'] or a['potential_duplicate'] or not a['document_year'] or not a['document_chembl_id']:return 'flags'
 return ''
def meta(task):
 entity,ix,ids=task
 d=get(entity+'.json?'+entity+'_chembl_id__in='+','.join(ids)+'&limit=1000',entity+str(ix))
 r=d[entity+'s'];assert len(r)==len(ids);assert sorted(x[entity+'_chembl_id'] for x in r)==ids
 return {i[entity+'_chembl_id']:i for i in r}
def main():
 assert hashlib.sha256((root/'SCREEN.md').read_bytes()).hexdigest()=='cae532620cd1e2d0bb9331d2468c2a601deb15a239b1c57b9ac726c575fc32b4'
 rows=sum((load(p)['activities'] for p in (R/'external/snap').glob('*_*.json')),[])
 docs={a['document_chembl_id'] for a in rows};assert len(docs)==89
 new=sum((load(p)['activities'] for token in ['cell*.json','set*.json'] for p in sorted(snap.glob(token))),[])
 assert len({a['activity_id'] for a in new})==len(new)==16267,len(new)
 k=set((R/'Validation/overlap/old.txt').read_text().splitlines());assert len(k)==27163
 prior=set()
 for name in ['train.csv','test.csv','biogen.csv']:
  for a in read(R/'Validation/raw'/name):
   x,y=sm(a['SMILES']); k.add(h(x));prior.add(y)
 for a in rows:
  x,y=sm(a['canonical_smiles']);k.add(h(x));prior.add(y)
 c=Counter();els=[];src={}
 for a in sorted(new,key=lambda x:x['activity_id']):
  why='old_doc' if a['document_chembl_id'] in docs else field_check(a)
  if why:c[why]+=1;continue
  x,y=sm(a['canonical_smiles'])
  if not x or not y:c['structure']+=1;continue
  if h(x) in k or y in prior:c['overlap']+=1;continue
  src[a['activity_id']]=a
  els.append(dict(assay=a['assay_chembl_id'],document=a['document_chembl_id'],year=a['document_year'],activity_id=a['activity_id'],molecule=a['molecule_chembl_id'],smiles=x,core=y,key=h(x),unit=a['standard_units'],multiplier=units[a['standard_units']],traincore=0))
 dup=Counter(i['key'] for i in els);groups=defaultdict(list)
 for i in els:
  if dup[i['key']]>1:c['repeated']+=1;continue
  if not float(src[i['activity_id']]['standard_value'])>0:c['nonpositive']+=1;continue
  groups[i['assay'],i['core']].append(i)
 pairs={kk:v for kk,v in groups.items() if 3<=len(v)<=8}
 c['size']=sum(len(v) for v in groups.values() if not 3<=len(v)<=8)
 print('Initial groups',len(pairs),sum(map(len,pairs.values())),c,flush=True)
 tasks=[]
 for entity in ['assay','document']:
  ids=sorted({a[entity] for v in pairs.values() for a in v})
  print(entity,len(ids),flush=True)
  for j in range(0,len(ids),20):tasks.append((entity,j,ids[j:j+20]))
 info={}
 with ThreadPoolExecutor(max_workers=4) as pool:
  for obj in pool.map(meta,tasks):info.update(obj)
 keep=[];audit=[]
 for key,v in sorted(pairs.items()):
  a=v[0];d=info[a['document']];m=info[a['assay']];assert m['document_chembl_id']==a['document']
  assert all(m['description']==src[q['activity_id']]['assay_description'] and q['document']==a['document'] and q['unit']==a['unit'] for q in v)
  ok=bool(d['doi'] and d['doc_type']=='PUBLICATION' and m['assay_organism'] in ('Homo sapiens',None) and m['bao_format']=='BAO_0000219' and re.search(r'caco[ -]?2',m['description'],re.I))
  audit.append(dict(assay=a['assay'],document=a['document'],doi=d['doi'],year=d['year'],kind=d['doc_type'],organism=m['assay_organism'],cell=m['assay_cell_type'],format=m['bao_format'],n=len(v),meta_eligible=int(ok),description=m['description']))
  if ok:keep.append(v)
  else:c['metadata']+=len(v)
 write('metadata.csv',audit)
 mul=Counter(v[0]['core'] for v in keep)
 out=[];yy={}
 for v in keep:
  if mul[v[0]['core']]>1:c['reused_core']+=len(v);continue
  out.append(sorted(v,key=lambda j:j['key']))
  for a in v: yy[a['activity_id']]=src[a['activity_id']]
 flat=[dict(group=i+1,**e) for i,g in enumerate(out) for e in g]
 c['kept']=len(flat);assert sum(c.values())==len(new)
 write('final_roster.csv',flat)
 emit('outcomes.json',(json.dumps(dict(activities=[yy[i] for i in sorted(yy)]),separators=(',',':'))+'\n').encode('utf8'))
 audit=dict(counts=c,groups=len(out),assays=len(set(i['assay'] for i in flat)),documents=len(set(i['document'] for i in flat)),units=Counter(i['unit'] for i in flat),sizes=Counter(map(len,out)))
 print(audit,flush=True)
 emit('audit.json',(json.dumps(audit,indent=2)+'\n').encode('utf8'))
if __name__=='__main__':main()
