"""Prepare a label-free structure roster. Only missingness, exact reporting and the required positive-value indicator enter."""
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
from hashlib import sha256
from rdkit import Chem,RDLogger
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
import csv,json,re,sys,os
from io import StringIO
R=Path(__file__).resolve().parent
V=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else (R/'../Validation').resolve()
RDLogger.DisableLog('rdApp.*')
def h(k):return sha256(k.encode()).hexdigest()
@lru_cache(None)
def sm(s):
 if not s or '.' in s:return '',''
 m=Chem.MolFromSmiles(s)
 if m is None or not any(a.GetAtomicNum()==6 for a in m.GetAtoms()):return '',''
 k=Chem.MolToSmiles(m,False)
 return k,MurckoScaffoldSmiles(mol=Chem.MolFromSmiles(k))
def save(path,entries):
 with StringIO(newline='') as f:
  w=csv.DictWriter(f,fieldnames=entries[0].keys());w.writeheader();w.writerows(entries)
  payload=f.getvalue().encode('utf-8')
 if (R/path).exists():assert payload==(R/path).read_bytes(),path
 else:(R/path).write_bytes(payload)
def items():
 files=list((R/'snap').glob('*_*.json'))
 assert len(files)==10
 rows=[a for f in sorted(files) for a in json.loads(f.read_text())['activities']]
 assert len(rows)==len({a['activity_id'] for a in rows})
 return sorted(rows,key=lambda x:x['activity_id'])
units={"10'-6 cm/s":1.,"10^-6 cm/s":1.,'ucm/s':1.,'nm/s':.1}
def cleanrow(a):
 desc=a['assay_description'].lower()
 assert re.search('apical (?:side )?to bas(?:olateral|al)',desc) and 'caco' in desc
 if re.search('inhibitor|treated|passive|in presence|overexpress|knockout',desc):return 'assay_conditions'
 if a['standard_type']!='Papp':return 'endpoint'
 if a['standard_relation']!='=' or a['standard_value'] is None:return 'censored_missing'
 if a['standard_units'] not in units:return 'unclear_units'
 if a['data_validity_comment'] or a['potential_duplicate']:return 'quality_flag'
 return 'use'
def main(positive_only=True):
 old=set((V/'overlap/old.txt').read_text().splitlines())
 assert len(old)==27163
 traincore=set(); priorcore=set()
 td=json.loads((V/'inputs/Papp.json').read_text())
 ix=set(td['train_ids'])|{i for p in td['calibration_ids'] for i in p}
 for fn in ('train.csv','test.csv','biogen.csv'):
  with open(V/'raw'/fn,encoding='utf-8-sig',newline='') as f:
   for i,a in enumerate(csv.DictReader(f)):
    k,core=sm(a['SMILES'])
    if k:old.add(h(k))
    if core:priorcore.add(core)
    if fn=='train.csv' and i in ix:traincore.add(core)
 positive={a['activity_id']:float(a['standard_value'])>0 for a in items() if cleanrow(a)=='use'}
 entries=[]
 counts=Counter()
 for a in items():
  status=cleanrow(a)
  if status!='use':counts[status]+=1;continue
  k,core=sm(a['canonical_smiles'])
  if not k or not core:counts['smiles_structure']+=1;continue
  if h(k) in old:counts['previous_key']+=1;continue
  entries.append(dict(assay=a['assay_chembl_id'],document=a['document_chembl_id'],year=a['document_year'],activity_id=a['activity_id'],molecule=a['molecule_chembl_id'],smiles=k,core=core,key=h(k),unit=a['standard_units'],multiplier=units[a['standard_units']],traincore=int(core in traincore)))
 dup=Counter(e['key'] for e in entries)
 groups=defaultdict(list)
 for e in entries:
  if dup[e['key']]>1:counts['nonunique']+=1;continue
  if e['traincore']:counts['training_scaffold']+=1;continue
  if positive_only and not positive[e['activity_id']]:counts['nonpositive']+=1;continue
  groups[e['assay'],e['core']].append(e)
 out=[]
 for k in sorted(groups):
  g=groups[k]
  if not (3<=len(g)<=8):counts['group_size']+=len(g);continue
  if positive_only and k[1] in priorcore:counts['prior_scaffold']+=len(g);continue
  out.append(sorted(g,key=lambda a:a['key']))
 flat=[dict(group=i+1,**e) for i,g in enumerate(out) for e in g]
 counts['kept']=len(flat)
 assert sum(counts.values())==len(items())
 print(counts, 'groups',len(out), 'n',len(flat),'assays',len(set(e['assay'] for e in flat)), 'docs',len(set(e['document'] for e in flat)), 'cores',len(set(e['core'] for e in flat)))
 print('sizes',Counter(map(len,out)),'year',Counter(g[0]['year'] for g in out),'units',Counter(x['unit'] for x in flat))
 which='final_' if positive_only else 'candidate_'
 save(which+'roster.csv',flat)
 audit=dict(counts=counts,n=len(flat),g=len(out),multi=Counter(x[0]['document'] for x in out))
 path=R/(which+'audit.json')
 if path.exists():assert json.loads(path.read_bytes())==audit
 else:path.write_bytes((json.dumps(audit,indent=2)+'\n').encode())
if __name__=='__main__':
 main(False);main(True)
