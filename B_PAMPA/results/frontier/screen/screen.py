"""Reproduce the supplementary-CSV structure screen. No label values are used."""
import argparse,csv,sys,hashlib,urllib.request,io,re
from pathlib import Path
from collections import defaultdict
from rdkit import Chem, RDLogger
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--scripts',type=Path,required=True)
parser.add_argument('--cache',type=Path,required=True)
parser.add_argument('--out',type=Path,required=True)
a=parser.parse_args()
sys.path.insert(0,str(a.scripts))
from pair_chemistry import EDIT,canonical,edits_for,eligible
RDLogger.DisableLog('rdApp.*')
a.cache.mkdir(exist_ok=True,parents=True)
def scan(raw):
 text=raw.decode('utf-8-sig',errors='replace')
 hd='\n'.join(text.splitlines()[:2])
 rows=list(csv.reader(io.StringIO(text),delimiter=';' if hd.count(';')>hd.count(',') else ','))
 k=next(((i,j) for i,row in enumerate(rows[:8]) for j,c in enumerate(row) if 'smile' in c.lower()),None)
 if k is None:return ['unrecognised']+['']*6
 valid=set();strict=defaultdict(set);relax=defaultdict(set);parsed=n=0
 for row in rows[k[0]+1:]:
  if len(row)<=k[1] or not row[k[1]].strip():continue
  n+=1;m=Chem.MolFromSmiles(row[k[1]].strip())
  if not m:continue
  parsed+=1
  for atom in m.GetAtoms():atom.SetAtomMapNum(0)
  if not eligible(m):
   v=canonical(m);valid.add(v)
   mm=Chem.MolFromSmiles(v)
   sites={(i[2],i[3]) for i in mm.GetSubstructMatches(EDIT) if any(len(c)>=9 and set(i[j] for j in (0,2,4,5))<=set(c) for c in mm.GetRingInfo().AtomRings())}
   for p,(idx,b,c,_) in edits_for(v)[0].items():
    if (b,c) in sites and not eligible(Chem.MolFromSmiles(p)):strict[p].add(v)
  Chem.RemoveStereochemistry(m)
  v=canonical(m)
  for i in m.GetSubstructMatches(EDIT):
   r=Chem.RWMol(m);r.RemoveAtom(i[3]);Chem.SanitizeMol(r)
   relax[canonical(r)].add(v)
 return [int('PAMPA' in hd.upper()),n,parsed,len(valid),len(strict),sum(len(group)>1 for group in strict.values()),sum(len(group)>1 for group in relax.values())]
with Path(__file__).with_name('input.tsv').open() as inp,a.out.open('w') as out:
 w=csv.writer(out,delimiter='\t',lineterminator='\n')
 w.writerow(['file','PAMPA_first_two_lines','smiles_nonblank','parsed_rows','eligible_graphs','possible_parents','eligible_multi_option_parents','nonstereo_multi_option_parents'])
 for row in csv.DictReader(inp,delimiter='\t'):
  f=a.cache/row['file']
  if not f.exists():
   for url in [row['url'],row['url'].replace('ndownloader.figshare.com/files','acs.figshare.com/ndownloader/files'),row['url'].replace('ndownloader.figshare.com/files','api.figshare.com/v2/file/download')]:
    try:
     raw=urllib.request.urlopen(url,timeout=40).read()
     if hashlib.sha256(raw).hexdigest()==row['sha256']:
      f.write_bytes(raw);break
    except OSError:continue
  raw=f.read_bytes()
  if hashlib.sha256(raw).hexdigest()!=row['sha256']:raise ValueError(f)
  w.writerow([row['file'],*scan(raw)])
