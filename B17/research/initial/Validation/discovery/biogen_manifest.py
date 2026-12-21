"""Rebuild Biogen file and scaffold inventory. Labels are not converted to numbers."""
from pathlib import Path
from collections import Counter
import csv,hashlib,sys,urllib.request,re
from mask import sm,sf
from rdkit import rdBase
BASE = 'https://raw.githubusercontent.com/molecularinformatics/Computational-ADME/b00df003de117ce9e5b381afd886095c5f2af2d5/'
files = {'ADME_public_set_3521.csv':'2cfabc2667740c224487876c33b23124159ef43294e0f9e4d926cb6276c95a3b',
 'LICENSE':'06557ca6eeee99c162df4e5e819167c6103f35faffb51f7b0a4833905280a740',
 'README.md':'056e4811aa4c0e6ca096b8d1ae5d33a5d91f3ba02d1aad1ebce0d779c67be425'}
def main():
 if not __debug__:raise RuntimeError("Enable Python assertions.")
 cache=Path(sys.argv[1]) if len(sys.argv)>1 else Path('biogen_source')
 cache.mkdir(exist_ok=True,parents=True)
 for filename,expected in files.items():
  p=cache/filename
  b=p.read_bytes() if p.exists() else urllib.request.urlopen(BASE+filename,timeout=60).read()
  assert hashlib.sha256(b).hexdigest()==expected
  if not p.exists():p.write_bytes(b)
 with (cache/'ADME_public_set_3521.csv').open(encoding='utf8',newline='') as stream:
  reader=csv.DictReader(stream)
  targets=reader.fieldnames[4:]
  valid={k:Counter() for k in targets}
  N=0
  for row in reader:
   N+=1
   s=sm(row['SMILES'])
   for k in targets:
    if row[k].strip().lower() in {'','na','n/a','nan','null','none'}:continue
    assert re.fullmatch(r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?',row[k].strip())
    valid[k][s]+=1
 assert N==3521
 print('RDKit',rdBase.rdkitVersion)
 for k,c in valid.items():
  sizes=Counter(sf(key) for key,count in c.items() if key and count==1)
  sizes.pop('',None)
  test=[x for x in sizes.values() if 3<=x<=8]
  print(k,dict(nonmissing=c.total(),missing=N-c.total(),train=list(sizes.values()).count(1),calibration=list(sizes.values()).count(2),groups=len(test),products=sum(test)))
if __name__=='__main__':main()
