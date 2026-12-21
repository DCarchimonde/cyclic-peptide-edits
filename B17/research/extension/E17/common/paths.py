from pathlib import Path
import csv,hashlib,json,sys,os
import numpy as np
E=Path(__file__).resolve().parents[1]
R=E.parent/'R13'
B=R/'bench';N=E/'new'
sys.path[:0]=[str(R/'src'),str(R/'Validation/src'),str(R/'checks')]
def digest(file):return hashlib.sha256(file.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_bytes())
def dump(p,obj):
 p.parent.mkdir(parents=True,exist_ok=True)
 p.write_bytes((json.dumps(obj,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode())
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(p,rows):
 p.parent.mkdir(exist_ok=True,parents=True)
 with p.open('w',encoding='utf8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
  w.writeheader();w.writerows(rows)
def all_input():
 for b in (B,N):
  for file in sorted((b/'input').glob('*.json')): yield b,file.stem,load(file)
def bucket(k):
 if k.startswith('CHEMBL'):return 'Ki'
 if k.startswith('EC'):return 'EC50'
 if k in ('LogD','AqSol','ExternalPapp','PappExtra'):return k
 return 'Replay'
