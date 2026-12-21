"""Offline arithmetic check. Supply --original /path/to/S4 for direct replay of the paid observations."""
import argparse,csv,hashlib,json,math,statistics as st,io
from pathlib import Path
D=Path(__file__).resolve().parent
def read(label):
    with (D/'out'/(label+'.csv')).open(newline='') as fh:return list(csv.DictReader(fh))
def equal(a,b):assert abs(float(a)-float(b))<1.e-7,(a,b)
arg=argparse.ArgumentParser();arg.add_argument('--original',type=Path);X=arg.parse_args()
m=json.loads((D/'out/roster.json').read_text())
for q in [D/'PROTOCOL.md',D/'replay.py',D.parent/'panel'/'policies.py',D.parent/'panel'/'aggregate.py']:
    assert hashlib.sha256(q.read_bytes()).hexdigest()==m['hashes'][q.name]
if X.original:
    from rdkit import Chem
    import openpyxl
    content=X.original.read_bytes();assert hashlib.sha256(content).hexdigest()=='48ead22a1f860cd0d5096fa87d5acd329f722fe8d65e693bb0be682a333e2a2c'
    doc=openpyxl.load_workbook(io.BytesIO(content),read_only=True,data_only=True)
    data={};r=doc.worksheets[0].values;next(r)
    for line in r:
        if line[3]:data.setdefault(Chem.MolToSmiles(Chem.MolFromSmiles(line[3])),line[7:])
    obs=list(zip(*data.values()));assert len(obs)==406 and len(obs[0])==640
b={};assays={};first={};values={}
for r in read('cases'):
    i=int(r['assay']);k=int(r['k']);a=r['arm']
    assert b.setdefault(r['block'],r['fold'])==r['fold']
    assert assays.setdefault(i,r['block'])==r['block']
    assert (i,k,a) not in values
    values[i,k,a]=float(r['regret']),float(r['hit'])
    assert 0<=values[i,k,a][0]<=100
    if a=='random':
        assert not r['path']
        if X.original:
            v=sorted(obs[i]);maximum=v[-1];den=math.comb(640,k)
            equal(sum((maximum-y)*math.comb(j,k-1)/den for j,y in enumerate(v)),r['regret'])
            equal(1-math.comb(sum(y<maximum for y in v),k)/den,r['hit'])
        continue
    path=list(map(int,r['path'].split('.')))
    assert len(set(path))==len(path)==k and 0<=min(path) and max(path)<640
    assert first.setdefault(r['fold'],path[0])==path[0]
    if X.original:
        v=obs[i];loss=max(v)-max(v[j] for j in path)
        equal(loss,r['regret']);equal(int(loss==0),r['hit'])
assert len(b)==385 and len(first)==5 and len(assays)==406 and len(values)==406*10*4
for r in read('summary'):
    q=[values[i,int(r['k']),r['arm']] for i in range(406)]
    for j,y in enumerate(['loss','hit']):equal(st.mean(x[j] for x in q),r[y])
for r in read('contrasts'):
    k=int(r['k']);d=[values[i,k,r['arm']][0]-values[i,k,r['ref']][0] for i in range(406)]
    equal(st.mean(d),r['diff']);assert int(r['better'])==sum(y< -1e-8 for y in d)
    assert int(r['worse'])==sum(y>1e-8 for y in d)
    dropped=[st.mean(d[i] for i in range(406) if assays[i]!=block) for block in b]
    equal(min(dropped),r['drop_min']);equal(max(dropped),r['drop_max'])
print('PASS PKIS2 checked paths, folds and contrasts',len(values),bool(X.original))
