"""Rebuild the positional split and cache label-free conformer fingerprints locally."""
import os
for thread_env in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[thread_env]='1'
import argparse, json, sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import rdDistGeom, rdFingerprintGenerator as gen
D=Path(__file__).resolve().parent
POS=D.parents[1]/'advance'/'positions'
sys.path.insert(0,str(POS))
from lock_site import P, aq, split, sang, files

def inventory(src,cache,tc):
    if src=='site':
        assert P.checksum(cache/'Datasets.xlsx')==files['Datasets.xlsx']
        data=sang(cache)
    else:
        data,removed=aq(cache,tc)
        assert removed==1196
    m=json.loads((POS/'frozen/manifest.json').read_text())[src]
    path=POS/'frozen'/(src+'.json')
    assert m['hash']==P.checksum(path)
    saved=json.loads(path.read_text())
    training, groups, _=split('site',data)
    assert len(training)==m['training']
    assert [[i for k,i,j in g] for g in groups]==[v['idx'] for v in saved]
    assert not set(k for k,i in training)&set(k for g in groups for k,i,j in g)
    assert not set(i for k,i in training)&set(i for g in groups for k,i,j in g)
    return training,groups,saved,np.array([data[i][1] for k,i in training],float)

ap2=gen.GetAtomPairGenerator(use2D=True,countSimulation=False,fpSize=4096)
ap3=gen.GetAtomPairGenerator(use2D=False,countSimulation=False,fpSize=4096)

def embed(key):
    RDLogger.DisableLog('rdApp.*')
    mol=Chem.MolFromSmiles(key)
    n=mol.GetNumHeavyAtoms()
    if n>35:
        return 'size',n,[]
    seed=int(P.digest('struct-v1|'+key)[:7],16)
    m=Chem.AddHs(mol)
    settings=rdDistGeom.ETKDGv3()
    settings.randomSeed=seed
    settings.maxIterations=10
    settings.numThreads=1
    try:
        ids=list(rdDistGeom.EmbedMultipleConfs(m,2,settings))
        if not ids:
            return 'failed',n,[]
        m=Chem.RemoveHs(m)
        assert m.GetNumHeavyAtoms()==n
        fps=[ap2.GetCountFingerprint(m).GetNonzeroElements()]
        for j in ids:
            fp=ap3.GetCountFingerprint(m,confId=j)
            fps.append(fp.GetNonzeroElements())
        return 'double' if len(ids)==2 else 'single',n,fps
    except (ValueError, RuntimeError) as error:
        return type(error).__name__,n,[]

def generate(cache,tc,out,jobs):
    RDLogger.DisableLog('rdApp.*')
    keys=set()
    for src in ['aq','site']:
        tr,gs,_,_=inventory(src,cache,tc)
        keys.update(k for k,i in tr)
        keys.update(k for g in gs for k,i,j in g)
        print(src,len(tr),len(gs),len(keys),flush=True)
    keys=sorted(keys,key=P.digest)
    counts=Counter()
    out.mkdir(exist_ok=True,parents=True)
    with (out/'features.jsonl').open('w') as f, ProcessPoolExecutor(max_workers=jobs) as pool:
        for i,(key,result) in enumerate(zip(keys,pool.map(embed,keys,chunksize=20))):
            counts[result[0]]+=1
            f.write(json.dumps([P.digest(key),result],sort_keys=True,separators=(',',':'))+'\n')
            if i%1000==0:print(i,dict(counts),flush=True)
    P.save(out/'generation.json',dict(rdkit=rdBase.rdkitVersion,counts=dict(counts),
           cache=P.checksum(out/'features.jsonl'),code=P.checksum(D/'embed.py'),protocol=P.checksum(D/'PROTOCOL.md')))
    print('complete',dict(counts),flush=True)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    for k in ('cache','transfer','out'):a.add_argument('--'+k,required=True,type=Path)
    a.add_argument('--jobs',type=int,default=2)
    arg=a.parse_args()
    generate(arg.cache,arg.transfer,arg.out,arg.jobs)
