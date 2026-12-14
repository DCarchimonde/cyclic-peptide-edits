"""Make acquisition lists. Remove all response fields before screening."""
import sys,os
from pathlib import Path
for v in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[v]='1'
from prepare import read,fetch,ids,base
sys.path.insert(0,str(base.parent/'transfer'))
import plan as P
import pooled as Q
import numpy as np
import argparse
def rows(folder,i):
    return read(folder/(i+'_rtdata_isomeric_success.tsv'))
def make(folder,out):
    out.mkdir(parents=True,exist_ok=True)
    checks={'source':fetch(folder),'protocol':P.checksum(base/'PROTOCOL.md'),
            'code':{p.name:P.checksum(p) for p in [Path(P.__file__),Path(Q.__file__),Path(__file__),base/'prepare.py']}}
    overlaps={}
    manifests={}
    gen=P.rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
    P.RDLogger.DisableLog('rdApp.*')
    for src in ids:
        table=rows(folder,src)
        name=read(folder/(src+'_info.tsv'))[0]['name']
        structures=[{'smiles':r['smiles.std']} for r in table]
        training,groups,counts=P.partition('retention',structures)
        groups=[g for g in groups if len(g)<=24]
        idx={i for _,i in training}
        y=np.array([float(table[i]['rt']) for _,i in training])
        del table
        assert np.isfinite(y).all() and not idx.intersection(i for g in groups for _,i,_ in g)
        keys={k for g in groups for k,*_ in g}
        counts['groups']=len(groups);counts['products']=len(keys)
        counts['name']=name
        print(src,name,counts,flush=True)
        manifests[src]=dict(counts=counts)
        if len(groups)<10 or len(training)<50:continue
        overlaps[src]=keys
        s,menus=P.generate(training,y,groups)
        fp=[[gen.GetFingerprint(P.Chem.MolFromSmiles(structures[i]['smiles'])) for i in g['first']] for g in menus]
        options=[Q.options(g,v,s,741+i) for i,(g,v) in enumerate(zip(menus,fp))]
        for scenario,full in [('flex',False),('whole',True)]:
            indices=Q.dp(options,full)
            assert sum(map(len,indices))==len(groups)*2
            for g,j in zip(menus,indices):
                assert not j or (j[0]==0 and len(j)>=2)
                g[scenario]=j
        path=out/(src+'.json')
        P.save(path,menus)
        manifests[src].update(plan=P.checksum(path),scale=s)
    checks['datasets']=manifests
    checks['common_test_connectivities']={i+'_'+j:len(overlaps[i]&overlaps[j]) for i in overlaps for j in overlaps if i<j}
    checks['distinct_test_connectivities']=len(set.union(*overlaps.values())) if overlaps else 0
    P.save(out/'seal.json',checks)
    print('sha256',P.checksum(out/'seal.json'))
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--cache',type=Path,required=True)
    a.add_argument('--out',type=Path,required=True)
    opts=a.parse_args()
    make(opts.cache,opts.out)
