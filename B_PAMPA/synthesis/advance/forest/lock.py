"""Pass singleton responses and masked questions to both planners; seal before evaluation."""
import os
for i in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[i]='1'
from sources import *
from forest import *
from plan import rdFingerprintGenerator as gen,DataStructs
from pooled import options
import argparse
def dump(path,d):
    path.write_text(json.dumps(d,separators=(',',':'),sort_keys=True,allow_nan=False)+'\n')
def policy(menus,structures,scale):
    fp=gen.GetMorganGenerator(radius=2,fpSize=2048)
    groups=[];cases=[];intgs=[];matched=[];whole=[];checked=0
    for i,g in enumerate(menus):
        mol=[Chem.MolFromSmiles(structures[j]) for j in g['first']]
        vs=[fp.GetFingerprint(m) for m in mol]
        orig=options(g,vs,scale,741+i)
        sim=np.array([DataStructs.BulkTanimotoSimilarity(x,vs) for x in vs])
        b=ceiling(g['mu'],sim,scale)
        cert=dual(b);n=len(vs)
        if n<=8:checked+=certify(b,cert)
        init=risk(cert,[])
        cases.append(schedules(cert,n));intgs.append(orig);whole.append({0:orig[0],n:orig[n]})
        matched.append({k:(init-risk(cert,v[1]),v[1]) for k,v in orig.items()})
        groups.append(dict(indices=g['first'],clusters=g['tags'],cert=cert,pair=[0,g['pair']],two=[0,1],prior=[]))
    cap=len(groups)*2
    for kind,ls in [('flex',intgs),('forest',cases),('whole',whole),('restricted',matched)]:
        plan=pack(ls,cap)
        if plan is None:
            assert kind=='whole';continue
        assert sum(map(len,plan))==cap
        for g,ids in zip(groups,plan):
            assert not ids or (0 in ids and len(ids)>=2)
            g[kind]=ids
    return groups,checked
def build(cache,out):
    check(cache);out.mkdir(parents=True,exist_ok=True)
    P.RDLogger.DisableLog('rdApp.*')
    meta={'files':files,'tasks':{},'hashes':{p.name:P.checksum(p) for p in [BASE/v for v in ['PROTOCOL.md','lock.py','sources.py','forest.py']]+[SYN/'transfer'/i for i in ['plan.py','pooled.py']]}}
    # P.generate normally constructs two unused alternatives after fitting. Avoid
    # duplicating their costly tuple DP for large groups; no effect on chosen scores.
    P.pack=lambda *args:set()
    for src in names:
        rawrows=records(cache,src)
        tr,tests,s=split(src,rawrows);print(src,s,flush=True)
        meta['tasks'][src]=s
        if not tests or len(tr)<50:continue
        structures=[r[0] for r in rawrows]
        y=np.array([rawrows[i][1] for k,i in tr])
        del rawrows
        sigma,ms=P.generate(tr,y,tests)
        plans,checked=policy(ms,structures,sigma)
        dump(out/(src+'.json'),plans)
        s.update(scale=float(sigma),hash=P.checksum(out/(src+'.json')),checked_subsets=checked,whole_possible='whole' in plans[0])
        print('sealed',src,s['hash'],flush=True)
    P.save(out/'manifest.json',meta)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--cache',type=Path,required=True);a.add_argument('--out',type=Path,required=True)
    arg=a.parse_args()
    build(arg.cache,arg.out)
