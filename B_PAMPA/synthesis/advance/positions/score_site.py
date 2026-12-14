"""Exact averages over tied incumbents, projected fingerprint policies and task overlap."""
from lock_site import *
from historical import oldkeys
from evaluate import table,interval,link
def score3(cache,tc,rc,folder,out):
    P.RDLogger.DisableLog('rdApp.*')
    meta=json.loads((folder/'manifest.json').read_text())
    assert P.checksum(home/'lock_site.py')==meta['code'] and P.checksum(home/'PROTOCOL.md')==meta['protocol']
    out.mkdir(parents=True,exist_ok=True);old=oldkeys(rc,tc)
    summary=[];individual=[];deltas=[];keys={}
    for src in ['site','aq']:
        f=folder/(src+'.json');assert P.checksum(f)==meta[src]['hash']
        r=aq(cache,tc)[0] if src=='aq' else sang(cache)
        ms=json.loads(f.read_text());blocks=link(ms);vals=[]
        assert meta[src]['old_ties']==len(ms)
        for i,g in enumerate(ms):
            y=np.array([r[j][1] for j in g['idx']]);n=len(y);top=max(y)
            true=lambda s:max(y[j] for j in s)
            p={k:[true(g[k])] for k in ['prior','top2','chal','anypair']}
            p.update(hash=[y[0]],uniform=list(y),random_pair=[true(s) for s in combinations(range(n),2)],
                     hash_pair=[true([0,g['away'][0][0]])],
                     far=[sum(true([h,j]) for j in a)/len(a) for h,a in enumerate(g['away'])])
            loss={k:float(top-np.mean(v)) for k,v in p.items()}
            hit={k:np.mean(np.array(v)==top) for k,v in p.items()}
            hit['far']=np.mean([np.mean([true([h,j])==top for j in a]) for h,a in enumerate(g['away'])])
            vals.append((loss,hit))
            for k in p:individual.append(dict(src=src,group=i,block=blocks[i],arm=k,regret=loss[k],hit=hit[k]))
        keys[src]={Chem.MolToSmiles(Chem.MolFromSmiles(r[i][0]),False) for g in ms for i in g['idx']}
        assert len(keys[src])==meta[src]['products']
        d={k:np.array([z[0][k] for z in vals]) for k in p}
        for k in d:
            summary.append(dict(src=src,arm=k,n=len(ms),reads=(0 if k in ['uniform','prior','hash'] else 2*len(ms)),
               regret=d[k].mean(),hit=np.mean([z[1][k] for z in vals]),previous=len(keys[src]&old),
               blocks=len(set(blocks)),largest=max(np.bincount(blocks))))
        for j,k in [('prior','uniform'),('top2','random_pair'),('top2','far'),('chal','far'),('anypair','top2'),('top2','hash_pair'),('hash','uniform')]:
            dx=d[j]-d[k];lo,hi=interval(dx,blocks);a,b=interval(dx,np.arange(len(dx)))
            deltas.append(dict(src=src,arm=j,versus=k,diff=dx.mean(),lo=lo,hi=hi,group_lo=a,group_hi=b))
        print(src,'overlap old',len(keys[src]&old),{k:round(float(v.mean()),6) for k,v in d.items()},flush=True)
    overlap=len(keys['site']&keys['aq']);print('shared',overlap)
    table(out/'summary.csv',summary);table(out/'bygroup.csv',individual);table(out/'delta.csv',deltas)
    P.save(out/'shared.json',dict(shared=overlap))
if __name__=='__main__':
    a=argparse.ArgumentParser()
    for k in ['out','cache','retention','transfer','plans']:a.add_argument('--'+k,type=Path,required=True)
    q=a.parse_args();score3(q.cache,q.transfer,q.retention,q.plans,q.out)
