"""Ridge models on singleton labels with fixed common-subset controls. No scoring."""
from embed import D, POS, P, argparse, np, json, Chem, Path, Counter, inventory, RDLogger
from lock_site import features
from scipy.sparse import csr_matrix,hstack
from sklearn.linear_model import Ridge
from score import table,link

def pairblock(items,mode):
    indices=[];data=[];indptr=[0]
    for flag,n,fps in items:
        if fps:
            if mode=='mean': use=fps[1:]
            elif mode=='path':use=fps[:1]
            elif mode=='draw1':use=fps[1:2]
            elif mode=='draw2':use=fps[-1:]
            else:raise ValueError(mode)
            d=Counter()
            for fp in use:d.update(fp)
            for k,v in sorted(d.items(),key=lambda iv:int(iv[0])):
                indices.append(int(k))
                data.append(np.sqrt(2*v/(len(use)*max(n-1,1))))
        indptr.append(len(data))
    return csr_matrix((data,indices,indptr),shape=(len(items),4096))

def recommend(src,tr,gs,saved,labels,cache):
    # No test responses are arguments to the fitting function.
    keys=[k for k,i in tr]+[k for g in gs for k,i,j in g]
    assert len(keys)==len(set(keys))
    items=[cache[P.digest(k)] for k in keys]
    flag=np.array([bool(fps) for _,_,fps in items])
    n=len(tr)
    split=np.cumsum([0]+list(map(len,gs)))
    assert split[-1]==len(keys)-n
    mask=flag[:n]
    blocks=link(saved)
    fallback=[not flag[n+s:n+e].all() for s,e in zip(split,split[1:])]
    rows=[dict(src=src,group=i,block=int(b),n=len(gs[i]),fallback=int(fallback[i]))
          for i,b in enumerate(blocks)]
    morgan=features([Chem.MolFromSmiles(k) for k in keys])
    info=dict(train=dict(Counter(a for a,_,_ in items[:n])),
              test=dict(Counter(a for a,_,_ in items[n:])),
              missing_groups=int(sum(fallback)),
              complete=int(len(gs)-sum(fallback)),iterations={},ties={})
    def fit(name,x,eligible):
        r=Ridge(alpha=10,solver='lsqr',tol=1e-9,max_iter=2000)
        r.fit(x[:n][eligible],labels[eligible])
        info['iterations'][name]=int(r.n_iter_[0]);assert r.n_iter_[0]<2000
        mu=r.predict(x[n:])
        ties=0
        for i,(s,e) in enumerate(zip(split,split[1:])):
            order=np.argsort(-mu[s:e],kind='stable')[:2].tolist()
            if name=='full':assert order==saved[i]['top2']
            if fallback[i]:order=saved[i]['top2']
            else:ties+=int(abs(mu[s+order[0]]-mu[s+order[1]])<1e-7)
            rows[i][name]='.'.join(map(str,order))
        info['ties'][name]=ties
    fit('full',morgan,np.ones(n,dtype=bool))
    fit('common',morgan,mask)
    for mode in ['path','mean','draw1','draw2']:
        z=pairblock(items,mode)
        if mode in ('path','mean'):fit(mode,z,mask)
        fit('plus_'+mode,hstack([morgan,z],format='csr'),mask)
    print(src,info,flush=True)
    return info,rows

def run(cache,tc,tmp,out):
    RDLogger.DisableLog('rdApp.*')
    gen=json.loads((tmp/'generation.json').read_text())
    assert all(P.checksum(path)==gen[k] for k,path in [
        ('code',D/'embed.py'),('protocol',D/'PROTOCOL.md'),('cache',tmp/'features.jsonl')])
    with (tmp/'features.jsonl').open() as f:fps=dict(map(json.loads,f))
    assert Counter(v[0] for v in fps.values())==gen['counts']
    meta=dict(generation=gen,planner=P.checksum(D/'recommend.py'))
    out.mkdir(parents=True,exist_ok=True)
    orders=[]
    for src in ('site','aq'):
        info,rows=recommend(src,*inventory(src,cache,tc),fps)
        orders.extend(rows)
        meta[src]=info
    table(out/'orders.csv',orders)
    meta['orders']=P.checksum(out/'orders.csv')
    P.save(out/'manifest.json',meta)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    for k in ('cache','transfer','tmp','out'):a.add_argument('--'+k,required=True,type=Path)
    arg=a.parse_args()
    run(arg.cache,arg.transfer,arg.tmp,arg.out)
