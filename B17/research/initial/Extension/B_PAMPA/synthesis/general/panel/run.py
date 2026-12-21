"""Exhaustive cost accounting over a retained panel. Separate plan from evaluation by target."""
import os
for a in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[a]='1'
from source import *
from policies import *
import csv, argparse
budgets=[2,4,8,16]
def write(f,rows):
    with f.open('w',newline='') as fp:
        z=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n')
        z.writeheader()
        for row in rows:z.writerow({k:format(v,'.11g') if isinstance(v,float) else v for k,v in row.items()})

def fit(x,similarity):
    p=softmax(12*similarity)
    static=finish(x,p,[],16)
    options=dict(mean=list(map(int,np.argsort(-np.round(p@x,12),kind='stable'))),
            global_mean=list(map(int,np.argsort(-np.round(x.mean(0),12),kind='stable'))),
            greedy=static,forest=forest(x,p,16))
    policies={}
    for k in budgets:
        for tag,rad in [('guard',.1),('tree',0.)]:
            policies[k,tag]=recourse(x,p,static[:k],rad)
    return p,options,policies

def execute(x,spec,ask,k):
    p,batches,trees=spec
    for tag,batch in batches.items():
        f=ask(tag)
        for j in batch[:k]:f(j)
    for tag in ('guard','tree'):
        follow(trees[k,tag][0],ask(tag))
    for tag,func in [('gauss',gaussian),('smooth',continuous)]:
        func(x,p,k,ask(tag))

def score(y,x,fit_result,k):
    store={};tags={}
    def make(tag):
        trace={}
        store[tag]=trace
        def ask(j):
            assert j not in trace and len(trace)<k and 0<=j<len(y)
            trace[j]=float(y[j]);return trace[j]
        return ask
    execute(x,fit_result,make,k)
    scores={}
    for tag,t in store.items():
        assert len(t)==k
        if tag!='global_mean':assert next(iter(t))==next(iter(store['mean']))
        d=float(max(y)-max(t.values()))
        path='.'.join(map(str,t))
        scores[tag]=(d,float(d==0),path)
    scores['random']=(*uniform(y,k),'')
    return scores

def replay(cache,out):
    download(cache)
    out.mkdir(exist_ok=True,parents=True)
    z={s:inventory(cache,s) for s in ('davis','kiba')}
    checks={k:len(set(z['davis'][k])&set(z['kiba'][k])) for k in ('seq','lig')}
    checks['hashes']={f.name:checksum(f) for f in [BASE/'source.py',BASE/'PROTOCOL.md',BASE/'policies.py',BASE/'run.py',BASE/'inputs.json',BASE.parent/'bounds'/'transfer.py']}
    rows=[];support=[];roster=[]
    for src,x in z.items():
        y=x['values']
        if src=='davis':
            assert (y>0).all()
            y=9-np.log10(y)
        assert y.min()>=0 and y.max()<=20
        checks[src]=dict(initial=x['shape'],unique_sequences=x['target_unique'],unique_ligands=x['ligand_unique'],
            panel=y.shape,blocks=len(set(x['block'])),largest=int(np.bincount(x['block']).max()),folds=np.bincount(x['fold']).tolist(),
            constant=int((np.ptp(y,axis=1)==0).sum()),floor_davis=int((y==5).sum()) if src=='davis' else None,
            max_cross_cosine=float(x['sim'][x['fold'][:,None]!=x['fold'][None,:]].max()),
            min=float(y.min()),max=float(y.max()),columns=x['cols'].tolist())
        for i,fold in enumerate(x['fold']):
            selected=fold!=x['fold']
            history=y[selected]
            fitted=fit(history,x['sim'][i,selected])
            common=dict(src=src,target=i,block=x['block'][i],fold=fold)
            roster.append(dict(**common,original=x['targets'][i],train=len(history),constant=int(np.ptp(y[i])==0),width=y.shape[1],
                initial=max(y[i])-y[i,fitted[1]['greedy'][0]]))
            for k in budgets:
                for tag,(loss,hit,path) in score(y[i],history,fitted,k).items():
                    rows.append(dict(**common,k=k,arm=tag,regret=loss,hit=hit,path=path))
                for tag in ('guard','tree'):
                    support.append(dict(**common,k=k,arm=tag,**fitted[2][k,tag][1]))
            if i%50==0:print(src,i,flush=True)
    write(out/'cases.csv',rows);write(out/'certificates.csv',support);write(out/'targets.csv',roster)
    (out/'manifest.json').write_text(json.dumps(checks,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':
    a=argparse.ArgumentParser()
    for k in ['cache','out']:a.add_argument('--'+k,type=Path,required=True)
    u=a.parse_args();replay(u.cache,u.out)
