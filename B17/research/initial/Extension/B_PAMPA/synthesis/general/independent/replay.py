"""Recheck the feedback question on the full public PKIS2 assay panel."""
from pathlib import Path
import os,sys,io,re,collections
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'panel'))
from aggregate import *
from scipy.special import ndtri
from scipy.stats import qmc
import openpyxl
URL='https://journals.plos.org/plosone/article/file?type=supplementary&id=info:doi/10.1371/journal.pone.0181585.s004'
def read(p):
    if not p.exists():p.write_bytes(urlopen(URL,timeout=160).read())
    assert checksum(p)=='48ead22a1f860cd0d5096fa87d5acd329f722fe8d65e693bb0be682a333e2a2c'
    f=openpyxl.load_workbook(io.BytesIO(p.read_bytes()),read_only=True,data_only=True)
    it=f.worksheets[0].values;names=next(it)[7:]
    t=[row for row in it if row[3]];f.close()
    assert len(t)==645 and len(set(names))==len(names)==406
    sm=[Chem.MolToSmiles(Chem.MolFromSmiles(r[3])) for r in t]
    idx=unique(sm)
    M=np.asarray([t[i][7:] for i in idx],dtype=float).T
    assert np.isfinite(M).all() and M.shape==(406,640)
    return M,names,[sm[i] for i in idx]
def group(n):return re.split('[- _(]',str(n).upper())[0]
def precompute(x):
    k=x.shape[1]
    p=np.full(len(x),1/len(x));u=p@x
    cov=((x-u).T*p)@(x-u)
    c=.9*cov+.1*np.diag(np.diag(cov))+1e-8*np.eye(k)
    R=np.linalg.cholesky(c)
    plans=dict(mean=list(map(int,np.argsort(-np.round(u,12),kind='stable')[:16])),greedy=finish(x,p,[],16))
    for seed in [741,742,743]:
        raw=ndtri(qmc.Sobol(k,scramble=True,seed=seed).random_base2(12).clip(1e-14,1-1e-14))
        q=raw@R.T
        leader=[choose(u,[])]
        plans['static'+str(seed)]=leader+finish(np.vstack([u+q,u-q]),np.full(8192,1./8192),leader,15)
    trees={(k,t):recourse(x/100.,p,plans['greedy'][:k],rad)[0] for k in budgets for t,rad in [('guard',.1),('tree',0.)]}
    return p,plans,trees
def compare(cache,out):
    download(cache/'data')
    out.mkdir(exist_ok=True,parents=True)
    scores,names,sm=read(cache/'kin2')
    overlap={}
    for s in ['davis','kiba']:
        h=inventory(cache/'data',s)
        raw=list(json.loads((cache/'data'/s/'proteins.txt').read_bytes()))
        matched=set(group(raw[i]) for i in h['targets'])
        overlap[s]=dict(ligands=len(set(sm)&set(h['lig'])),same_prefix=sum(group(t) in matched for t in names))
    labels=[group(t) for t in names]
    block=np.array([labels.index(t) for t in labels])
    w,block=np.unique(block,return_inverse=True);count=np.bincount(block)
    fold=np.zeros(len(block),int);totals=np.zeros(5,int)
    for i in np.argsort(-count,kind='stable'):
        j=totals.argmin();fold[block==i]=j;totals[j]+=count[i]
    details=[];base={}
    for f in range(5):
        x=scores[fold!=f]
        p,plans,trees=precompute(x)
        print('Computed fold',f,flush=True)
        for i in np.flatnonzero(fold==f):
            y=scores[i];paths=dict(plans)
            for tag,func in [('gauss',gaussian),('smooth',continuous)]:
                trace=[]
                def ask(j):trace.append(j);return y[j]
                func(x,p,16,ask)
                paths[tag]=trace[:]
            for k in budgets:
                losses={}
                for tag in ['guard','tree']:
                    trace=[];follow(trees[k,tag],lambda j: ask(j)/100.);paths[tag]=trace[:]
                for tag,path in paths.items():
                    assert path[0]==plans['mean'][0] and len(set(path[:k]))==k
                    d=y.max()-y[path[:k]].max()
                    losses[tag]=d
                    details.append(dict(assay=i,block=block[i],fold=f,k=k,arm=tag,regret=d,hit=int(d==0),path='.'.join(map(str,path[:k]))))
                r,j=uniform(y,k);losses['random']=r
                details.append(dict(assay=i,block=block[i],fold=f,k=k,arm='random',regret=r,hit=j,path=''))
    write(out/'cases.csv',details)
    table=pd.DataFrame(details);summary=[];contrasts=[]
    for k in budgets:
        a=table[table.k==k].pivot(index='assay',columns='arm',values='regret')
        for arm in a.columns:
            summary.append(dict(k=k,arm=arm,loss=a[arm].mean(),hit=table[(table.k==k)&(table.arm==arm)].hit.mean()))
        for arm,ref in [('gauss','static741'),('gauss','static742'),('gauss','static743'),('guard','greedy'),('guard','tree'),('smooth','greedy'),('gauss','smooth')]:
            d=(a[arm]-a[ref]).to_numpy()
            contrasts.append(dict(k=k,arm=arm,ref=ref,diff=d.mean(),better=sum(d< -1e-8),worse=sum(d>1e-8),**ci(d,block)))
    write(out/'summary.csv',summary);write(out/'contrasts.csv',contrasts)
    report=dict(shape=scores.shape,groups=len(w),largest=int(count.max()),fold_size=totals.tolist(),overlap=overlap,
                flat=int((np.ptp(scores,axis=1)==0).sum()),range=[float(scores.min()),float(scores.max())],
                hashes={p.name:checksum(p) for p in [ROOT/'PROTOCOL.md',ROOT/'replay.py',ROOT.parent/'panel'/'policies.py',ROOT.parent/'panel'/'aggregate.py']})
    (out/'roster.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(report)
if __name__=='__main__':compare(Path(sys.argv[1]),Path(sys.argv[2]))
