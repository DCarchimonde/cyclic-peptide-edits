"""Post-score sensitivity: hold the positional ridge model fixed, vary the decision objective."""
from lock_site import *
from evaluate import table,interval,link
from scipy.stats import qmc
from scipy.special import ndtri
from itertools import combinations

def compare(cache,tc,out):
    check(cache)
    P.RDLogger.DisableLog('rdApp.*')
    out.mkdir(parents=True,exist_ok=True)
    meta=json.loads((home/'frozen/manifest.json').read_text())
    summary=[]; records=[]; estimates=[]
    for src in ['site','aq']:
        rows=aq(cache,tc)[0] if src=='aq' else sang(cache)
        tr,gs,_=split('site',rows)
        ms=json.loads((home/'frozen'/(src+'.json')).read_text())
        assert [g['idx'] for g in ms]==[[i for k,i,t in group] for group in gs]
        assert not {i for k,i in tr}&{i for g in ms for i in g['idx']}
        reg=Ridge(alpha=10,solver='lsqr',tol=1e-9,max_iter=2000).fit(
            features([Chem.MolFromSmiles(k) for k,i in tr]),[rows[i][1] for k,i in tr])
        scale=meta[src]['scale']
        fp=gen.GetMorganGenerator(radius=2,fpSize=2048)
        cases=[]; budget=len(ms)*2; counter=0
        for i,(group,old) in enumerate(zip(gs,ms)):
            mol=[Chem.MolFromSmiles(k) for k,_,_ in group]
            n=len(mol); assert 3<=n<=8
            raw=reg.predict(features(mol))
            idx=sorted(range(n),key=lambda j:-raw[j])
            assert idx[:2]==old['top2']
            mu=raw[idx]
            v=[fp.GetFingerprint(mol[j]) for j in idx]
            sim=np.array([DataStructs.BulkTanimotoSimilarity(x,v) for x in v])
            ct=dual(ceiling(mu,sim,scale))
            cov=np.linalg.cholesky(.75*sim+.25*np.eye(n))
            z=ndtri(np.clip(qmc.Sobol(n,scramble=True,seed=741+i).random_base2(12),1e-14,1-1e-14))@cov.T*scale
            xs=mu+np.vstack([z,-z])
            allsets={(): (0,0)}
            for k in range(2,n+1):
                for c in combinations(range(1,n),k-1):
                    a=(0,)+c
                    gain=round(1e9*(xs[:,a].max(axis=1)-xs[:,0]).mean())
                    allsets[tuple(idx[j] for j in a)]=(gain,risk(ct,[])-risk(ct,a))
            assert len(allsets)==2**(n-1)
            cases.append(allsets); counter+=len(allsets)
        plans={'two':[tuple(g['top2']) for g in ms]}
        for h in range(5):
            opt=[]
            for choices in cases:
                levels={}
                for a,(u,w) in choices.items():
                    score=(4-h)*u+h*w
                    if len(a) not in levels or levels[len(a)][0]<score:levels[len(a)]=(score,a)
                opt.append(levels)
            plans['mix'+str(h)]=pack(opt,budget)
            if h==0:
                plans['whole']=pack([{0:b[0],max(b):b[max(b)]} for b in opt],budget)
        # Scores enter only here, after construction of all schedules.
        block=link(ms)
        for arm,pl in plans.items():
            assert sum(map(len,pl))==budget
            loss=[]; counts=[]; f=[]; ints=[]
            for i,(g,a) in enumerate(zip(ms,pl)):
                x=np.array([rows[j][1] for j in g['idx']])
                y=x.max()-max(x[j] for j in (a or g['prior']))
                u,w=cases[i][a]
                ints.append(u);f.append(w)
                loss.append(y);counts.append(len(a))
                records.append(dict(src=src,group=i,arm=arm,orders='.'.join(map(str,a)),n=len(x),paid=len(a),
                           block=block[i],regret=y,gauss=u,forest=w))
            if arm=='two':base_loss=np.array(loss)
            lo,hi=interval(np.array(loss)-base_loss,block)
            estimates.append(dict(src=src,arm=arm,sets=counter,reads=budget,skip=counts.count(0),
                   full=sum(len(a)==len(g['idx']) for a,g in zip(pl,ms)),mean=np.mean(loss),lo=lo,hi=hi,
                   expected_gain=np.mean(ints)*1e-9,robust_reduction=np.mean(f)*1e-9))
            print(src,arm,counter,counts.count(0),round(np.mean(loss),6),round(lo,5),round(hi,5))
    table(out/'bridge.csv',estimates)
    table(out/'allocations.csv',records)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    for k in ['cache','transfer','out']:a.add_argument('--'+k,type=Path,required=True)
    args=a.parse_args()
    compare(args.cache,args.transfer,args.out)
