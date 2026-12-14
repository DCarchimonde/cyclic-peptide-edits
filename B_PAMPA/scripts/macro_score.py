"""Score the fixed Rzepiela panels. Integer shifts preserve ties on the printed scale."""
import argparse, json
from collections import Counter
from decimal import Decimal
from pathlib import Path
import numpy as np
import pandas as pd
from rdkit import Chem
from threadpoolctl import threadpool_limits
from budget_joint import probs
from direct_guarantee import protected
from macro_inventory import ROOT, SHA, fetch
from macro_plans import DEST, digest, CAPS, SEED
from macro_lottery import lottery, _coefficients

UNIT=10**7
RADII=(0,.01,.05,.10)

def check(src):
    lock=json.loads((DEST/'lock.json').read_text())
    assert lock['protocol']==digest(DEST.parent/'MACRO_PROTOCOL.md')
    for key,base in [('assets',DEST),('code',ROOT/'scripts')]:
        for f,h in lock[key].items():assert digest(base/f)==h,(key,f)
    assert SHA==lock['source']
    fetch(src,False)
    prior=pd.read_csv(DEST/'prior.csv',float_precision='round_trip')
    plans=pd.read_csv(DEST/'plans.csv',keep_default_na=False)
    ties=pd.read_csv(DEST/'ties.csv')
    assert len(prior)==693 and prior.pair_id.is_unique
    assert len(plans)==lock['panels'] and 2*len(ties)==lock['tie_panels']
    assert not plans.duplicated(['fit','method','cap']).any()
    return prior,plans,ties

def diagnostics(raw,q,menus,idx,out):
    y=np.array([int(Decimal(s)*UNIT) for s in raw.logPeff],dtype='int64')
    assert all(Decimal(s)*UNIT==int(t) for s,t in zip(raw.logPeff,y))
    keys=[Chem.MolToSmiles(Chem.MolFromSmiles(s),isomericSmiles=False) for s in raw.SMILES]
    counts=Counter(keys)
    assert all(counts[keys[i]]==1 for i in idx)
    data={}
    for flag,a in [('archive',y),('selected',y[idx])]:
        v,n=np.unique(a,return_counts=True)
        data[flag]=dict(n=len(a),distinct=len(v),minimum=v.min()/UNIT,maximum=v.max()/UNIT,
            at_min=int(n[0]),at_max=int(n[-1]),sd=float(np.std(a/UNIT,ddof=1)),
            mode=v[np.argmax(n)]/UNIT,mode_n=int(n.max()),quantiles=(np.quantile(a,[.05,.25,.5,.75,.95])/UNIT).tolist())
    span=[]
    for key,n in counts.items():
        if n<2:continue
        t=np.flatnonzero(np.array(keys)==key)
        span.append((n,len(set(raw.SMILES.iloc[t])),np.ptp(y[t])/UNIT))
    spans=np.array(span)
    data['duplicates']=dict(keys=len(spans),rows=int(spans[:,0].sum()),same_smiles=int(sum(spans[:,1]==1)),
            nonzero_range=int(sum(spans[:,2]>0)),ranges_q0_q25_q50_q75_q100=np.quantile(spans[:,2],[0,.25,.5,.75,1]).tolist(),
            note="Repeated connectivity has no known replicate semantics and was excluded before grouping.")
    selected=y[idx]
    eligible=np.array([not np.isin(selected[g],[y.min(),y.max()]).any() for g in menus])
    local=np.array([not np.isin(selected[g],[selected.min(),selected.max()]).any() for g in menus])
    data['groups']=dict(n=len(menus),omit_archive_extrema_left=int(eligible.sum()),
        omit_selected_extrema_left=int(local.sum()),zero_span=int(sum(np.ptp(selected[g])==0 for g in menus)),
        within_range_quantiles=np.quantile([np.ptp(selected[g])/UNIT for g in menus],[0,.25,.5,.75,1]).tolist())
    (out/'outcome_audit.json').write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
    return selected,eligible,local

def table(groups,p,y,masks,r):
    """Evaluate only distinct local read subsets. No hidden score enters protected()."""
    ng=len(groups)
    out=np.empty((len(masks),ng,6))
    for j,g in enumerate(groups):
        seen=masks[:,g]
        bits=seen@(1<<np.arange(len(g)))
        values=y[g]; v=p[g]; err=int(round(r*UNIT))
        gap=(values.max()-values)/UNIT
        hit=(values.max()-values)<=1
        for b in np.unique(bits):
            keep=(b & (1<<np.arange(len(g))))!=0
            assert sum(keep)!=1
            rec,cert=protected(v,np.where(keep,values,np.nan),err)
            assert np.all(rec[~keep]==v[~keep])
            gain=gap@(v-rec)
            assert gain>=cert/UNIT-1.e-12 and cert>=0
            if not r:assert abs(gain-cert/UNIT)<1.e-12
            out[bits==b,j]=[gap@rec,hit@rec,gain,cert/UNIT,float(np.any(rec!=v)),float(keep.all())]
    return out

def exact_controls(groups,p,y,k):
    z=lottery(groups,p,y/UNIT,k)
    _,coef=_coefficients(tuple(sorted(map(len,groups))),k)
    vals=[]
    for g in groups:
        o=g[np.argsort(y[g],kind='stable')]
        a,b=coef[len(g)]
        mass=a*p[o]+b*np.r_[0.,np.cumsum(p[o][:-1])]
        gap=y[o[-1]]-y[o]
        vals.append([mass@gap/UNIT,mass@(gap<=1)])
    v=np.array(vals)
    assert abs(z['regret']-v[:,0].mean())<1.e-12
    return v,z['ways']

def run(src,out):
    q,plans,ties=check(src)
    out.mkdir(exist_ok=True,parents=True)
    raw=pd.read_csv(src,dtype=str,keep_default_na=False)
    assert len(raw)==3600 and raw.Compound.is_unique
    groups=[g.index.to_numpy() for _,g in q.groupby('group_id',sort=False)]
    assert len(groups)==239
    idx=q.pair_id.str[1:].astype(int).values-1
    y,ok,local=diagnostics(raw,q,groups,idx,out)
    count=len(groups)
    boot=np.random.default_rng(SEED).integers(0,count,size=(20000,count))
    def ci(v):
        return np.quantile(v[boot].mean(axis=1),[.025,.975])
    rows=[]; tr=[]; pairs=[]; tie_stat=[]; random=[]
    def save(name,x):
        pd.DataFrame(x).to_csv(out/(name+'.csv'),index=False,float_format='%.13g',lineterminator='\n')
    for fit in ('historical','singletons'):
        p=q[fit+'_p'].values.astype(float)
        for g in groups:assert np.array_equal(probs(q[fit].values[g]),p[g])
        M=[np.zeros(len(q),bool)]
        meta=[('prior',0,0)]
        for t in plans[plans.fit==fit].itertuples():
            mask=q.pair_id.isin(t.bought.split()).to_numpy()
            assert mask.sum()==len(t.bought.split())==t.spend<=t.cap
            M.append(mask);meta.append((t.method,t.cap,t.spend))
        fixed=len(M)
        for perm in ties[ties.fit==fit].itertuples():
            for kind in ['coverage','exposure']:
                z=np.unpackbits(np.frombuffer(bytes.fromhex(getattr(perm,kind)),dtype=np.uint8))
                assert z[len(q):].sum()==0 and z.sum()<=173
                M.append(z[:len(q)].astype(bool));meta.append((kind,perm.permutation,int(z.sum())))
        M=np.array(M)
        for r in RADII:
            a=table(groups,p,y,M if not r else M[:fixed],r)
            zone={}
            for i,(method,cap,spend) in enumerate(meta[:fixed]):
                v=a[i];loss,hit,gain,cert,changed,full=v.mean(axis=0)
                zone[cap,method]=v[:,0]
                assert abs(a[0,:,0].mean()-loss-gain)<1.e-12 and np.all(v[:,2]>=-1.e-12)
                if spend==693 and not r:assert loss<1.e-12 and abs(hit-1)<1.e-12
                rows.append(dict(fit=fit,cap=cap,method=method,spend=spend,radius=r,regret=loss,hit=hit,
                    gain=gain,guarantee=cert,changed=int(v[:,4].sum()),complete=int(v[:,5].sum()),
                    without_archive_extremes=v[ok,0].mean(),without_selected_extremes=v[local,0].mean(),
                    gain_from_partial=(v[:,2]*(1-v[:,5])).mean(),changed_partial=int((v[:,4]*(1-v[:,5])).sum())))
            if r:continue
            for cap in CAPS:
                k=next(s for m,c,s in meta[:fixed] if m=='integrated' and c==cap)
                rv,ways=exact_controls(groups,p,y,k)
                zone[cap,'uniform_no_singles']=rv[:,0]
                random.append(dict(fit=fit,cap=cap,spend=k,regret=rv[:,0].mean(),hit=rv[:,1].mean(),
                    gain=zone[0,'prior'].mean()-rv[:,0].mean(),without_archive_extremes=rv[ok,0].mean(),sets=ways))
                for key in ['prior','coverage','exposure','margin','bound','independent','uniform_no_singles']:
                    diff=zone[0 if key=='prior' else cap,key]-zone[cap,'integrated']
                    low,hi=ci(diff)
                    pairs.append(dict(fit=fit,cap=cap,control=key,control_minus_integrated=diff.mean(),
                        q025=low,q975=hi,better=int(sum(diff>1.e-12)),worse=int(sum(diff< -1.e-12)),
                        tie=int(sum(abs(diff)<=1.e-12)),without_archive_extremes=diff[ok].mean()))
            for i in range(fixed,len(meta)):
                kind,draw,spend=meta[i]
                v=a[i]
                tr.append(dict(fit=fit,method=kind,permutation=draw,spend=spend,regret=v[:,0].mean(),
                    hit=v[:,1].mean(),gain=v[:,2].mean(),changed=int(v[:,4].sum())))
            for kind in ['coverage','exposure']:
                z=[t for t in tr if t['fit']==fit and t['method']==kind]
                m=np.array([t['regret'] for t in z])
                assert len(m)==256
                v=zone[173,'integrated'].mean()
                tie_stat.append(dict(fit=fit,method=kind,draws=len(m),min_spend=min(t['spend'] for t in z),
                    max_spend=max(t['spend'] for t in z),mean=m.mean(),q025=np.quantile(m,.025),
                    q975=np.quantile(m,.975),integrated=v,control_better=int(sum(m<v-1.e-12)),tied=int(sum(abs(m-v)<=1.e-12))))
    for name,t in [('scores',rows),('paired',pairs),('lottery',random),('tie_scores',tr),('tie_summary',tie_stat)]:
        save(name,t)
    log=dict(fixed=len(rows),permuted=len(tr),paired=len(pairs),lotteries=len(random),
        bootstrap_draws=len(boot),seed=SEED,identity_failures=0,menu_checks=count*(len(rows)+len(tr)),
        source_sha=SHA,lock_sha=digest(DEST/'lock.json'))
    (out/'checks.json').write_text(json.dumps(log,indent=2,sort_keys=True)+'\n')
    print(log)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--csv',type=Path,default=ROOT/'cache/jm1c02090_si_001.csv')
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    with threadpool_limits(1):
        run(args.csv,args.out)
