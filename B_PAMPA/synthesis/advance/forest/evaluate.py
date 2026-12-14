"""Score archived plans without returning any evaluation label to the planner."""
from historical import oldkeys
from lock import *
from score import table,link
from functools import reduce

def interval(v,clusters):
    labels=np.unique(clusters,return_inverse=True)[1];n=int(labels.max()+1)
    sums=np.bincount(labels,weights=v);counts=np.bincount(labels)
    rng=np.random.default_rng(187)
    sample=[]
    for j in range(50):
        k=rng.integers(0,n,size=(200,n))
        sample.extend(sums[k].sum(1)/counts[k].sum(1))
    return np.quantile(sample,[.025,.975])

def choose(asked,available,radius):
    # Only paid responses are an input. Fallback is 0 on an unopened group.
    if not asked:return 0
    assert 0 in asked and set(available)==set(asked)
    i=max(sorted(asked),key=available.get)
    return i if available[i]-available[0]>2*radius else 0

def score(cache,plans,out,rc,tc):
    check(cache);P.RDLogger.DisableLog('rdApp.*')
    out.mkdir(exist_ok=True,parents=True)
    m=json.loads((plans/'manifest.json').read_text())
    for p in [BASE/i for i in ['lock.py','sources.py','PROTOCOL.md','forest.py']]+[SYN/'transfer'/i for i in ['plan.py','pooled.py']]:
        assert m['hashes'][p.name]==P.checksum(p)
    original=oldkeys(rc,tc)
    assert len(original)==len(set(original))
    report=[];summary=[];contrast=[];keys={};gates=[];logs=[]
    for src in names:
        meta=m['tasks'][src]
        if 'hash' not in meta:continue
        f=plans/(src+'.json')
        assert P.checksum(f)==meta['hash']
        qs=json.loads(f.read_text());G=len(qs)
        linked=link([dict(tags=q['clusters']) for q in qs])
        rawrows=records(cache,src)
        ids=[q['indices'] for q in qs]
        st=[{Chem.MolToSmiles(Chem.MolFromSmiles(rawrows[i][0]),False) for i in a} for a in ids]
        keys[src]=set.union(*st)
        assert len(keys[src])==meta['products']==sum(map(len,ids))
        uniq=np.array([not bool(t&original) for t in st])
        a=[np.array([rawrows[i][1] for i in g]) for g in ids]
        b=[np.array([rawrows[i][2] for i in g]) for g in ids] if src in ('tb','tm') else a
        assert np.isfinite(np.concatenate(a+b)).all()
        report.append(dict(task=src,groups=G,products=len(keys[src]),n_old=len(keys[src]&original),untouched=int(sum(uniq)),
            clusters=len(set(linked)),largest=int(np.bincount(linked).max()),matched=int(sum(np.concatenate(a)==np.concatenate(b))) if b is not a else '',
            median_abs=float(np.median(abs(np.concatenate(a)-np.concatenate(b)))) if b is not a else ''))
        comparisons=[(src,a,b)] if b is a else [(src,a,b),(src+'_reverse',b,a),(src+'_within',a,a)]
        for name,read,score in comparisons:
            deltas={};paid={}
            for arm in ['prior','two','pair','whole','flex','restricted','forest']:
                if arm not in qs[0]:continue
                stats=[];sig=meta['scale']
                for j,(q,x,v) in enumerate(zip(qs,read,score)):
                    s=q[arm];purchased={i:x[i] for i in s}
                    i=choose(s,purchased,0);u=v[i];t=v.max();z=risk(q['cert'],s)/1e9
                    loss=t-u
                    stats.append((len(s),loss,float(t==u),z,int(u>v[0]),int(u<v[0]),int(len(s)==len(x)),int(not s)))
                    if name==src:
                        logs.append(dict(task=name,group=j,arm=arm,reads=len(s),n=len(x),block=linked[j],clean=int(uniq[j]),loss=loss,bound=z))
                ar=np.array(stats);ad=ar.sum(0);avg=ar.mean(0)
                assert ad[0]==(0 if arm=='prior' else 2*G)
                deltas[arm]=ar[:,1];paid[arm]=ar[:,0]
                summary.append(dict(task=name,arm=arm,groups=G,reads=int(ad[0]),loss=avg[1],hit=avg[2],bound=avg[3],better=int(ad[4]),worse=int(ad[5]),full=int(ad[6]),skipped=int(ad[7])))
                if name==src and arm in ['forest','flex']:
                    for r in ([0,.05,.10,.25] if src in ['site','logp','syr'] else [0,.0005,.001,.002] if src=='ri' else [0,1,2,5]):
                        errors=[];harms=0
                        for q,x,v in zip(qs,read,score):
                            s=q[arm];i=choose(s,{k:x[k] for k in s},r)
                            errors.append(v.max()-v[i]);harms+=int(v[i]<v[0])
                        gates.append(dict(task=src,arm=arm,halfwidth=r,loss=np.mean(errors),harmful=harms))
            for arm in deltas:
                if arm=='forest':continue
                d=deltas['forest']-deltas[arm]
                l,r=interval(d,np.arange(G));u,v=interval(d,linked)
                contrast.append(dict(task=name,comparator=arm,delta=np.mean(d),q025=l,q975=r,block025=u,block975=v,
                 wins=int(sum(d<0)),losses=int(sum(d>0)),clean_n=int(sum(uniq)),clean_delta=np.mean(d[uniq]) if any(uniq) else '',
                 clean_forest=int(paid['forest'][uniq].sum()),clean_other=int(paid[arm][uniq].sum())))
            print(name,[(k,round(float(v.mean()),6)) for k,v in deltas.items()],flush=True)
    for f,data in [('summary',summary),('comparisons',contrast),('screen',report),('intervals',gates),('bygroup',logs)]:table(out/(f+'.csv'),data)
    P.save(out/'overlap.json',dict(n_legacy=len(original),distinct=len(set.union(*keys.values())),
               pairs={k+'_'+v:len(keys[k]&keys[v]) for k,v in combinations(keys,2)}))
if __name__=='__main__':
    a=argparse.ArgumentParser()
    for k in ['cache','out','retention','transfer','plans']:a.add_argument('--'+k,required=True,type=Path)
    ar=a.parse_args();score(ar.cache,ar.plans,ar.out,ar.retention,ar.transfer)
