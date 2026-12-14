"""Within-formula scale and read-count/order swaps. No trial readout in the planner."""
import sys,os
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'forest'))
from lock import *
from scipy.special import ndtr
from sklearn.ensemble import ExtraTreesRegressor
from collections import defaultdict
more={'fusion':('Phase Change/CRC Handbook Heat of Fusion.tsv','Hfus'),
      'vap':('Phase Change/CRC Handbook Heat of Vaporization.tsv','HvapTb'),
      'tc':('Critical Properties/IUPACOrganicCriticalProps.tsv','Tc'),
      'pc':('Critical Properties/IUPACOrganicCriticalProps.tsv','Pc')}
def load_src(src,cache):
    if src not in more:return records(cache,src)
    path,field=more[src];joins=lookup(cache)
    return [(joins[a['CAS']],float(a[field]),None) for a in csv.DictReader(raw(cache,path),delimiter='\t')
            if a['CAS'] in joins and valid(a[field])]
def binaries(rows):
    d=defaultdict(list);f=defaultdict(list)
    for i,(s,_,_) in enumerate(rows):
        info=P.identity('generic',{'smiles':s})
        if isinstance(info,str):continue
        d[info[0]].append((i,info[2]))
    for k,t in d.items():
        if len(t)==1:f[t[0][1]].append((k,t[0][0]))
    return [g for g in f.values() if len(g)==2]
def calculate_sigma(training,y,binrows):
    x=np.array([P.descriptors(Chem.MolFromSmiles(k)) for k,_ in training])
    reg=ExtraTreesRegressor(n_estimators=128,min_samples_leaf=2,random_state=741,n_jobs=1).fit(x,y)
    a=[Chem.MolFromSmiles(k) for g in binrows for k,_ in g]
    mu=reg.predict([P.descriptors(m) for m in a])
    vals=np.array([v for g in binrows for k,v in g])
    fp=gen.GetMorganGenerator(radius=2,fpSize=2048)
    fps=[fp.GetFingerprint(m) for m in a]
    den=np.array([2*(1-.75*DataStructs.TanimotoSimilarity(s,t)) for s,t in zip(fps[::2],fps[1::2])])
    e=vals-mu
    return float(np.sqrt(np.mean((e[::2]-e[1::2])**2/den)))
def build2(cache,folder):
    check(cache);P.RDLogger.DisableLog('rdApp.*')
    P.pack=lambda *args:set()
    folder.mkdir(exist_ok=True,parents=True)
    meta=dict(tasks={},code=P.checksum(HERE/'fit.py'),protocol=P.checksum(HERE/'PROTOCOL.md'))
    # New endpoints are locked before the diagnostic replay of the original six.
    for src in list(more)+names:
        rows=load_src(src,cache)
        tr,tests,details=split(src,rows);pairs=binaries(rows)
        details['pairs']=len(pairs);meta['tasks'][src]=details;print(src,details,flush=True)
        if len(tr)<50 or len(tests)<10 or len(pairs)<10:continue
        fitrows={i for _,i in tr};used={i for g in tests for k,i,_ in g}
        assert all(i not in fitrows|used for g in pairs for k,i in g)
        y=np.array([rows[i][1] for k,i in tr]);structures=[r[0] for r in rows]
        sigma2=calculate_sigma(tr,y,[[(k,rows[i][1]) for k,i in g] for g in pairs])
        del rows
        s,ms=P.generate(tr,y,tests)
        original=json.loads((BASE/'frozen'/(src+'.json')).read_text()) if src in names else None
        fp=gen.GetMorganGenerator(radius=2,fpSize=2048)
        out=[];F=[[],[]];I=[[],[]]
        orders=[]
        for i,g in enumerate(ms):
            v=[fp.GetFingerprint(Chem.MolFromSmiles(structures[j])) for j in g['first']]
            sim=np.array([DataStructs.BulkTanimotoSimilarity(x,v) for x in v])
            mu=np.array(g['mu']);row=dict(idx=g['first'],tags=g['tags'])
            for j,c in enumerate([s,sigma2]):
                d=mu[1:]-mu[0];sd=c*np.sqrt(2*(1-.75*sim[0,1:]))
                z=d/sd;gain=sd*np.exp(-.5*z*z)/np.sqrt(2*np.pi)+d*ndtr(z)
                pair=g['pair'] if j==0 else int(gain.argmax()+1)
                row[('pair','pair_c')[j]]=[0,pair]
                C=schedules(dual(ceiling(mu,sim,c)),len(v));F[j].append(C)
                I[j].append(options(dict(g,pair=pair),v,c,741+i))
            out.append(row)
        for cases,arm in [(F[0],'forest'),(F[1],'forest_c'),(I[0],'flex'),(I[1],'flex_c')]:
            sched=pack(cases,2*len(ms))
            for i,(q,a) in enumerate(zip(out,sched)):
                q[arm]=sorted(a)
                if original and arm in ['forest','flex']:
                    assert q['idx']==original[i]['indices'] and q[arm]==sorted(original[i][arm])
        for i,q in enumerate(out):
            q['flex_counts']=sorted(F[0][i][len(q['flex'])][1])
            q['forest_counts']=sorted(I[0][i][len(q['forest'])][1])
        fn=folder/(src+'.json');dump(fn,out);details.update(scale=s,pair_scale=sigma2,plan=P.checksum(fn))
        P.save(folder/'index.json',meta)
        print('sealed',src,flush=True)
    P.save(folder/'index.json',meta)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    for key in ['cache','out']:a.add_argument('--'+key,type=Path,required=True)
    ar=a.parse_args();build2(ar.cache,ar.out)
