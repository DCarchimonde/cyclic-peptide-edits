"""Score locally sealed plans and resample fixed lists only."""
import csv
from embed import D, POS, P, argparse, np, json, aq, sang, files, Path, RDLogger
from evaluate import interval, table

def run(cache,tc,plan,out):
    RDLogger.DisableLog('rdApp.*')
    out.mkdir(parents=True,exist_ok=True)
    meta=json.loads((plan/'manifest.json').read_text())
    assert P.checksum(plan/'orders.csv')==meta['orders']
    assert P.checksum(D/'recommend.py')==meta['planner']
    assert P.checksum(cache/'Datasets.xlsx')==files['Datasets.xlsx']
    with (plan/'orders.csv').open() as f:orders=list(csv.DictReader(f))
    summary=[];results=[];contrasts=[];stability=[]
    methods=list(orders[0])[5:]
    for s in ('site','aq'):
        records=sang(cache) if s=='site' else aq(cache,tc)[0]
        gs=json.loads((POS/'frozen'/(s+'.json')).read_text())
        q=[r for r in orders if r['src']==s]
        assert len(q)==len(gs)
        good=np.array([not int(r['fallback']) for r in q])
        blocks=np.array([int(r['block']) for r in q])
        vals=[np.array([records[j][1] for j in g['idx']]) for g in gs]
        decisions={m:[list(map(int,r[m].split('.'))) for r in q] for m in methods}
        for i,v in enumerate(vals):
            assert len(v)==int(q[i]['n']) and int(q[i]['group'])==i
            assert decisions['full'][i]==gs[i]['top2']
        for spend in [0,2]:
            loss={}
            for m in methods:
                k=1 if spend==0 else 2
                loss[m]=np.array([float(max(v)-max(v[j] for j in o[:k])) for v,o in zip(vals,decisions[m])])
                for i,v in enumerate(loss[m]):
                    results.append(dict(src=s,group=i,policy=m,per_group=spend,regret=v))
                for pool,use in [('all',np.ones(len(gs),dtype=bool)),('common',good)]:
                    y=loss[m][use]
                    summary.append(dict(src=s,policy=m,per_group=spend,pool=pool,groups=len(y),paid=spend*len(y),
                        regret=y.mean(),hit=(y==0).mean()))
            for a,b in [('plus_mean','plus_path'),('plus_mean','common'),('plus_mean','full'),
                        ('mean','path'),('plus_path','common'),('common','full')]:
                difference=loss[a]-loss[b]
                for pool,use in [('all',np.ones(len(gs),dtype=bool)),('common',good)]:
                    dx=difference[use];block=blocks[use];lo,hi=interval(dx,block)
                    contrasts.append(dict(src=s,policy=a,control=b,per_group=spend,pool=pool,
                            groups=len(dx),blocks=len(set(block)),delta=dx.mean(),lo=lo,hi=hi,
                            wins=int((dx<0).sum()),ties=int((dx==0).sum()),losses=int((dx>0).sum())))
            if spend==2:
                print(s,{k:round(v.mean(),6) for k,v in loss.items()})
        p,q=decisions['plus_draw1'],decisions['plus_draw2']
        stability.append(dict(src=s,complete=int(good.sum()),leader_disagreements=sum(1 for a,b,c in zip(p,q,good) if c and a[0]!=b[0]),
            pair_disagreements=sum(1 for a,b,c in zip(p,q,good) if c and set(a)!=set(b))))
    for name,items in [('summary',summary),('group',results),('contrast',contrasts),('stability',stability)]:
        table(out/(name+'.csv'),items)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    for k in ('cache','transfer','plans','out'):a.add_argument('--'+k,required=True,type=Path)
    arg=a.parse_args()
    run(arg.cache,arg.transfer,arg.plans,arg.out)
