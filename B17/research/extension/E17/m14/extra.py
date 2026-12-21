"""Paired fixed and exact-rebudgeted document resampling for PappExtra.

Default: planning only. Pass --score to evaluate both comparisons after rebuilding
every schedule. Add --strict for the version with alternate eligibility. Uses the sibling R13 and E17 archives. Writes only m14/extra.
"""
from pathlib import Path
import argparse
import csv
import json
import math
import numpy as np
from threadpoolctl import threadpool_limits

from ablation import optimize, guard_bounds, digest, p, ev, independent13, SEED, DRAWS, METRICS

OUT = Path(__file__).resolve().parent/'extra'
E = OUT.parents[1]
NAME = 'PappExtra'
PAIRS = [('new','two'),('new','guard')]


def write(file, rows):
    with (OUT/file).open('w',encoding='utf-8',newline='') as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def allocate(doc, frozen):
    groups = doc['targets']
    assert doc['id']==NAME and frozen['groups']==[x['ids'] for x in groups]
    assert doc['sigma']==frozen['scale']
    g = len(groups)
    labels,indices = np.unique(doc['blocks'],return_inverse=True)
    k = len(labels)
    assert len(indices)==g
    draws = np.random.default_rng(SEED).multinomial(k,np.ones(k)/k,DRAWS)
    n = np.vstack([np.ones(g,dtype=int),draws[:,indices]])
    # Equal multiplicities always have identical optima and numerical guard values.
    unique,first,back = np.unique(n,axis=0,return_index=True,return_inverse=True)
    order = np.argsort(first)
    unique = unique[order]
    back = np.argsort(order)[back.ravel()]
    assert back[0]==0 and np.array_equal(unique[back],n)
    size = unique.sum(axis=1)
    print('Documents',k,'groups',g,'unique rosters',len(size),'draws',DRAWS,flush=True)
    table = frozen['actions']
    levels = [[a['reads'] for a in row] for row in table]
    actions = [(i,a) for i,row in enumerate(table) for a in row]
    steps = [(i,a['reads']) for i,a in actions]
    cost = np.array([z for i,z in steps])
    # Retain group-specific 8192-point simulations from the locked roster.
    sample = [p.design.sample(t,i,doc['sigma']) for i,t in enumerate(groups)]
    ref = [v[:,:2].min(axis=1) for v in sample]
    b = np.stack([ref[i] for i,c in steps])
    a = np.stack([sample[i][:,:(c or 1)].min(axis=1) for i,c in steps])
    nominal = np.array([r['nominal'] for i,r in actions])
    assert a.shape[1]==8192 and np.max(np.abs((b-a).mean(axis=1)-nominal))<1e-11
    dt=.002
    grid=np.arange(0,max(a.max(),b.max())+2*dt,dt)
    assert grid[-1]>max(a.max(),b.max())
    low=np.zeros((len(cost),len(grid)-1))
    for j,(x,y) in enumerate(zip(a,b)):
        if cost[j]!=2:
            left=np.searchsorted(np.sort(x),grid[:-1],'right')
            right=np.searchsorted(np.sort(y),grid[1:],'left')
            low[j]=(left-right)/len(x)
    jump=(a==0).mean(axis=1)-(b==0).mean(axis=1)
    pair=np.zeros((len(size),len(actions)),dtype=np.int16)
    pair[:,cost==2]=unique
    plans={'two':pair}
    checks=[]
    for m,attr,raw in [('guard','nominal','prefix'),('new','stress','stress')]:
        price=(np.ones(len(cost)) if m=='guard'
               else np.array([r['stress_price'] for i,r in actions]))
        values=np.array([r[attr] for i,r in actions])
        assert np.all(price>=0) and np.max(np.abs(values-price*nominal))<1e-11
        chosen=np.vstack([optimize(values,levels,unique[i:i+256])
                          for i in range(0,len(size),256)])
        assert np.all(chosen@cost==2*size)
        offset=np.cumsum([0]+list(map(len,table)))[:-1]
        for row in np.unique(np.linspace(0,len(size)-1,7,dtype=int)):
            ix=np.repeat(np.arange(g),unique[row])
            which=p.oracle([table[i] for i in ix],attr)
            assert np.array_equal(chosen[row],np.bincount(offset[ix]+which,minlength=len(cost)))
        value,passed,bound,exact=guard_bounds(price,chosen,(grid,low,jump,b,a),size)
        assert abs(value-frozen['gate'][raw]['minimum'])<1e-10
        plans[m]=np.where(passed[:,None],chosen,pair)
        assert np.all(plans[m]@cost==2*size)
        assert [list(range(z)) for z in cost[plans[m][0]>0]]==frozen['plans'][m][0]['sets']
        checks.append(dict(panel=NAME,policy=m,docs=k,groups=g,draws=DRAWS,
                           unique_including_full=len(size),forecast_minimum=value,
                           accepted=int(passed[0]),min_bound=bound[back[1:]].min(),
                           exact_checks=exact,fallbacks=int((~passed[back[1:]]).sum()),
                           min_groups=int(size.min()),max_groups=int(size.max()),
                           schedule_sha256=digest(plans[m][back])))
        print(m,checks[-1],flush=True)
    write('guard_checks.csv',checks)
    return steps,unique,plans,back


def observations(doc):
    data=E/'m15/transfer'
    roster={int(r['activity_id']):r for r in ev.read(data/'final_roster.csv')}
    values={int(z['activity_id']):z for z in p.load(data/'outcomes.json')['activities']}
    result=[]
    selected={int(a) for t in doc['targets'] for a in t['ids']}
    assert selected.issubset(roster.keys()) and selected.issubset(values.keys())
    for i,t in enumerate(doc['targets']):
        row=[]
        for ix in t['ids']:
            r,z=roster[int(ix)],values[int(ix)]
            assert z['standard_type']=='Papp' and z['standard_relation']=='='
            assert z['standard_units']==r['unit'] and z['assay_chembl_id']==r['assay']
            assert z['document_chembl_id']==r['document']==doc['blocks'][i]
            v=float(z['standard_value'])*float(r['multiplier'])
            assert v>0 and math.isfinite(v)
            row.append(math.asinh(v))
        result.append(np.array(row))
    return result


def score(doc, steps, unique, plans, back):
    observed=observations(doc)
    s=doc['sigma']
    g=len(observed)
    loss=np.array([observed[i].max()-observed[i][:(n or 1)].max() for i,n in steps])
    owner=np.array([i for i,n in steps])
    cost=np.array([n for i,n in steps])
    size=unique.sum(axis=1)
    cuts=np.unique(np.r_[0.,loss/s])
    indicators=(loss[:,None]/s<=cuts).astype(float)
    fixed={key:v[0]*unique[:,owner] for key,v in plans.items()}
    rows=[];changes=[];estimates=[]
    for policy,slots in plans.items():
        idx=slots[0]>0
        assert idx.sum()==g
        for j,(c,r) in enumerate(zip(cost[idx],loss[idx])):
            changes.append(dict(panel=NAME,policy=policy,group=j+1,document=doc['blocks'][j],
                                reads=c,regret=r,hit=int(r==0.)))
    for A,B in PAIRS:
        a=plans[A][0]>0
        b=plans[B][0]>0
        la,lb=loss[a],loss[b]
        ca,cb=cost[a],cost[b]
        exact=independent13.gain(lb/s,la/s)
        estimates.append(dict(panel=NAME,A=A,B=B,groups=g,groups_changed=int(sum(ca!=cb)),
                              reads_moved=int(np.maximum(ca-cb,0).sum()),
                              smaller=int(sum(la<lb)),larger=int(sum(la>lb)),
                              changed_but_tied=int(sum((ca!=cb)&(la==lb))),
                              hits_added=int(sum((la==0)&(lb>0))),hits_lost=int(sum((lb==0)&(la>0))),
                              gross_gain=np.maximum(lb-la,0).sum(),gross_loss=np.maximum(la-lb,0).sum(),
                              delta_regret=(la-lb).mean(),delta_hit=(sum(la==0)-sum(lb==0))/g,
                              least_gain=exact))
        for method,schedules in [('fixed',fixed),('replanned',plans)]:
            diff=schedules[A]-schedules[B]
            z=(diff@indicators)/size[:,None]
            regret=(diff@loss)/size
            least=ev.least(z,np.diff(cuts))
            assert abs(least[0]-exact)<1e-11
            assert np.max(np.abs(z[:,:-1]@np.diff(cuts)+regret/s))<1e-10
            for metric,v in zip(METRICS,[regret,z[:,0],least]):
                ds=v[back[1:]]
                lo,med,hi=np.percentile(ds,[2.5,50,97.5])
                rec=dict(panel=NAME,A=A,B=B,method=method,metric=metric,estimate=v[0],low=lo,
                         median=med,high=hi,draws=DRAWS,unit='document',docs=len(set(doc['blocks'])),
                         off_budget_A=int(sum((schedules[A]@cost!=2*size)[back[1:]])),
                         off_budget_B=int(sum((schedules[B]@cost!=2*size)[back[1:]])))
                rows.append(rec)
                print(A,B,method,metric,v[0],lo,hi)
    write('contrasts.csv',estimates)
    write('intervals.csv',rows)
    write('groups.csv',changes)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--score',action='store_true',help='Open measured outcomes only after all schedules are final.')
    ap.add_argument('--strict',action='store_true',help='Use the locked 118-group roster and its own forecast ordering.')
    args=ap.parse_args()
    if args.strict:
        OUT=OUT/'strict'
    directory=E/('strict' if args.strict else 'new')
    OUT.mkdir(exist_ok=True,parents=True)
    doc=p.load(directory/'input/PappExtra.json')
    q=p.load(directory/'plans/PappExtra.json')
    if args.strict:
        original=p.load(E/'new/input/PappExtra.json')
        assert len(doc['targets'])==118 and len(set(doc['blocks']))==106
        expected=[sorted(t['ids']) for k,t in enumerate(original['targets'],1) if k not in (26,75,76)]
        assert sorted(expected)==sorted(sorted(t['ids']) for t in doc['targets'])
    else:
        assert len(doc['targets'])==121 and len(set(doc['blocks']))==108
    with threadpool_limits(limits=1):
        prepared=allocate(doc,q)
        if args.score:
            score(doc,*prepared)
