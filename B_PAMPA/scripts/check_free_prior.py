"""Check the retrospective prior by a primal fit and independently aggregated scores."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from pathlib import Path
import json
import numpy as np
from rdkit import Chem, rdBase
from threadpoolctl import threadpool_limits
from pair_chemistry import ROOT, canonical, identity, edits_for
from replicate_multicentre import reconstruct, table, LOCK
from check_calendar import inputs


def nh(structure):
    """Count other ring NHs by distance from the site in a circular heteroatom list."""
    parent, _, site = structure
    mol = Chem.MolFromSmiles(parent)
    ring, = [c for c in Chem.GetSymmSSSR(mol) if len(c)>=9 and site in c]
    ids = [k for k in ring if mol.GetAtomWithIdx(k).GetAtomicNum() in (7,8)]
    c = ids.index(site)
    count = Counter(min(abs(i-c),len(ids)-abs(i-c)) for i,k in enumerate(ids)
                    if mol.GetAtomWithIdx(k).GetAtomicNum()==7
                    and mol.GetAtomWithIdx(k).GetTotalNumHs()==1)
    assert count[0]==1
    return [count[d] for d in (1,2,3)]


def groups(keys,meta):
    result=defaultdict(list)
    for k in keys:
        result[meta[k]['group_id']].append(k)
    return result.values()


def centered(keys,meta,structures,labels=None):
    r={}
    for g in groups(keys,meta):
        x=np.array([nh(structures[k])+([] if labels is None else [labels[k]]) for k in g],float)
        r.update(zip(g,x-x.mean(axis=0),strict=True))
    return np.stack([r[k] for k in keys])


def predict(train,x,q):
    # K = (HH')/12. Primal penalty on the original counts is 12*0.125.
    z=train[:,:3]
    w=np.linalg.solve(z.T@z+1.5*np.eye(3),z.T@train[:,3])
    return dict(zip(x,q[:,:3]@w,strict=True)), w


def average(rows):
    return {k:np.mean(v,axis=0) for k,v in rows.items()}


def collapse(rows):
    result=defaultdict(list)
    for k,v in rows.items():
        result[k[:-1]].append(v)
    return average(result)


def loss(ids,pred,observations):
    best=max(pred[k] for k in ids)
    top=max(observations[k] for k in ids)
    gap=[top-observations[k] for k in ids if pred[k]>=best-1e-7]
    return np.mean(gap),sum(d<=1e-7 for d in gap)/len(gap)


def max_error(a,b):
    assert a.keys()==b.keys()
    err=max(float(np.max(abs(np.array(a[k])-b[k]))) for k in b)
    assert err<=1e-10,err
    return err


def run(source):
    target='kernel_counts'
    active={r['pair_id'] for r in table(ROOT/'results/model/series_sensitivity/out_of_series_predictions.csv')
            if r['model']=='chem_site'}
    data=[r for r in table(ROOT/'results/pairs/edits.csv') if r['pair_id'] in active
          and r['source'] in ('2020_Townsend','2021_Kelly')]
    sizes=Counter(r['group_id'] for r in data)
    d={r['pair_id']:r for r in data if sizes[r['group_id']]>=2}
    assert len(d)==2336 and len(groups(d,d))==1094
    structure,y=reconstruct({},set(d))
    h=centered(d,d,structure,y)
    stats=defaultdict(list)
    for s in sorted({v['source'] for v in d.values()}):
        ix=np.array([v['source']==s for v in d.values()])
        keys=[k for k in d if d[k]['source']==s]
        p,_=predict(h[~ix],keys,h[ix])
        for ids in groups(keys,d):
            stats[s,d[ids[0]]['protocol_id'],target].append(loss(ids,p,y))
    dev=average(stats)
    protocols={(r['source'],r['protocol_id'],r['model']):(float(r['regret']),float(r['hit']))
               for r in table(source/'protocols.csv')}
    error={'selected_protocols':max_error(dev,{k:v for k,v in protocols.items() if k[-1]==target})}
    by_study=collapse({(s,m,g):v for (s,g,m),v in protocols.items()})
    candidates={m for s,m in by_study if m!='uniform'}
    criteria={m:max(v[0]/by_study[s,'uniform'][0] for (s,name),v in by_study.items() if name==m)
              for m in candidates}
    assert min(candidates,key=lambda m:(criteria[m],m))==target and len(candidates)==7
    error['criteria']=max_error(criteria,{r['model']:float(r['worst']) for r in table(source/'criterion.csv')
                                          if r['model']!='uniform'})
    inv,_,Y=inputs()
    held=dict(zip(inv,Y[0],strict=True))
    subset={r['pair_id']:r for r in table(LOCK/'inventory.csv') if r['pair_id'] in inv}
    structs,_=reconstruct(subset,set())
    author={k.strip():canonical(Chem.MolFromSmiles(v)) for k,v in
            (r.values() for r in table(ROOT/'cache/jm0c01505_si_002.csv')) if k.strip() in ('2a','2b')}
    for k in set(inv)-set(structs):
        r=inv[k]
        v=author[r['variant']]
        edits,_=edits_for(v)
        parent,=[p for p in edits if identity(r['source']+p+v,'o')==k]
        structs[k]=parent,v,edits[parent][0]
    prediction,weights=predict(h,inv,centered(inv,inv,structs))
    error['prior']=max_error(prediction,{r['pair_id']:float(r['prior']) for r in table(source/'predictions.csv')})
    allrows=table(source/'all_predictions.csv')
    forecasts={m:{r['pair_id']:float(r[m]) for r in allrows} for m in candidates|{'uniform'}}
    error['shared_prior']=max_error(prediction,forecasts[target])
    forecasts[target]=prediction
    assert len(inv)==54 and len(groups(inv,inv))==24
    unique_tops=Counter()
    menu={}
    for ids in groups(inv,inv):
        r=inv[ids[0]]
        a='recovered' if r['source']=='2021_Golosov' else 'external'
        top=max(prediction[k] for k in ids)
        if sum(prediction[k]>=top-1e-7 for k in ids)==1:
            unique_tops[a]+=1
        for m,p in forecasts.items():
            menu[a,m,r['cluster'],r['source'],r['backbone'],r['group_id']]=loss(ids,p,held)
    teams=collapse(collapse(collapse(menu)))
    for name,expected,n in [('menus',menu,6),('teams',teams,3),('estimates',collapse(teams),2)]:
        cols=['arm','model','cluster','source','backbone','group_id'][:n]
        tab=table(source/(name+'.csv'))
        assert len(tab)==len(expected)
        error[name]=max_error(expected,{tuple(r[k] for k in cols):(float(r['regret']),float(r['hit']))
                                        for r in tab})
    by_menu=defaultdict(list)
    for (arm,model,cluster,src,backbone,group),metrics in menu.items():
        if arm=='external':
            by_menu[model].append(metrics)
    by_team={t:teams['external','uniform',t][0]-v[0]
             for (arm,m,t),v in teams.items() if m==target and arm=='external'}
    assert len(by_team)==8 and all(len(v)==23 for v in by_menu.values())
    delta=[np.mean([v for t,v in by_team.items() if t!=omit]) for omit in by_team]
    sensitivity={'regret_equal_menu':dict(sorted((m,float(v[0])) for m,v in average(by_menu).items())),
                 'wins_ties_losses_vs_uniform':[sum(int(v>1e-7) for v in by_team.values()),
                                                sum(int(abs(v)<=1e-7) for v in by_team.values()),
                                                sum(int(v< -1e-7) for v in by_team.values())],
                 'uniform_minus_selected_omit_one_team_range':[float(min(delta)),float(max(delta))]}
    return {'primal_fit':'kernel_counts','penalty_on_raw_counts':1.5,'external_sensitivity':sensitivity,
            'weights_distance_1_2_3':weights.tolist(),'max_absolute_discrepancies':error,
            'unique_tops':dict(unique_tops),'protocols_rebuilt':len(dev),'options_rebuilt':len(inv),
            'menu_scores_rebuilt':len(menu),'team_scores_rebuilt':len(teams)}


if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--source',required=True,type=Path)
    parser.add_argument('--out',required=True,type=Path)
    a=parser.parse_args()
    if not __debug__:raise RuntimeError('enable assertions')
    with rdBase.BlockLogs(),threadpool_limits(1):
        result=json.dumps(run(a.source),indent=2)
    a.out.parent.mkdir(exist_ok=True,parents=True)
    a.out.write_text(result+'\n')
    print(result)
