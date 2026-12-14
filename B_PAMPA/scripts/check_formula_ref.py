"""Replay all frozen orders from the separate raw reference reader and bit sets."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
import json
from pathlib import Path
import numpy as np
from rdkit import Chem,rdBase
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator
from threadpoolctl import threadpool_limits
from replicate_multicentre import reconstruct, table, LOCK


def check(meta,labels,out):
    eligible=[r for r in table(LOCK/'inventory.csv') if r['role']=='eligible' and r['source']!='2018_Kaneda']
    count=Counter(r['group_id'] for r in eligible)
    ref={r['pair_id']:r for r in eligible if count[r['group_id']]==2}
    structures,archive=reconstruct(ref,set())
    query={r['pair_id']:r for r in table(meta)}
    assert len(ref)==38 and not set(ref)&set(query)
    ids=list(ref)+list(query)
    ix={v:i for i,v in enumerate(ids)}
    mol=[Chem.MolFromSmiles(structures[k][1] if k in ref else query[k]['variant_smiles']) for k in ids]
    pairs=defaultdict(list)
    groups=defaultdict(list)
    for k,v in ref.items():pairs[v['group_id']].append(k)
    for k,v in query.items():groups[v['source'],v['group_id']].append(k)
    orders=defaultdict(list)
    for file in ['orders.csv','ivr_orders.csv']:
        for z in table(out/file):
            p=orders[z['source'],int(z['radius']),z['policy']]
            assert len(p)+1==int(z['pairs'])
            v=(z['left'],z['right'])
            assert sorted(v)==sorted(pairs[ref[v[0]]['group_id']])
            assert z['backbone']==ref[v[0]]['backbone']
            assert z['backbone'] not in [ref[i]['backbone'] for i,j in p]
            p.append(v)
    assert len(orders)==48
    for (s,r,name),o in orders.items():
        if name!='ivr':assert o==orders[s,r,'greedy']
    truth={u['pair_id']:float(u['y']) for u in table(labels)}
    assert set(truth)==set(query)
    errors=[]
    for radius in [2,3]:
        gen=GetMorganGenerator(radius=radius,fpSize=2048,includeChirality=True)
        bits=[set(gen.GetFingerprint(g).GetOnBits()) for g in mol]
        k=np.array([[len(a&b)/len(a|b) for b in bits] for a in bits])
        for row in table(out/'menus.csv')+table(out/'ivr_menus.csv'):
            if int(row['radius'])!=radius:continue
            src=row['source']
            p=row['policy']
            n=int(row['pairs'])
            menu=groups[src,row['group_id']]
            panel=list(pairs.values()) if p=='pooled' else orders.get((src,radius,p),[])[:n]
            assert len(panel)==n
            a=[ix[u] for u,v in panel]
            b=[ix[v] for u,v in panel]
            q=[ix[z] for z in menu]
            if n:
                g=k[np.ix_(a,a)]+k[np.ix_(b,b)]-k[np.ix_(a,b)]-k[np.ix_(b,a)]
                l=np.linalg.cholesky(g+np.eye(n)*.25)
                alpha=np.linalg.solve(l.T,np.linalg.solve(l,[archive[u]-archive[v] for u,v in panel]))
                z=(k[np.ix_(q,a)]-k[np.ix_(q,b)])@alpha
            else:z=np.zeros(len(menu))
            chosen=[u for u,s in zip(menu,z,strict=True) if max(z)-s<=1e-7]
            assert sorted(chosen)==row['top_ids'].split()
            top=max(truth[x] for x in menu)
            gap=np.array([top-truth[u] for u in chosen])
            errors.append(max(abs(gap.mean()-float(row['regret'])),abs((gap<=1e-7).mean()-float(row['hit']))))
    assert len(errors)==len(groups)*2*(4*8+2) and max(errors)<1.e-10
    return dict(menus=len(groups),targets=len(query),reference_options=len(ref),
                menu_predictions=len(errors),max_abs_error=float(max(errors)))


if __name__=='__main__':
    p=ArgumentParser()
    for arg in ['metadata','outcomes','out']:p.add_argument('--'+arg,type=Path,required=True)
    a=p.parse_args()
    if not __debug__:raise RuntimeError('enable assertions')
    with rdBase.BlockLogs(),threadpool_limits(1):
        result=check(a.metadata,a.outcomes,a.out)
    (a.out/'reference_check.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)
