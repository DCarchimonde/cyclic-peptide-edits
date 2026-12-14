"""Audit direct-measurement spend in the eight archived external teams.

Python 3.10+, standard library. Use --root . from B_PAMPA or omit it for
the supplied, outcome-free except for team summaries, input extracts.
This retrospective audit neither chooses candidates nor changes predictions.
"""
from argparse import ArgumentParser
import csv
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from statistics import fmean

HERE=Path(__file__).resolve().parent
FILES={'budget':'results/value/budget/cells.csv',
       'protected':'results/value/protected/cells.csv',
       'inventory':'results/multicentre/lock/inventory.csv'}
GRID=tuple(range(2,17,2))
RULES=('direct','safe','complete','exposure')
GOALS=(.01,.02,.03)
COUNT=8
FEE=800
TOL=1e-10

def load(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def write(path, rows):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def subset(rows,columns):
    return [{k:r[k] for k in columns.split()} for r in rows]

def extract(root, dest):
    src={n:root/p for n,p in FILES.items()}
    meta=[dict(path=FILES[n],normalized_sha256=sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest())
          for n,p in src.items()]
    def keep(r):
        return r['arm']=='external' and r['prior']=='NH' and r['price']=='1'
    direct=[r for r in load(src['budget']) if keep(r) and r['policy']=='direct']
    assert all(float(r['reference_pairs'])==0 and r['direct_reads']==r['spend'] for r in direct)
    teams={r['team'] for r in direct}
    rules=[r for r in load(src['protected']) if keep(r) and float(r['radius'])==0 and r['policy'] in RULES[1:]]
    assert all(r['spend']==r['read_count'] for r in rules)
    inv=[r for r in load(src['inventory']) if r['cluster'] in teams and r['role']=='eligible']
    assert len(direct)==64 and len(rules)==192 and len(inv)==52
    for r in direct:
        assert int(r['full_size'])==len({(x['source'],x['variant']) for x in inv if x['cluster']==r['team']})
    write(dest/'sources.csv',meta)
    write(dest/'cells.csv',subset(direct+rules,'team budget policy regret spend bought'))
    write(dest/'inventory.csv',subset(inv,'cluster source variant pair_id name'))

def run(src,out):
    inv=load(src/'inventory.csv')
    ids={r['pair_id']:(r['cluster'],r['source'],r['variant']) for r in inv}
    names={ids[r['pair_id']]:r['name'] for r in inv}
    teams=sorted({k[0] for k in names})
    assert len(ids)==52 and len(names)==46 and len(teams)==COUNT
    # The acquisition code uses the first slot per product. Verify IDs are
    # unique within every team and draw against source-specific product keys.
    draws={}; losses={}
    for row in load(src/'cells.csv'):
        key=(row['policy'],int(row['budget']),row['team'])
        assert key not in draws
        draws[key]={ids[k] for k in row['bought'].split()}
        assert all(k[0]==key[2] for k in draws[key])
        assert len(draws[key])==len(row['bought'].split())==int(row['spend'])<=key[1]
        losses[key]=float(row['regret'])
    assert len(draws)==len(GRID)*len(RULES)*COUNT
    profiles=[]; omit=[]; selections={}; purchase={}
    for rule in RULES:
        for cap in GRID:
            ls=[losses[rule,cap,t] for t in teams]
            packs=[draws[rule,cap,t] for t in teams]
            bought=set.union(*packs)
            purchase[rule,cap]=bought
            assert len(bought)==sum(map(len,packs))
            loo=[fmean(ls[:i]+ls[i+1:]) for i in range(COUNT)]
            for i,t in enumerate(teams):
                omit.append(dict(policy=rule,cap=cap,omitted_team=t,mean_regret_7=round(loo[i],12),
                                 meets_002=int(loo[i]<=.02+TOL),dropped_reads=len(packs[i])))
            profiles.append(dict(policy=rule,cap=cap,items=len(bought),mean_items=len(bought)/COUNT,
                   listed_CNY=len(bought)*FEE,mean_listed_CNY=len(bought)*FEE/COUNT,
                   mean_regret=round(fmean(ls),12),min_delete_one=round(min(loo),12),
                   max_delete_one=round(max(loo),12),delete_one_passes_002=sum(v<=.02+TOL for v in loo)))
    write(out/'profiles.csv',profiles)
    write(out/'fixed_policy_deletions.csv',omit)
    chosen=[]; contrasts=[]
    for goal in GOALS:
        for test,col in [('mean','mean_regret'),('all_deletions','max_delete_one')]:
            for rule in RULES:
                options=[p for p in profiles if p['policy']==rule and p[col]<=goal+TOL]
                sel=min(options,key=lambda p:(p['items'],p['cap']))
                chosen.append(dict(goal=goal,criterion=test,**sel))
                selections[goal,test,rule]=purchase[rule,sel['cap']]
            for left,right in combinations(RULES,2):
                a,b=(selections[goal,test,n] for n in (left,right))
                aa=len(a-b); bb=len(b-a)
                # Fixed plans. Under independent common costs in [l,u],
                # min(C_right-C_left) = bb*l-aa*u, max = bb*u-aa*l.
                contrasts.append(dict(goal=goal,criterion=test,left=left,right=right,
                   shared=len(a&b),only_left=aa,only_right=bb,
                   sign_for_all_positive_costs=('equal' if not aa+bb else 'left_cheaper' if aa==0
                       else 'right_cheaper' if bb==0 else 'depends'),
                   ratio_boundary_max_over_min=(max(aa,bb)/min(aa,bb) if aa*bb else ''),
                   listed_right_minus_left_CNY=(bb-aa)*FEE))
    write(out/'chosen_caps.csv',chosen)
    write(out/'cost_bounds.csv',contrasts)
    assert purchase['direct',6]==purchase['safe',6]
    assert all(losses['direct',6,t]==losses['safe',6,t] for t in teams)
    A,B,C=[selections[.02,'mean',n] for n in RULES[:3]]
    assert len(A)==26 and len(B)==len(C)==31 and A<B and len(A-C)==2 and len(C-A)==7
    assert [len(selections[.02,'all_deletions',r]) for r in RULES]==[31,31,31,33]
    assert next(p for p in profiles if p['policy']=='direct' and p['cap']==4)['delete_one_passes_002']==1
    template=[]
    for item in sorted(names):
        t,s,v=item
        flags={test+'_'+r:int(item in selections[.02,test,r]) for test in ('mean','all_deletions') for r in RULES}
        template.append(dict(team=t,source=s,variant=v,product_name=names[item],**flags,
                evidence_type='',document_key='',synthesis_CNY='',assay_CNY='',repeat_CNY='',
                failure_CNY='',other_CNY=''))
    write(out/'ledger_template.csv',template)
    print('PASS | 8 teams, 52 slots, 46 source products, 256 policy cells, 24 threshold choices, 36 cost contrasts')

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,help='B_PAMPA repository directory, if re-extracting')
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    if not __debug__: raise SystemExit('Run without -O to keep audit assertions enabled')
    if a.out.exists() and any(a.out.iterdir()): raise SystemExit('Choose a fresh output directory')
    if a.root is not None:
        src=a.out/'inputs'; extract(a.root,src)
    else:
        src=HERE/'inputs'
    run(src,a.out/'results')
if __name__=='__main__': main()
