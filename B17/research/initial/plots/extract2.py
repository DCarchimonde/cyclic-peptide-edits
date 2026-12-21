"""Collect Figure 2 data and audit the reallocation of readings relative to Top two.

Optional. From the project root use 'python plots/extract2.py /path/to/B_PAMPA/synthesis/general/bio'.
Requires only the Python standard library. Draw the supplied extracts with plots/fig2.py.
"""
from pathlib import Path
import csv, math, json, argparse
from collections import Counter

def rows(p):
    with p.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))
def save(p, rr):
    with p.open('w',encoding='utf-8',newline='') as f:
        z=csv.DictWriter(f,fieldnames=rr[0].keys(),lineterminator='\n')
        z.writeheader()
        for r in rr:
            z.writerow({k:format(x,'.12g') if isinstance(x,float) else x for k,x in r.items()})

def run(src):
    out=Path(__file__).resolve().parents[1]/'data'/'f2'
    out.mkdir(exist_ok=True,parents=True)
    ss=rows(src/'out'/'summary.csv');cs=rows(src/'out'/'contrasts.csv');gr=rows(src/'out'/'bygroup.csv')
    transfers=[];groups=[];contrasts=[];results=[]
    for name in ('bace','caco','ppbr','micro','hep'):
        task=name+'_scaffold'
        frozen=json.loads((src/'frozen'/(task+'.json')).read_text())
        r=[z for z in gr if z['task']==task]
        s=next(z for z in ss if z['task']==task)
        n=len(frozen)
        assert n==len(r)==int(s['n'])
        results.append({k:s[k] for k in ('task','n','products','reads','skipped','partial','prior','masked','mix0','whole','two','share')})
        contrasts.extend(z for z in cs if z['task']==task and z['against'] in ('whole','two'))
        cat=Counter()
        parts={}
        for j,(data,z) in enumerate(zip(frozen,r)):
            assert int(z['group'])==j and int(z['size'])==len(data['idx'])
            x,y=set(data['mix0']),set(data['two'])
            assert y=={0,1} and (not x or 0 in x)
            key='skip' if not x else 'same' if x==y else 'added' if y<x else 'other'
            delta=float(z['mix0'])-float(z['two'])
            cat[key]+=1;cat['extra']+=max(0,len(x)-2)
            cat['removed']+=len(y-x);cat['included']+=len(x-y)
            assert (key!='same' or abs(delta)<=1e-10) and (key!='skip' or delta>=-1e-10) and (key!='added' or delta<=1e-10)
            parts.setdefault(key,[]).append(delta)
            groups.append(dict(task=task,group=j,label=f'G{j+1}',size=int(z['size']),reads=len(x),ranks='|'.join(str(i+1) for i in sorted(x)),change=key,
                **{a:z[a] for a in ('prior','mix0','whole','two')}))
        assert cat['skip']*2==cat['extra'] and cat['removed']==cat['included']
        entry=dict(task=task,groups=n,skipped=cat['skip'],same_pair=cat['same'],superset=cat['added'],non_nested=cat['other'],
                   extra_reads=cat['extra'],replaced_reads=cat['included']-cat['extra'])
        total=0
        for c in ('skip','added','other'):
            v=parts.get(c,[])
            entry[c+'_wins']=sum(a < -1e-10 for a in v)
            entry[c+'_losses']=sum(a > 1e-10 for a in v)
            entry[c+'_sum']=math.fsum(v)
            entry[c+'_contribution']=math.fsum(v)/n
            total+=math.fsum(v)/n
        entry['delta']=total
        assert abs(total-(float(s['mix0'])-float(s['two'])))<1e-8
        transfers.append(entry)
    for k,v in {'groups':groups,'contrasts':contrasts,'results':results,'transfer':transfers}.items():
        save(out/(k+'.csv'),v)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('bio',type=Path)
    run(p.parse_args().bio)
