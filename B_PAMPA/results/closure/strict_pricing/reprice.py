"""Reprice the fixed threshold-0.02 sets on a documented product ledger.

No network access. A uniform billing rule across alternatives is required.
Every selected row must be supplied. Blank amount cells are never free.
"""
import argparse,csv
from decimal import Decimal,InvalidOperation
from pathlib import Path
HERE=Path(__file__).resolve().parent
COUNT=8
RULES=('direct','safe','complete','exposure')

def load(path):
    with path.open('r',encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def write(path,rows):
    path.parent.mkdir(exist_ok=True,parents=True)
    with path.open('x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

FIELDS='synthesis_CNY assay_CNY repeat_CNY failure_CNY other_CNY'.split()

def read_cost(value,key):
    try:
        amount=Decimal(value)
    except InvalidOperation:
        raise ValueError(f'{key}: missing or invalid amount') from None
    if not amount.is_finite() or amount<0 or amount!=amount.quantize(Decimal('.01')):
        raise ValueError(f'{key}: expected a nonnegative CNY amount with at most two decimal places')
    return amount

def price(path,kind,criterion,template):
    def index(rows):
        data={(r['team'],r['source'],r['variant']):r for r in rows}
        if len(data)!=len(rows): raise ValueError('duplicate source-product key')
        return data
    keys=index(load(template))
    src=index(load(path))
    if set(src)!=set(keys): raise ValueError('do not change or omit source-product keys')
    results=[]
    for rule in RULES:
        selected=[k for k,r in keys.items() if r['eligible_42']=='1' and r[criterion+'_'+rule]=='1']
        sums={f:Decimal(0) for f in FIELDS}
        for k in selected:
            r=src[k]
            if r['evidence_type']!=kind or not r['document_key'].strip():
                raise ValueError(f'{k}: missing document key or evidence type differs from requested kind')
            for f in FIELDS:
                sums[f]+=read_cost(r[f],(k,f))
        total=sum(sums.values())
        results.append(dict(scenario='matched_Ly_time_fixed_sets_repriced',evidence_type=kind,criterion=criterion,
            policy=rule,items=len(selected),**sums,total_CNY=total,mean_CNY=total/COUNT))
    return results

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ledger',required=True,type=Path)
    p.add_argument('--kind',required=True,choices=['quote','invoice','schedule'])
    p.add_argument('--criterion',choices=['mean','all_deletions'],default='mean')
    p.add_argument('--out',required=True,type=Path)
    a=p.parse_args()
    if a.out.exists():p.error('Use a new output file')
    try:
        rows=price(a.ledger,a.kind,a.criterion,HERE/'results'/'ledger_template.csv')
    except (ValueError,KeyError,InvalidOperation) as e:
        p.error(str(e))
    write(a.out,rows)
    print('PASS | conditional replay totals only. Product documents require independent verification.')
