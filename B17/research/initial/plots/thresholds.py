"""Paired regret accounting. Positive difference in CDF means A reaches more targets.
Decimal arithmetic on archived loss rows. For scaffold tasks k=0 denotes pooled 2G, never zero spend.
"""
from decimal import Decimal as D,getcontext
import csv,itertools,collections
from pathlib import Path
getcontext().prec=32
base=Path(__file__).resolve().parents[1]/'data/f7'
def ledger(pairs):
    n=len(pairs)
    # Calendar of loss events. Simultaneous exits and entries at each cut count together.
    event=collections.Counter()
    W=H=D(0)
    for a,b in pairs:
        W+=max(b-a,0);H+=max(a-b,0);event[a]+=1;event[b]-=1
    cut=sorted(set(event)|{D(0)});P=M=D(0);s=0;segments=[]
    for x,y in zip(cut,cut[1:]):
        s+=event[x];P+=max(s,0)*(y-x);M+=max(-s,0)*(y-x);segments.append((x,y,s))
    assert s+event[cut[-1]]==0 and W-H==P-M and W>=P
    # Second implementation using quantile coupling of the two empirical marginals.
    qp=qm=D(0)
    for a,b in zip(sorted(a for a,b in pairs),sorted(b for a,b in pairs)):
        qp+=max(b-a,0);qm+=max(a-b,0)
    assert qp==P and qm==M
    if W<H:W,H,P,M=H,W,M,P
    return [n, 'A' if sum(a-b for a,b in pairs)<0 else ('tie' if W==H else 'B'), W/n,H/n,P/n,M/n,(W-P)/n,W/H if H else 'inf',P/M if M else 'inf',event[0],min([0]+[a[2] for a in segments]),max([0]+[a[2] for a in segments])],segments
def main():
    gr=collections.defaultdict(list)
    with (base/'paired.csv').open() as q:
        for row in csv.DictReader(q):
            a,b=map(D,[row['regret_A'],row['regret_B']]);assert a>=0 and b>=0
            gr[tuple(row[k] for k in ['src','A','B','k'])].append((a,b))
    with (base/'areas.csv').open('w',newline='') as f,(base/'intervals.csv').open('w',newline='') as t:
        w=csv.writer(f,lineterminator='\n');v=csv.writer(t,lineterminator='\n')
        cols=['src','A','B','k'];w.writerow(cols+'n better win loss pos neg cancel personal shared exact_diff min_diff max_diff'.split());v.writerow(cols+['start','stop','difference_count'])
        for key,rows in gr.items():
            u,z=ledger(rows);w.writerow([*key,*[format(x,'.11g') if isinstance(x,D) else x for x in u]])
            for lo,hi,s in z:v.writerow([*key,lo,hi,s])
    print('Passed event and quantile calculations for',len(gr),'comparisons,',sum(map(len,gr.values())),'paired rows')
if __name__=='__main__':main()
