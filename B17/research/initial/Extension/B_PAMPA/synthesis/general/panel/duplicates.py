"""Sensitivity to archived duplicate identifiers. No biological replication assumed."""
import argparse
from collections import defaultdict
from pathlib import Path
import csv
from run import fit, score, matrix, inventory, BASE, checksum, write, np, json


def repeat(cache, output):
    assert not output.exists()
    for name,sha in json.loads((BASE/'inputs.json').read_text()).items():
        assert checksum(cache/name)==sha
    for src,field in [('davis','proteins'),('kiba','ligands_can')]:
        panel=inventory(cache,src)
        old=list(json.loads((cache/src/(field+'.txt')).read_bytes()).values())
        groups=defaultdict(list)
        for i,q in enumerate(old):groups[q].append(i)
        z=matrix(cache/src/'Y').reshape(panel['shape'][::-1]).T
        if src=='kiba':z=z.T
        overlap=[]
        for ids in groups.values():
            for i in ids[1:]:
                a,b=z[ids[0]],z[i];ok=np.isfinite(a)&np.isfinite(b)
                overlap.append((ok.sum(),(a[ok]!=b[ok]).sum()))
        print(src,'additional records, records with differences, shared entries, differing entries',
              len(overlap),sum(d>0 for n,d in overlap),sum(n for n,d in overlap),sum(d for n,d in overlap))
        if src=='davis':
            davis=panel
            dup={ids[0]:ids[1:] for ids in groups.values() if len(ids)>1}
            y=9-np.log10(z[:,panel['cols']])
    with (BASE/'out/cases.csv').open() as inp:
        saved={(int(r['target']),r['arm']):r for r in csv.DictReader(inp) if r['src']=='davis' and r['k']=='8'}
    data=defaultdict(list)
    for i,j in enumerate(davis['targets']):
        if j not in dup:continue
        selected=davis['fold']!=davis['fold'][i]
        g=y[davis['targets'][selected]]
        f=fit(g,davis['sim'][i,selected])
        orig=score(y[j],g,f,8)
        arms=['greedy','guard','tree','gauss','smooth','forest','mean','global_mean']
        for arm in arms:
            assert orig[arm][2]==saved[i,arm]['path']
        values={key:[] for key in ['first','fixed_choice','replay']}
        for other in dup[j]:
            again=score(y[other],g,f,8)
            first={arm:orig[arm][0] for arm in arms}
            # Select the first measured maximum, then expose the separate scoring row.
            chosen={arm:max(map(int,orig[arm][2].split('.')),key=lambda a:y[j,a]) for arm in arms}
            fixed={arm:max(y[other])-y[other,chosen[arm]] for arm in arms}
            replay={arm:again[arm][0] for arm in arms}
            for key,vals in zip(values,[first,fixed,replay]):values[key].append(vals)
        for key,records in values.items():
            data[key].append({arm:float(np.mean([rec[arm] for rec in records])) for arm in arms})
    report=[]
    for key,group in data.items():
        for arm in arms:
            v=np.array([r[arm] for r in group]);b=np.array([r['greedy'] for r in group]);d=v-b
            report.append(dict(src='davis',k=8,mode=key,arm=arm,unique=len(group),additional=sum(map(len,dup.values())),
                        loss=float(v.mean()),greedy=float(b.mean()),difference=float(d.mean()),
                        wins=sum(d< -1e-8),ties=sum(abs(d)<=1e-8),losses=sum(d>1e-8)))
            if arm=='guard':print(report[-1])
    write(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('cache','out'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();repeat(a.cache,a.out)
