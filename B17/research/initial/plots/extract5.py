"""Optional extract for Fig. 5. Pass a path to B_PAMPA/synthesis/general.
No external archives are needed by fig5.py after this step.
"""
import csv
from pathlib import Path
import argparse
p=argparse.ArgumentParser()
p.add_argument("general",type=Path)
root=p.parse_args().general
out=Path(__file__).resolve().parent.parent/'data'/'f5'
out.mkdir(exist_ok=True,parents=True)
def read(file):
    with (root/file).open(newline='',encoding="utf-8") as f:
        return list(csv.DictReader(f))
def write(file,rows):
    with (out/file).open('w',encoding='utf-8',newline='') as f:
        a=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        a.writeheader();a.writerows(rows)
c={(r['src'],int(r['target']),r['arm']):r for r in read('panel/out/cases.csv') if r['k']=='8' and r['arm'] in ['greedy','guard']}
b={(r['src'],int(r['target'])):r for r in read('bounds/out/departures.csv') if r['arm']=='guard'}
rows=[]
for s,t in sorted(b):
    a,g=c[s,t,'greedy'],c[s,t,'guard']
    static=a['path'].split('.');updated=g['path'].split('.')
    assert len(set(static))==len(set(updated))==8 and static[0]==updated[0]
    mask=''.join('s' if q in static else 'x' for q in updated)
    r=b[s,t]
    rows.append(dict(src=s,target=t,mask=mask,fixed=a['regret'],guarded=g['regret'],
                historical=r['nominal'],support=r['supported'],unseen=r['sharp'],radius=r['break_even']))
write('profiles.csv',rows)
keys=['src','k','diff','lo','hi','gain','harm','tie','sets_changed']
write('budget.csv',[{k:r[k] for k in keys} for r in read('panel/out/comparisons.csv')
                    if r['arm']=='guard' and r['base']=='greedy'])
