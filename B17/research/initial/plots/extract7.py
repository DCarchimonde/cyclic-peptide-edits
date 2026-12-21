"""From a checkout with the S25–31 extension. Pass B_PAMPA as the argument."""
from pathlib import Path
import csv,sys,collections
r=(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[2]/'upstream/B_PAMPA')/'synthesis/general'
d=Path(__file__).resolve().parent.parent/'data/f7';d.mkdir(exist_ok=True,parents=True)
def read(t):
    with (r/t).open(newline='') as fp:return list(csv.DictReader(fp))
data=[]
for row in read('bio/out/bygroup.csv'):
    if row['task'].endswith('_scaffold'):
        for k in ['two','whole']:
            data.append([row['task'].split('_')[0],'flex',k,0,row['group'],row['block'],row['mix0'],row[k]])
cases=collections.defaultdict(dict)
for source in ['panel/out/cases.csv','panel/post/matched.csv','independent/out/cases.csv']:
    for row in read(source):
        key=row.get('src','pkis'),int(row['k']),row.get('target',row.get('assay'))
        cases[key][row.get('arm','static741')]=row['regret']
        if 'block' in row:cases[key]['block']=row['block']
for (src,k,i),z in cases.items():
    for a,b in [('gauss','static741'),('guard','greedy'),('gauss','greedy')]:
        data.append([src,a,b,k,i,z['block'],z[a],z[b]])
with (d/'paired.csv').open('w',newline='') as f:
    w=csv.writer(f,lineterminator='\n');w.writerow(['src','A','B','k','i','block','regret_A','regret_B']);w.writerows(data)
