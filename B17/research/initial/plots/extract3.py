"""Extract the two arm comparison from the original 3,528 group record.

Run python plots/extract3.py <path-to-B_PAMPA> before fig3.py only if refreshing
the bundled data. No network connection or raw assay matrix is needed.
"""
import sys,csv,hashlib
from pathlib import Path
from shutil import copyfile
d=Path(__file__).resolve().parents[1]/'data'/'f3'
d.mkdir(parents=True,exist_ok=True)
source=Path(sys.argv[1])/'synthesis'
names=['advance/forest/out/bygroup.csv','general/change/summary.csv','general/priority/checks.json']
for n in names:print(n,hashlib.sha256((source/n).read_bytes()).hexdigest())
arms={}
with (source/names[0]).open(encoding='utf-8') as f:
    for row in csv.DictReader(f):
        a=row['arm']
        if a not in ('flex','forest'):continue
        idx=row['task'],int(row['group'])
        record=arms.setdefault(idx,{})
        assert a not in record
        record[a]=[row[k] for k in ('reads','loss','bound')]
assert len(arms)==3528
with (d/'groups.csv').open('w',encoding='utf-8',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['task','group','int_reads','int_loss','int_bound','for_reads','for_loss','for_bound'])
    for (t,i),r in sorted(arms.items()):w.writerow([t,i]+r['flex']+r['forest'])
copyfile(source/names[1],d/'summary.csv')
copyfile(source/names[2],d/'checks.json')
