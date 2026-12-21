"""Optional rebuild of numeric group rows from the reported scores and schedules."""
from pathlib import Path
import csv,json,math
from hashlib import sha256
base=Path(__file__).resolve().parents[1]
raw=base/'raw/test.csv'
assert sha256(raw.read_bytes()).hexdigest()=='e21c0ef19795317216287e924e00ca3ef9388b7032a7fa4c7f27e2580372c85e'
with raw.open(encoding='utf-8-sig',newline='') as f: rows=list(csv.DictReader(f))
fit=json.loads((base/'frozen/Papp.json').read_text())
assert fit['sign']==1 and fit['column']=='Caco-2 Permeability Papp A>B'
arms=['initial','whole','pair','mean','robust','two','fixed','hit']
def run():
 with (base/'figures/x1_groups.csv').open('w',newline='') as fp:
  w=csv.writer(fp,lineterminator='\n')
  w.writerow(['group','n']+[k+'_'+j for k in arms for j in ('cost','regret')])
  for i,g in enumerate(fit['groups']):
   y=[math.asinh(float(rows[idx][fit['column']])) for idx in g]
   line=[i+1,len(g)]
   for k in arms:
    assert len(fit['policies'][k])==1
    selected=fit['policies'][k][0]['sets'][i]
    assert not selected or 0 in selected
    line.extend((len(selected),max(y)-max(y[j] for j in selected or [0])))
   w.writerow(line)
if __name__=='__main__':run()
