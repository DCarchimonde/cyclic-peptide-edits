"""Compare integer fixed-list brackets with the original continuous-support sweep."""
import json,sys,csv
from pathlib import Path
home=Path(__file__).resolve().parent
root=home.parent/'Validation'
sys.path.insert(0,str(root/'src'))
import exposure
out=[]
for r in csv.DictReader((home/'replay/thresholds.csv').open()):
 key=r['id']
 d=json.loads((root/'frozen'/(key+'.json')).read_text())
 a,x,_,_=exposure.makevalues(json.loads((root/'inputs'/(key+'.json')).read_text()))
 idx=tuple(acts.index(tuple(s)) for acts,s in zip(a,d['policies']['robust'][0]['sets']))
 fn=lambda eps:exposure.underbox(a,x,[(1.,idx)],eps)[0]
 left,right=map(float,[r['fixed_eps_lo'],r['fixed_eps_hi']])
 val=[fn(left),fn(right)]
 assert val[0]>0>val[1]
 vals=[fn(e) for e in (0,.01,.02,.05)]
 out.append(dict(id=key,**dict(zip(['gain_lo','gain_hi','gain_0','gain_1pct','gain_2pct','gain_5pct'],val+vals))))
 print(key,*vals)
with (home/'replay/crosscheck.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
