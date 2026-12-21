"""Exploratory check of the paper's title for all 21 pairwise acquisition contrasts.
Three roster views are separate. Fixed plans. 10,000 paired document draws for comparability.
Bonferroni tail probabilities for 42 differences (2 endpoints x 21 pairs per roster).
"""
from pathlib import Path
import sys,itertools
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'common'))
from paths import *
from threadpoolctl import threadpool_limits
from evaluate import bootstrap
methods=['GIBBON','VTL','qPO','best','qKG','qEI','logdet']
rows=[]
with threadpool_limits(limits=1):
 for name,loc,f in [('ExternalPapp',E/'bridge/losses/ExternalPapp.csv',B/'input/ExternalPapp.json'),('PappExtra',N/'losses/PappExtra.csv',N/'input/PappExtra.json'),('PappStrict',E/'strict/losses/PappExtra.csv',E/'strict/input/PappExtra.json')]:
  labs=load(f)['blocks'];W=bootstrap(labs)
  src=read(loc)
  vals={k:np.array([float(r['regret']) for r in src if r['policy']==k]) for k in methods}
  for A,Bm in itertools.combinations(methods,2):
   u,v=vals[A],vals[Bm];assert len(u)==len(v)==len(labs)
   out=dict(panel=name,A=A,B=Bm)
   for metric,x in [('dR',u-v),('dH',(u==0).astype(float)-(v==0).astype(float))]:
    lo,hi,alo,ahi=np.quantile(W@x,[.025,.975,.025/42,1-.025/42])
    for suffix,val in zip(['','_low','_high','_adj_low','_adj_high'],[x.mean(),lo,hi,alo,ahi]):out[metric+suffix]=val
   rows.append(out)
   if A=='GIBBON' and Bm=='VTL':print(name,[round(i,6) for i in list(out.values())[3:]])
write(E/'m17/tradeoffs.csv',rows)
