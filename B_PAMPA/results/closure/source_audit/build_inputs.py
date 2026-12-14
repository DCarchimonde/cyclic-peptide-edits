"""Reconstruct designs from the B_PAMPA snapshot at 74a1a6e4. Use python -B."""
from pathlib import Path
from hashlib import sha256
import os,sys,argparse
from threadpoolctl import threadpool_limits
from rdkit import rdBase
import pandas as pd
import numpy as np
ap=argparse.ArgumentParser()
ap.add_argument('project',type=Path,help="B_PAMPA source root with the original cached inputs")
ap.add_argument('--out',type=Path,default=Path(__file__).resolve().parent/'inputs')
args=ap.parse_args()
dest=args.out.resolve()
dest.mkdir(exist_ok=True,parents=True)
root=args.project.resolve()
os.chdir(root)
sys.path.insert(0,str(root/'scripts'))
import reviewed_external as B
from reviewed_external import S,L,I
from paired_uncertainty import Replay
def main():
 f=S.check()
 f=f[~f.source.isin(B.EXCLUDE)].reset_index(drop=True)
 L.checked_options(f)
 G,A,N=L.matrices(f)
 replay=Replay(f,G)
 slots=f[['source','variant','name','parent','parent_name','group_id','pair_id','cluster','backbone','flat']].copy()
 slots.insert(0,'slot',f.index)
 slots['product']=replay.keys
 assert f.groupby('group_id').cluster.nunique().max()==1
 np.savetxt(dest/'gram.csv',G,delimiter=',',fmt='%.17g')
 plans=[]
 for version,excluded in [('archive',[]),('drop_mixed',['14c','14d','18c','18d']),('drop_Ly',['14c','14d','18c','18d','19c','19d'])]:
  use=f[~((f.source=='2024_Ly')&f.name.isin(excluded))]
  print(version,len(use),use.group_id.nunique(),use.backbone.nunique(),flush=True)
  for team,q in use.groupby('cluster'):
   ref=use[use.cluster!=team]
   assert not any(L.separation(ref,q).values())
   base,alpha,pairs=L.choices(G,A,N,ref,L.menus(q),f,plus=True)
   assert len(set(f.loc[pairs[:,0],'backbone']))>=8
   for policy,order in I.policies(G,A,N,ref,q,8).items():
    np.testing.assert_array_equal(order,base[policy])
    if version=='archive':np.testing.assert_array_equal(order,replay.orders[policy,team])
   extra,fixed,_=B.oracle(G,A,N,L.menus(q),pairs,alpha,f.backbone.values[pairs[:,0]],base)
   for policy,order in {**base,**extra, 'D_fixed':fixed}.items():
    for k in range(1,9):
     chosen=order[k-1] if policy=='D_fixed' else order[:k]
     assert len(chosen)==k and len(set(f.loc[chosen[:,0],'backbone']))==k
     for step,(i,j) in enumerate(chosen,1):
      assert i in ref.index and j in ref.index and i!=j and f.group_id[i]==f.group_id[j]
      plans.append([version,team,policy,k,step,i,j])
  slots[version]=slots.index.isin(use.index).astype(int)
 plans=pd.DataFrame(plans,columns='version team policy budget step left right'.split())
 plans.to_csv(dest/'plans.csv',index=False,lineterminator='\n')
 # Original outcomes only enter after the designs are recovered.
 y=S.observed(f)
 replay.accuracy(replay.collapse(y))
 slots['log10']=y
 slots.to_csv(dest/'slots.csv',index=False,lineterminator='\n')
 (dest/'all_predictions.csv').write_bytes(Path('results/value/prior/all_predictions.csv').read_bytes())
 files=['results/value/prior/all_predictions.csv','results/source_match/lexact_records.csv','scripts/multicentre_influence.py','scripts/multicentre_lock.py','scripts/multicentre_score.py','scripts/paired_uncertainty.py','scripts/reviewed_external.py','scripts/panel_allocation.py','scripts/exact_prefix.py','data/raw/ly2024_smiles.csv','results/multicentre/reviewed/estimates.csv','results/multicentre/lock/lock.json','configs/wang2015_pampa.csv','audits/external/leeroux/record_check.tsv','cache/PMC11348715.1.xml','cache/b60/PAMPA.csv']
 (dest/'upstream.sha256').write_text(''.join(sha256(Path(path).read_bytes()).hexdigest()+'  '+path+'\n' for path in files))
 check=pd.read_csv('results/multicentre/reviewed/estimates.csv')
 check=check.query("arm=='external' and population=='primary' and policy!='random'")
 check[['policy','regret','hit']].to_csv(dest/'archive_reference.csv',index=False,lineterminator='\n')
if __name__=='__main__':
 with rdBase.BlockLogs(),threadpool_limits(limits=1):
  main()
