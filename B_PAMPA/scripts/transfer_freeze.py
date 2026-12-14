"""B120. Reuse each development panel for entirely new queries without reprioritization."""
from pathlib import Path
from hashlib import sha256
import json
import argparse
import numpy as np
import pandas as pd
from rdkit import rdBase,DataStructs
from threadpoolctl import threadpool_limits
import secondary_seal as seal
import external_files as archive
import design_benchmark as bench
import support_design as base
import reliability_design as method
import source_swap as ss
import pool_size

MAIN='leading_exchange'
METHODS=(*bench.ANCHORS,MAIN)
BOOK=base.ROOT/'reliability_design/leading/schedules.json'
PLAN=dict(stage='B120 after B114e. Lock before reading panel measurements.',
 candidate=MAIN,controls=list(bench.ANCHORS),data='L’Exact et al., DOI '+seal.DOI,
 units='Use negative of the reported minus-log Pe, unrounded if available. Higher is preferred.',
 evaluation='Equal weight per distinct de-N-methylated backbone, then per parent within backbone. For each parent average its loss over the eight prefixes of every one of the 100 frozen orders per policy and donor. Keep donors separate.',
 secondary='Equal weight across the six parents, top-choice hit with fractional tie credit, and uniform random choice. Report every panel and budget.',
 independence='Check all whole and stripped structures with and without stereochemistry against both source collections. Inspect nearest chiral similarities to the two donor studies separately. Audit table IDs against author supplement.',
 scope='External query transfer conditional on old purchases. No measurement in the external study trains an order or predictor. Replay orders in full without choosing the best donor, layout, arm or budget.',
 decision='Descriptive external superiority would require negative changes versus both controls separately in both donors. No population interval from three backbones. No direction of result can trigger a refit.',
 irregular='Stop if structure matching, signs or source transcription cannot be resolved. Keep any censored rows as such and present bounds if a decision depends on them.')
def frozen(t):
    features,a=method.local_alignment(t)
    order=[p[method.interpolated_order(r,pos,score,b,a['leading'])[1]]
           for r,pos,score,p,b in method.gate_basis(t,features)]
    return np.stack(order)

def audit_donor(t,graphs):
    donor=[archive._keys(s) for s in set(t.frame.parent_smiles)|set(t.frame.variant_smiles)]
    query=[archive._keys(s) for s in graphs]
    results=dict(donor=t.name,graphs=len(donor),external=len(graphs))
    for k,name in enumerate(archive.KEYS):
        old={r[k] for r in donor}
        new={r[k] for r in query}
        results[name+'_hits']=len(old&new)
        if old&new:raise ValueError('Overlap with donor')
        if k<2:
            fp=lambda s:seal.chembl.structural_key(s)[1]
            bank=list(map(fp,old))
            results[name+'_maximum']=max(max(DataStructs.BulkTanimotoSimilarity(fp(s),bank)) for s in new)
    return results

def inputs():
    records,refs=seal.replay({})
    summary,details,queries=seal.audit(records,refs)
    table=pd.DataFrame([dict(**r,panel=k) for k,rows in queries for r in rows])
    index=pd.DataFrame(details).set_index('pair_id',verify_integrity=True)
    info=index.loc[table.pair_id].reset_index()
    if not np.array_equal(table.panel,info.panel):raise ValueError('Query order mismatch')
    return table,info,pd.DataFrame(summary)

def run(out):
    out.mkdir(parents=True,exist_ok=False)
    bench.save(out/'protocol.json',dict(**PLAN,npmmp_sha256=seal.SOURCE_SHA,rdkit=rdBase.rdkitVersion,
        schedule_file=bench.digest(BOOK),code={name:bench.digest(Path(__file__).with_name(name)) for name in
        ('transfer_freeze.py','design_benchmark.py','reliability_design.py','geometric_design.py','secondary_seal.py')}))
    tables,info,summary=inputs()
    old=json.loads(BOOK.read_bytes())
    work,ys=bench.tasks()
    preds=[];audits=[];schedules=[]
    for (t,ids),y in zip(work,ys,strict=True):
        plans=bench.check(t,ids,{MAIN:frozen(t)})
        audits.append(audit_donor(t,set(tables.parent_smiles)|set(tables.variant_smiles)))
        data=pd.concat([t.frame[ss.STRUCTURE],tables[ss.STRUCTURE]],ignore_index=True)
        gram=base.design_matrix(data)
        nq=len(tables)
        q=np.arange(len(gram)-nq,len(gram))
        np.testing.assert_allclose(gram[:-nq,:-nq],t.gram,atol=1.e-12,rtol=0)
        for name,order in plans.items():
            digest=sha256(order.astype('<i4').tobytes()).hexdigest()
            if digest!=old[t.name][name]:raise ValueError('Orders changed')
            for j,arr in enumerate(order):
                schedules.append(dict(donor=t.name,policy=name,layout=j,menus=' '.join(map(str,arr))))
            left=t.menus.left.to_numpy()[order]
            delta=y[left]-y[left+1]
            val=pool_size.forecasts(gram,q,left,delta)
            if not np.isfinite(val).all():raise ValueError('Forecast failed')
            for cost in range(1,9):
                l=left[0,:cost]
                slow=base.adjust(gram,np.zeros((len(gram),1)),q,l,l+1,delta[0,:cost])[:,0]
                np.testing.assert_allclose(val[:,0,cost-1],slow,atol=1.e-10,rtol=0)
            for panel,g in info.groupby('panel',sort=False):
                values=val[g.index]
                chosen=abs(values-values.max(axis=0))<=bench.cr.TOL
                prob=chosen/chosen.sum(axis=0)
                for r,key in enumerate(g.pair_id):
                    for i in range(8):
                        preds.append(dict(donor=t.name,policy=name,panel=panel,pair_id=key,
                            cost=2*(i+1),probability=prob[r,:,i].mean()))
    if len(preds)!=672 or len(schedules)!=600:raise ValueError('Grid changed')
    for key,frame in dict(choices=preds,orders=schedules,overlap=audits,menus=summary,options=info).items():
        pd.DataFrame(frame).to_csv(out/(key+'.csv'),index=False,lineterminator='\n')
    bench.save(out/'lock.json',{p.name:bench.digest(p) for p in sorted(out.iterdir())})
    print(pd.DataFrame(audits).to_string(index=False),flush=True)
    print('Frozen probability rows',len(preds),'order records',len(schedules),'lock',bench.digest(out/'lock.json'))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    with threadpool_limits(limits=1),rdBase.BlockLogs():run(args.out)
