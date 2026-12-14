"""Stand-alone planner. Keep the Table S2 response columns out of this script."""
import hashlib, json, sys, argparse, urllib.request, math, itertools
from collections import defaultdict
from pathlib import Path
import fitz
import numpy as np, pandas as pd
from scipy.special import ndtr,ndtri
from scipy.stats import qmc
from threadpoolctl import threadpool_limits
from rdkit import Chem,rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
BASE=Path(__file__).resolve().parent
ROOT=BASE.parents[2]
sys.path.insert(0,str(ROOT/'scripts'))
import formula_decision as fd
SOURCE='https://pmc-oa-opendata.s3.amazonaws.com/PMC13173399.1/CBIC-27-e70329-s001.pdf'
SOURCE_SHA='c73e32b02e1f2baf65b3b373372fec87d1f92464368b6cc76dbca25443220db2'
def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()
def obtain(dest):
    if not dest.exists():
        dest.parent.mkdir(exist_ok=True,parents=True)
        data=urllib.request.urlopen(SOURCE,timeout=240).read()
        assert hashlib.sha256(data).hexdigest()==SOURCE_SHA
        dest.write_bytes(data)
    assert sha(dest)==SOURCE_SHA
def extract(path):
    # Table S2. The last residue is strictly left of x = 455. Experimental columns start further right.
    m={}
    with fitz.open(path) as doc:
        for j,lo,hi in ((41,129,555),(42,33,170)):
            lines=doc[j].get_text('blocks',clip=fitz.Rect(0,lo,455,hi))
            for b in lines:
                t=b[4].split()
                if len(t)!=8 or t[1]!='D-Leu' or t[5]!='D-Leu' or t[7]!='L-Glu(OEt)':continue
                assert t[0] not in m
                m[t[0]]=t[1:]
    assert len(m)==41,len(m)
    comp=defaultdict(list)
    for k,s in m.items():comp[tuple(sorted(s))].append(k)
    return m, sorted(sorted(v) for v in comp.values() if len(v)>=3)
def smiles(seq):
    side={'Leu':'CC(C)C','Phe(3,4-diF)':'Cc2cc(F)c(F)cc2','Ala':'C','Abu':'CC','Cha':'CC2CCCCC2',
          'Phe(4-Cl)':'Cc2ccc(Cl)cc2','Val':'C(C)C','Glu(OEt)':'CCC(=O)OCC','Bip':'Cc2ccc(-c3ccccc3)cc2',
          'hPhe':'CCc2ccccc2','Phe(4-CF3)':'Cc2ccc(C(F)(F)F)cc2'}
    raw=''.join(('N1' if j==0 else 'N')+('[C@H]' if s[0]=='D' else '[C@@H]')+'('+side[s[2:]]+')C(=O)' for j,s in enumerate(seq))+'1'
    m=Chem.MolFromSmiles(raw)
    assert [v for _,v in Chem.FindMolChiralCenters(m,includeUnassigned=True)]==['R','S','S','S','R','S','S']
    assert max(map(len,m.GetRingInfo().AtomRings()))==21
    return Chem.MolToSmiles(m)
def valid(parents):
    for x in parents:
        seen=set()
        while x in parents:
            if x in seen:return False
            seen.add(x)
            x=parents[x]
    return True
def forest(b,S):
    J=[a for a in range(len(b)) if a not in S]
    return min(sum(b[i,j] for i,j in zip(v,J)) for v in itertools.product(range(len(b)),repeat=len(J)) if valid(dict(zip(J,v))))
def options(mu,K,seed,leader):
    n=len(mu)
    C=.75*K+.25*np.eye(n)
    z=ndtri(qmc.Sobol(n,scramble=True,seed=seed).random_base2(12))
    samples=mu+.4*np.r_[z,-z]@np.linalg.cholesky(C).T
    b=np.zeros((n,n))
    for i,j in itertools.permutations(range(n),2):
        sd=.4*np.sqrt(2-2*C[i,j])
        m=mu[j]-mu[i]
        b[i,j]=sd*np.exp(-.5*(m/sd)**2)/(2*np.pi)**.5 + m*ndtr(m/sd)
    actions=[]
    for k in [0,*range(2,n+1)]:
        for sel in itertools.combinations(range(n),k):
            if k and leader not in sel:continue
            S=sel or (leader,)
            gain=(samples[:,S].max(1)-samples[:,leader]).mean()
            lower=max(float(b[leader,i]) for i in S)
            actions.append(dict(order=list(sel),gain=round(float(lower if k<=2 else max(gain,lower)),10),tree=round(float(forest(b,S)),10)))
    return actions
def optimize(sets,rule):
    prev={0:(0,[])}
    for actions in sets:
        nxt={}
        for a in actions:
            cost=len(a['order'])
            if rule=='whole' and cost not in (0,len(actions[-1]['order'])):continue
            if rule=='pair' and cost!=2:continue
            for t,(v,choices) in prev.items():
                if t+cost>12:continue
                score=v+round(1e10*(a['gain'] if rule!='forest' else -a['tree']))
                if t+cost not in nxt or score>nxt[t+cost][0]:
                    nxt[t+cost]=(score,choices+[a['order']])
        prev=nxt
    return prev[12][1]
def make(pdf,out):
    obtain(pdf)
    raw,groups=extract(pdf)
    assert sorted(map(len,groups))==[3]*5+[5]
    data=[dict(pair_id=k,group_id=str(i),variant_smiles=smiles(raw[k])) for i,g in enumerate(groups) for k in g]
    q=pd.DataFrame(data)
    assert q.variant_smiles.nunique()==20
    with threadpool_limits(1):mu,K=fd.train(q)
    sets=[];info=[]
    for i,g in enumerate(groups):
        idx=np.array(q.index[q.group_id==str(i)])
        x=mu[idx]
        leaders=np.flatnonzero(x>=x.max()-1e-7)
        first=int(leaders[0])
        row=dict(names=g,seq=[raw[k] for k in g],smiles=q.variant_smiles.iloc[idx].tolist(),
                 formula=sorted({CalcMolFormula(Chem.MolFromSmiles(j)) for j in q.variant_smiles.iloc[idx]}),
                 mu=np.round(x,11).tolist(),ties=leaders.tolist(),leader=first)
        assert len(row['formula'])==1
        sets.append(options(x,K[np.ix_(idx,idx)],20261214+i,first))
        row['top_two']=[first,max((a for a in range(len(g)) if a!=first),key=lambda a:x[a])]
        info.append(row)
    for mode in ['gain','forest','pair','whole']:
        for panel,g in zip(optimize(sets,mode),info):
            g[mode]=panel
        assert sum(len(g[mode]) for g in info)==12
    result=dict(code=sha(BASE/'plan.py'),protocol=sha(BASE/'PROTOCOL.md'),source=SOURCE_SHA,rdkit=rdBase.rdkitVersion,
                planner=sha(ROOT/'scripts/formula_decision.py'),groups=info,options=sets)
    out.parent.mkdir(exist_ok=True,parents=True)
    out.write_text(json.dumps(result,sort_keys=True,indent=2)+chr(10))
    print(sha(out),flush=True)
    for g in info:print(g['names'],g['mu'],g['ties'],g['gain'],g['forest'],g['whole'])
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--pdf',type=Path,required=True);a.add_argument('--out',type=Path,required=True)
    args=a.parse_args();make(args.pdf,args.out)
