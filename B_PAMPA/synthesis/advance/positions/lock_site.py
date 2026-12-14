"""Freeze the independent-property positional comparison before scoring."""
from pathlib import Path
import sys
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'calibration'))
from fit import *
from scipy.sparse import csr_matrix
from sklearn.linear_model import Ridge
from sklearn.ensemble import ExtraTreesRegressor
url='https://dataverse.harvard.edu/api/access/datafile/3407241?format=original'
sha='7c47e021d03a5720f53cfddb7aef90c8911ea276a36306c839798733d8630332'
def aq(cache,tc):
    f=cache/'aq_orig.csv'
    if not f.exists():f.write_bytes(urllib.request.urlopen(url,timeout=180).read())
    assert P.checksum(f)==sha
    skip={Chem.MolToSmiles(Chem.MolFromSmiles(m['smiles']),False) for m in P.load('esol',tc) if Chem.MolFromSmiles(m['smiles'])}
    ret=[];removed=0
    with f.open(encoding='utf-8-sig') as handle:
        for r in csv.DictReader(handle):
            if not valid(r['Solubility']):continue
            s=r['SMILES'];m=Chem.MolFromSmiles(s)
            if m and Chem.MolToSmiles(m,False) in skip:removed+=1;continue
            ret.append((s,float(r['Solubility']),None))
    return ret,removed
def features(x):
    fp=gen.GetMorganGenerator(radius=3,fpSize=4096)
    ind=[];cols=[];w=[]
    for j,m in enumerate(x):
        d=fp.GetCountFingerprint(m).GetNonzeroElements()
        for k,v in d.items():ind.append(j);cols.append(k);w.append(v)
    return csr_matrix((np.array(w,dtype=float),(ind,cols)),shape=(len(x),4096))
def plan2(tr,targets,paired):
    fit=[Chem.MolFromSmiles(k) for k,y in tr]
    y=np.array([y for k,y in tr]);fp=gen.GetMorganGenerator(radius=2,fpSize=2048)
    model=Ridge(alpha=10,solver='lsqr',tol=1e-9,max_iter=2000).fit(features(fit),y)
    assert model.n_iter_[0]<2000
    et=ExtraTreesRegressor(n_estimators=128,min_samples_leaf=2,random_state=741,n_jobs=1).fit([P.descriptors(m) for m in fit],y)
    pt=[Chem.MolFromSmiles(k) for g in paired for k,y in g];p=features(pt)
    e=np.array([y for g in paired for k,y in g])-model.predict(p)
    pf=[fp.GetFingerprint(m) for m in pt]
    den=np.array([2*(1-.75*DataStructs.TanimotoSimilarity(s,t)) for s,t in zip(pf[::2],pf[1::2])])
    sig=float(np.sqrt(np.mean((e[::2]-e[1::2])**2/den)))
    plans=[];oldties=ties=0
    for g in targets:
        mols=[Chem.MolFromSmiles(k) for k,i,_ in g]
        eta=et.predict([P.descriptors(m) for m in mols]);oldties+=int(np.ptp(eta)<1e-9)
        mu=model.predict(features(mols));n=len(g)
        tops=sorted(range(n),key=lambda i:-mu[i])
        ties+=int(mu[tops[0]]-mu[tops[1]]<1e-7)
        v=[fp.GetFingerprint(m) for m in mols]
        sim=np.array([DataStructs.BulkTanimotoSimilarity(x,v) for x in v])
        dif=mu[None,:]-mu[:,None]
        sd=sig*np.sqrt(2*(1-.75*sim));z=dif/sd
        emax=mu[:,None]+dif*ndtr(z)+sd*np.exp(-z*z/2)/np.sqrt(2*np.pi)
        np.fill_diagonal(emax,-np.inf)
        leader=tops[0]
        a,b=max(combinations(range(n),2),key=lambda v:emax[v])
        away=[[j for j in range(n) if j!=i and sim[i,j]<=min(sim[i,k] for k in range(n) if k!=i)+1e-12] for i in range(n)]
        plans.append(dict(idx=[i for _,i,_ in g],prior=tops[:1],top2=tops[:2],chal=[leader,int(emax[leader].argmax())],anypair=[a,b],
          tags=sorted(set(P.digest(P.MurckoScaffold.MurckoScaffoldSmiles(mol=m))[:24] for m in mols if P.MurckoScaffold.MurckoScaffoldSmiles(mol=m))),
          away=away))
    return plans,sig,oldties,ties
def build3(cache,tc,out):
    check(cache);P.RDLogger.DisableLog('rdApp.*');out.mkdir(parents=True,exist_ok=True)
    info=dict(protocol=P.checksum(home/'PROTOCOL.md'),code=P.checksum(home/'lock_site.py'),aq=sha)
    for src in ['aq','site']:
        r,nremoved=aq(cache,tc) if src=='aq' else (sang(cache),0)
        tr,gs,d=split('site',r);pairs=binaries(r)
        assert {i for _,i in tr}.isdisjoint({i for g in pairs for k,i in g})
        assert {i for g in gs for k,i,t in g}.isdisjoint({i for g in pairs for k,i in g})
        training=[(k,r[i][1]) for k,i in tr];cal=[[(k,r[i][1]) for k,i in g] for g in pairs]
        del r
        q,scale,old,new=plan2(training,gs,cal)
        fn=out/(src+'.json');dump(fn,q)
        d.update(removed=nremoved,hash=P.checksum(fn),scale=scale,old_ties=old,new_top_ties=new,pairs=len(cal))
        print(src,d,flush=True);info[src]=d
    P.save(out/'manifest.json',info)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    for k in ['out','cache','transfer']:a.add_argument('--'+k,type=Path,required=True)
    q=a.parse_args();build3(q.cache,q.transfer,q.out)
