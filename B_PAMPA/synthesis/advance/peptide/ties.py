"""Post-score, enumerate tied count plans after averaging over all identifier orders."""
from score import *
from scipy.integrate import quad
from rdkit.Chem import rdFingerprintGenerator

def run(pdf,out):
    obtain(pdf)
    groups=json.loads((BASE/'lock.json').read_text())['groups']
    report=readout(pdf,{k for g in groups for k in g['names']})
    n=[len(g['names']) for g in groups]
    sparse={}
    for r in range(1,7):
        fp=rdFingerprintGenerator.GetMorganGenerator(radius=r,includeChirality=True)
        sparse[r]=[len({tuple(sorted(fp.GetSparseCountFingerprint(Chem.MolFromSmiles(s)).GetNonzeroElements().items()))
                        for s in g['smiles']}) for g in groups]
    assert sparse[2]==[1]*6 and sparse[4]==n
    # At radius 2 all candidate means and off-diagonal covariances tie.
    # Integrate expected maximum of the remaining independent residuals.
    v={0:0.}
    for m in range(2,6):
        v[m]=.2*quad(lambda x:1.-ndtr(x)**m-ndtr(-x)**m,0.,12.,epsabs=1e-13,epsrel=1e-13)[0]
    assert abs(v[2]-.2/np.sqrt(np.pi))<1.e-12
    scores=[]
    for g,k in zip(groups,n):
        x=np.array([report[k][0] for k in g['names']])
        result={0:0}
        for m in range(2,k+1):
            # Uniform leader, then a uniform subset containing the leader.
            diff=[]
            for S in itertools.combinations(range(k),m):
                y=x[list(S)];ok=y[np.isfinite(y)]
                diff.append(float(np.sum(ok.max()-ok))/m if len(ok) else 0.)
            result[m]=float(np.mean(diff))
        scores.append(result)
    counts=[s for s in itertools.product(*[list(d) for d in scores]) if sum(s)==12]
    recipes={'forest':lambda s:12-sum(c>0 for c in s),
             'gain':lambda s:sum(v[c] for c in s),
             'whole':lambda s:0 if all(c in (0,k) for c,k in zip(s,n)) else -1,
             'pair':lambda s:0 if max(s)==2 else -1}
    results={}
    for name,obj in recipes.items():
        top=max(map(obj,counts));winners=[s for s in counts if abs(obj(s)-top)<1.e-10]
        g=[np.mean([r[c] for r,c in zip(scores,s)]) for s in winners]
        results[name]=dict(count=len(g),low=float(min(g)),mean=float(np.mean(g)),high=float(max(g)),
                           profiles=sorted(set(tuple(sorted(s)) for s in winners)))
    obj=dict(feasible_counts=len(counts),sparse=sparse,gain=v,summary=results)
    out.write_text(json.dumps(obj,sort_keys=True,indent=2)+'\n')
    print(results)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--pdf',type=Path,required=True);a.add_argument('--out',type=Path,required=True)
    arg=a.parse_args();run(arg.pdf,arg.out)
