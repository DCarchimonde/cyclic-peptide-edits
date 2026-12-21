"""Critical contamination odds. Inputs are frozen forecast parameters only."""
import sys, csv, json, hashlib, math
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from threadpoolctl import threadpool_limits
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import design
from exposure import makevalues,underbox

D=3
c=design.basis(np.array([float(D)]))
def eps(lam):return lam/(1+lam)

def master(a,V,q):
    G=len(a)
    n=len(c)
    # variables (gamma, normalization t, odds)
    lo=np.r_[0,np.ones(n-1)]
    hi=np.r_[1,3*np.ones(n-1)]
    C=np.vstack((np.c_[np.eye(n),-hi,np.zeros(n)],np.c_[-np.eye(n),lo,np.zeros(n)]))
    p0=design.oracle(a,V,lo)[0]
    pool=[p0] if p0!=(1,)*G else [(2,)*G]
    Q=lambda p: sum(int(q[i][j]) for i,j in enumerate(p))/G
    for step in range(1,151):
        H=np.array([design.costs(V,p) for p in pool])
        u=np.array([Q(p) for p in pool])
        A=np.vstack((np.c_[H,np.zeros(len(pool)),-u],C))
        sol=linprog(np.r_[np.zeros(n+1),1.],A_ub=A,b_ub=np.zeros(len(A)),A_eq=[np.r_[c,0.,0.]],b_eq=[1.],
                    bounds=[(0,None)]*n+[(1/(3*D+1),1/D),(None,None)],method='highs-ds',
                    options={'dual_feasibility_tolerance':1e-10,'primal_feasibility_tolerance':1e-10})
        assert sol.success,sol.message
        lam=float(sol.fun)
        b=np.clip(sol.x[:-2]/sol.x[-2],lo,hi)
        y=np.maximum(0.,-sol.ineqlin.marginals[:len(pool)])
        assert abs(y@u-1)<1e-7
        y/=y.sum()
        mix=[(w.item(),p) for w,p in zip(y,pool) if w>0]
        modified=[v-lam*o[:,None]*c for v,o in zip(V,q)]
        p,res=design.oracle(a,modified,b/(b@c))
        if G*res<=1e-8 or p in pool or step==150:break
        assert Q(p)>0
        pool.append(p)
    return lam,b,mix,res,step

# Validation is independent of floating point LP tolerances. Quantize sampled
# regrets, retain strictly positive status, and charge for both endpoint errors.
from fractions import Fraction as F
S=2**40
N=10**12
def quant(r):
    assert np.isfinite(r).all() and np.min(r)>=0 and np.max(r)<32
    i=np.floor(r*S).astype(np.int64)
    return np.maximum(i,(r>0).astype(np.int64))
def integer_adversary(a,x,mix,k):
    """For odds k/N, minimize on the quantized support and return an attaining f."""
    G=len(a)
    assert len(mix)==1 and mix[0][0]==1.
    plan=mix[0][1]
    m=len(x[0])
    count=sum(1 not in acts[j] for acts,j in zip(a,plan))
    assert count>=1 and all(len(r)==m for r in x)
    z=[np.array([0,D*S],dtype=np.int64)]
    w=[np.array([-k*count*m,k*count*m],dtype=np.int64)]
    assert 2*G*m*N+2*k*count*m<2**63
    for acts,r,j in zip(a,x,plan):
        if j==1:continue
        z.extend([quant(design.residual(r,acts[j])),quant(design.residual(r,acts[1]))])
        w.extend([np.full(m,N,dtype=np.int64),np.full(m,-N,dtype=np.int64)])
    z=np.concatenate(z);w=np.concatenate(w)
    idx=z.argsort();z=z[idx];w=w[idx]
    ix=np.r_[0,np.flatnonzero(np.diff(z)>0)+1]
    cuts=z[ix]
    gap=np.add.reduceat(w,ix).cumsum()
    assert gap[-1]==0 and cuts[0]==0
    h=int(gap[0]<0)
    slopes=np.where(gap<0,3,1)
    area=h*int(gap[0])*S+sum(int(j)*int(d)*int(s) for j,d,s in zip(gap,np.diff(cuts),slopes))
    # Compress adjacent equal-slope intervals. All costs are exact integers.
    keep=np.r_[0,np.flatnonzero(np.diff(slopes)!=0)+1]
    cuts=cuts[keep];slopes=slopes[keep]
    offset=np.r_[0,np.cumsum(slopes[:-1]*np.diff(cuts))]-cuts*slopes
    def penalty(t):
        j=np.searchsorted(cuts,t,side='right')-1
        return h*S*(t>0)+offset[j]+t*slopes[j]
    scaled_margin=F(area-6*G*m*N,G*m*N*S)
    return penalty,scaled_margin,h,cuts,slopes

def repricing(a,x,penalty,k):
    """Exact DP using Python integers, in units N*S. Baseline yields zero."""
    G=len(a);m=len(x[0]);d=int(penalty(D*S))
    assert D*S<=d<=(3*D+1)*S and (1+3*32)*S*m<2**63
    dp={0:0}
    for acts,r in zip(a,x):
        t=penalty(quant(r))
        b=int(np.minimum(t[:,0],t[:,1]).sum())
        best={}
        for act in acts:
            score=int((t[:,act].min(axis=1) if act else t[:,0]).sum())
            val=N*(b-score)-k*int(1 not in act)*m*d
            cost=len(act)
            if cost not in best or best[cost]<val:best[cost]=val
        new={}
        for i,v in dp.items():
            for j,u in best.items():
                if i+j>2*G:continue
                if i+j not in new or new[i+j]<u+v:new[i+j]=u+v
        dp=new
    T=dp[2*G]
    assert T>=0
    return F(k,N)+F(T+6*G*m*N,N*m*d),T,d

def down(x):
    return str(x.numerator*N//x.denominator//N)+'.'+str(x.numerator*N//x.denominator%N).zfill(12)
def up(x):return down(F(-((-x.numerator*N)//x.denominator),N))

def run(f,out):
    doc=json.loads(f.read_text())
    a,x,V,q=makevalues(doc)
    G=len(a)
    lam,b,mix,res,step=master(a,V,q)
    U=lam+G*max(0,res)
    L=0.
    R=U+1e-8
    assert underbox(a,x,mix,0.)[0]>0 and underbox(a,x,mix,eps(R))[0]<0
    while R-L>1e-12:
        mid=(L+R)/2
        if underbox(a,x,mix,eps(mid))[0]>=0:L=mid
        else:R=mid
    g=underbox(a,x,mix,eps(L))
    assert g[0]>=0
    # Pure supporting plan for each of these nine snapshots. LP weights
    # supply the witness. A future mixed solution needs rational reweighting.
    assert len(mix)==1
    p=mix[0][1]
    assert sum(len(acts[j]) for acts,j in zip(a,p))==2*G
    k=math.floor((L-4*G/S)*N)
    assert k>0
    penalty,lower_gain,h,cuts,slopes=integer_adversary(a,x,mix,k)
    assert lower_gain>0
    upper,T,d=repricing(a,x,penalty,k)
    lower=F(k,N)
    assert upper>=lower
    rec=dict(id=f.stem,G=G,iterations=step,support=len(mix),omitted=sum(1 not in acts[j] for acts,j in zip(a,p)),
             odds_lower=down(lower),odds_upper=up(upper),eps_lower=down(eps(lower)),eps_upper=up(eps(upper)),
             LP_odds=lam,LP_residual=res,binned_numeric_upper=U,bisection_left=L,bisection_right=R,
             integer_DP_residual=T,scaled_cost_D=d,margin_after_rounding=float(lower_gain),slope_pieces=len(cuts))
    trace=dict(**rec,forecast_digest=hashlib.sha256(f.read_bytes()).hexdigest(),binned_beta=b.tolist(),
               mix=[dict(weight=w,action_indices=list(t),sets=[list(acts[j]) for acts,j in zip(a,t)]) for w,t in mix],
               k=k,odds_scale=N,regret_scale=S,atom=h,cuts_scaled=cuts.tolist(),slopes=slopes.tolist())
    (out/(f.stem+'.json')).write_text(json.dumps(trace,allow_nan=False,sort_keys=True,indent=1)+'\n')
    print(f.stem,'epsilon',rec['eps_lower'],rec['eps_upper'],'gap',float(eps(upper)-eps(lower)), 'LP',eps(U),flush=True)
    return rec

if __name__=='__main__':
    out=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'certificate'
    out.mkdir(parents=True,exist_ok=True)
    hashes=dict(line.split()[::-1] for line in (ROOT/'BEFORE_SCORES.sha256').read_text().splitlines())
    files=sorted((ROOT/'inputs').glob('*.json'))
    assert len(files)==9
    for f in files+[ROOT/'src'/'design.py',ROOT/'src'/'exposure.py']:
        assert hashlib.sha256(f.read_bytes()).hexdigest()==hashes[str(f.relative_to(ROOT))]
    with threadpool_limits(limits=1):
        rows=[run(f,out) for f in files]
    with (out/'critical.csv').open('w',newline='') as fp:
        writer=csv.DictWriter(fp,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader();writer.writerows(rows)
