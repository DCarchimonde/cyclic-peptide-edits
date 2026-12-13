"""B79. Posterior value of a frozen sequence after two paid pilot pairs.

No label table is accepted here. The only response argument is a two-vector.
"""
import numpy as np
import scipy
from scipy.special import ndtr, ndtri
from scipy.stats import qmc
import coverage_challenge as split

REPORTS = ("pilot_math.json",)
K, P, RIDGE = 8, 2, .25
SEED, CHECK = 79013, 79019
POWER = 7


def normals(seed):
    u = qmc.Sobol(K, scramble=True, seed=seed).random_base2(POWER)
    a = ndtri(np.clip(u, 1.e-12, 1.-1.e-12)).T
    return np.concatenate((a, -a), axis=1)


def half_normal(m, sd):
    # E |N(m, sd^2)| / 2, including a point mass.
    z = np.divide(m, sd, out=np.zeros_like(sd), where=sd>0)
    return np.where(sd>0, sd*np.exp(-.5*z*z)/np.sqrt(2*np.pi) + m*(ndtr(z)-.5), .5*np.abs(m))


def basis(gram, q, a, sizes):
    """Centered query scores are invariant to a common offset per menu."""
    if len(a)!=K or sizes.sum()!=len(q) or sizes.min()<2:
        raise ValueError("Unexpected purchase or query size")
    c = gram[np.ix_(q,a)]-gram[np.ix_(q,a+1)]
    g = gram[np.ix_(a,a)]-gram[np.ix_(a,a+1)]-gram[np.ix_(a+1,a)]+gram[np.ix_(a+1,a+1)]
    if not np.allclose(g,g.T,atol=1e-10,rtol=0):
        raise ArithmeticError("Asymmetric contrast covariance")
    L = np.linalg.cholesky(g+RIDGE*np.eye(K))
    inv = np.linalg.solve(L, np.eye(K))
    b = c @ inv.T
    start = sizes.cumsum()-sizes
    mean = np.add.reduceat(b,start,axis=0)/sizes[:,None]
    b -= np.repeat(mean,sizes,axis=0)
    return b,inv[:P,:P]


def scale(inv, obs):
    if obs is None:
        return np.empty(0), None
    x = np.asarray(obs,dtype=float)
    if x.shape!=(P,) or not np.isfinite(x).all():
        raise ValueError("Supply the two purchased contrasts only")
    v = inv @ x
    rms = float(np.sqrt(v@v/P))
    # Plug-in scale. If both contrasts vanish the future scale is common to all choices.
    return v/(rms or 1.), rms


def curve(b, sizes, z, draws):
    """Six ex ante values. Binary menus have analytic means, 3+ share Sobol points."""
    h = len(z)
    if h not in (0,P):
        raise ValueError("Invalid conditioning set")
    start = sizes.cumsum()-sizes
    ix = start[sizes==2]
    contrast = b[ix] - b[ix+1]
    mu = (contrast[:,:h]@z)[:,None]
    sd = np.sqrt(np.cumsum(contrast[:,h:]**2,axis=1))[:,P-h:]
    total = half_normal(mu,sd).sum(axis=0)
    many = sizes>2
    if many.any():
        sub = b[np.repeat(many,sizes)]
        offset = sizes[many].cumsum()-sizes[many]
        # Share innovations by purchase position, including across competing orders.
        sample = (sub[:,:h]@z)[:,None] + sub[:,h:P]@draws[h:P]
        for k in range(P,K):
            sample += sub[:,k,None]*draws[k]
            total[k-P] += np.maximum.reduceat(sample,offset,axis=0).sum()/draws.shape[1]
    if not np.isfinite(total).all() or (total < -1e-9).any():
        raise ArithmeticError("Invalid decision value")
    return total/len(sizes)


def best(v):
    return int(np.flatnonzero(v >= v.max()-1.e-12)[0])


def select(gram,q,sizes,left,actions,prefix,obs,draws,check=None):
    """Compare completions respecting a common, ordered pilot. Stable B68 tie order."""
    take = np.flatnonzero((actions[:,:P]==prefix).all(axis=1))
    if not len(take):
        raise ValueError("No compatible plans")
    values = []
    for i in take:
        b,inv = basis(gram,q,left[actions[i]],sizes)
        z,rms = scale(inv,obs)
        u = curve(b,sizes,z,draws)
        row = dict(actual=u.mean())
        if check is not None:
            flipped,_ = scale(inv,obs*np.array([1.,-1.]))
            row.update(blind=curve(b,sizes,np.empty(0),draws).mean(),
                       flip=curve(b,sizes,flipped,draws).mean(),
                       check=curve(b,sizes,z,check).mean(),one=u[0])
        values.append(row)
    cols = {k:np.array([r[k] for r in values]) for k in values[0]}
    choices = {k:int(take[best(v)]) for k,v in cols.items()}
    gain = float(cols["actual"].max()-cols["actual"][0])
    return choices,dict(eligible=len(take),pilot_rms=rms,gain_in_model_units=gain)


def main(out,threads):
    # Checks run on the local machine before opening the frozen study inputs.
    draws = normals(SEED)
    rng = np.random.default_rng(SEED)
    x = rng.normal(size=(25,11))
    gram = x@x.T
    q,a,s = np.arange(16,25),np.arange(0,16,2),np.array([2,3,4])
    b,inv = basis(gram,q,a,s)
    obs = np.array([.71,-.32])
    z,amp = scale(inv,obs)
    ca = gram[:,a]-gram[:,a+1]
    mat = ca[a]-ca[a+1]+RIDGE*np.eye(K)
    direct = ca[q,:P]@np.linalg.solve(mat[:P,:P],obs)
    direct -= np.repeat(np.add.reduceat(direct,[0,2,5])/s,s)
    c = curve(b,s,z,draws)
    reverse = b.copy()
    reverse[:2] = reverse[:2][::-1]
    for sl in (slice(2,5),slice(5,9)):
        reverse[sl] = reverse[sl][::-1]
    pi = np.arange(len(x))
    pi[:2] = [1,0]
    flip,finv = basis(gram[np.ix_(pi,pi)],q,a,s)
    fz,_ = scale(finv,obs*np.array([-1.,1.]))
    contrast = b[0]-b[1]
    simple = np.sqrt(np.cumsum(contrast**2)[P:]/(2*np.pi))
    eq = lambda x,y: bool(np.allclose(x,y,atol=1.e-10,rtol=0))
    tests = dict(antipodes=eq(draws.mean(axis=1),0.),menu_center=eq(np.add.reduceat(b,[0,2,5],axis=0),0.),
        pilot_mean=eq((b[:,:P]@z)*amp,direct),pilot_flip=eq(c,curve(flip,s,fz,draws)),
        rescale=eq(c,curve(b,s,scale(inv,obs*19)[0],draws)),permutation=eq(c,curve(reverse,s,z,draws)),
        zero_pair=eq(scale(inv,np.zeros(2))[0],0.),constant=eq(curve(b*0,s,z,draws),0.),
        binary=eq(curve(b[:2],np.array([2]),np.empty(0),draws),simple),
        point_mass=eq(half_normal(np.array([1.,-2.]),np.zeros(2)),[.5,1.]),
        covariance=eq(b[:2].T.sum(axis=1),np.zeros(8)) and eq(contrast@contrast,
              (ca[q[0]]-ca[q[1]])@np.linalg.solve(mat,ca[q[0]]-ca[q[1]])))
    result = dict(status="OK" if all(tests.values()) else "REVIEW",passed=sum(tests.values()),checks=len(tests))
    split.write(out/REPORTS[0],dict(**result,tests=tests,scipy=scipy.__version__,numpy=np.__version__,
                seeds=[SEED,CHECK],draws=draws.shape[1],ridge=RIDGE,pilot_pairs=P))
    print("B_PILOT_MATH_{status} checks={passed}/{checks}".format(**result),flush=True)
    return result
