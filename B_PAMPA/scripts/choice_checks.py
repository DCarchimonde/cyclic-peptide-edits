"""B54. Synthetic tests run locally before data-dependent comparisons."""
from itertools import combinations
import math
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits
import choice_value as cv
import coverage_challenge as split

REPORTS = ("choice_checks.json",)
SEED = 2026121354


def check():
    rng = np.random.default_rng(SEED)
    errors = []
    cards = []
    def close(a,b):
        err = float(np.max(np.abs(a-b)))
        if not np.isfinite(err) or err>1.e-8:
            raise ArithmeticError(f"Linear algebra mismatch {err}")
        errors.append(err)
    # Single binary query, exact recovery term and deliberate sign reversal.
    good = cv.World(np.array([[1.25]]),np.array([[.75]]),1.)
    bad = cv.World(good.r,-good.c,1.)
    close(cv.exact([good,bad],np.ones(1),[0]),np.array([.75,-.75])/math.sqrt(1.25))
    close(cv.exact([cv.World(good.r,0*good.c,1.)],np.ones(1),[0]),np.zeros(1))
    # Analytical witness in CHOICE_DESIGN.md. The second design has smaller
    # variance but carries target information in all three working models.
    rs = np.diag([2.25,1.25])
    worlds = tuple(cv.World(rs,np.array([[0.,c]]),1.) for c in (0.75,1.,0.5))
    ones = np.ones(1)
    selected = cv.greedy(worlds,ones,np.arange(2),1)
    det = int(cv.additions(worlds,ones,[],[0,1],volume=True).argmax())
    if det!=0 or selected.tolist()!=[1]:
        raise ArithmeticError("Analytical design witness failed")
    close(cv.exact(worlds,ones,[det]),np.zeros(3))
    close(cv.exact(worlds,ones,selected),np.array([.75,1.,.5])/math.sqrt(1.25))
    # Misspecification can also make the working decision wrong. No universal ordering.
    reverse = cv.World(rs,np.array([[0.,-.5]]),1.)
    if cv.exact([worlds[0],reverse],ones,selected)[1]>=0:
        raise ArithmeticError("Adverse sign witness failed")
    for n in (2,3,5):
        x,y = rng.standard_normal((2,12+n,12))
        y = .45*x+.8*y
        g,h = x@x.T/12,y@y.T/12
        grams = dict(full=.5*(g+h),change_parent=g,site_parent=h)
        left = np.arange(0,12,2)
        views,w = cv.prepare(grams,left,[(12,n)])
        bb = np.array([1,1,2,3,4,5])
        for prefix in ([],[1],[1,3]):
            j = np.flatnonzero(~np.isin(bb,bb[prefix]))
            a = np.stack([cv.exact(views,w,prefix+[v]) for v in j])
            close(cv.additions(views,w,prefix,j),a.min(axis=1))
            close(cv.additions(views,w,prefix,j,matched=True),a[:,0])
        order = cv.greedy(views,w,bb,4)
        if len(set(bb[order]))!=4:
            raise ValueError("Backbone restriction failed")
        for volume in (True,False):
            cv.exchange(views,w,bb,order,volume=volume)
        perm = np.r_[np.arange(12).reshape(6,2)[:,::-1].ravel(),np.arange(12+n)[12:][::-1]]
        rev,rw = cv.prepare({k:z[np.ix_(perm,perm)] for k,z in grams.items()},left,[(12,n)])
        value = cv.exact(views,w,order)
        close(value,cv.exact(rev,rw,order))
        close(value,cv.exact(views,w,order[::-1]))
        # Compare formula to sampled reward of the actual linear decoder.
        for u,world in enumerate((x,y)):
            z = rng.standard_normal((32768,12))
            f = z@world.T/math.sqrt(12)
            signal = f[:,left[order]]-f[:,left[order]+1]+.5*rng.standard_normal((len(f),4))
            d = views[0]
            q = grams["full"][12:,left[order]]-grams["full"][12:,left[order]+1]
            pred = signal@np.linalg.solve(d.r[np.ix_(order,order)],q.T)
            realized = np.zeros(len(f))
            for c in combinations(range(n),min(3,n)):
                truth = f[:,12:][:,c]
                top = pred[:,c].argmax(axis=1)
                realized += truth[np.arange(len(f)),top]-truth.mean(axis=1)
            realized /= math.comb(n,min(3,n))
            theory = value[u+1]*views[u+1].scale/math.sqrt(2*math.pi)
            error = float(abs(theory-realized.mean()))
            se = float(realized.std(ddof=1)/math.sqrt(len(f)))
            if error>6*se+1.e-7:
                raise ArithmeticError("Sampled decision utility did not match formula")
            cards.append(dict(menu=n,world=cv.WORLDS[u+1],theory=float(theory),
                              sampled=float(realized.mean()),mcse=se,error=error))
    return dict(status="OK",checks=len(errors),max_error=max(errors),simulations=len(cards)),cards


def main(out:Path,threads:int):
    with threadpool_limits(limits=threads):
        result,cards = check()
    split.write(out/REPORTS[0],dict(**result,seed=SEED,utility=cards,
                scope="Synthetic formula and implementation checks only. No measured outcomes."))
    print("B_CHOICE_CHECKS_OK exact={checks} simulation={simulations}".format(**result),flush=True)
    return result

