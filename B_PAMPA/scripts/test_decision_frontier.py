"""Run from B_PAMPA using python scripts/test_decision_frontier.py."""
import numpy as np
from decision_frontier import diagnose,protected_choice
from relative_checks import section,nearest

def run():
    a=np.array([[1.,0.],[-1.,0.]])
    for e in (0.,.2,.5,.6,.9,1.):
        m=diagnose(a,[[np.sqrt(e),np.sqrt(1-e)]])
        assert m['strict_improvement']==(None if e==.5 else e>.5)
        assert np.isclose(m['maximum_visible_fraction'],e)
        assert np.isclose(m['protected_scale_risk'],0 if e==1 else 1.)
    assert diagnose(a,[])['strict_improvement']==False
    assert diagnose(a*0,[])['radius']==0.
    assert np.allclose(protected_choice(a,[[1,0]],[.01]),[1.,0.])
    assert np.allclose(protected_choice(a,[[1.,.01]],[.01]),[.5,.5])
    rng=np.random.default_rng(717103)
    worst=0.
    for i in range(48):
        d=3;n=6
        a=rng.normal(size=(n,d))
        p=rng.dirichlet(np.ones(n))
        h=a-p@a
        q,_=np.linalg.qr(rng.normal(size=(d,d)))
        v=q[:,:i%4].T;N=q[:,i%4:].T
        r=diagnose(a,v,p)
        Z,_,_=section(h,N)
        err=abs(max(nearest(x,Z)[0] for x in h)-r['protected_scale_risk'])
        assert err<1.e-7
        worst=max(worst,err)
        x=rng.normal(size=d)
        choice=protected_choice(a,v,v@x,p)
        assert np.linalg.norm(N@(choice@h))<1.e-8
        assert np.isclose(choice@h@x,np.max(Z@x),atol=1.e-8,rtol=0.)
        t=diagnose(a,v*5,p)
        assert t['strict_improvement']==r['strict_improvement']
    print(f'FRONTIER_API_OK binary=6 random_menus=48 max_abs_error={worst:.3g}')

if __name__=='__main__':run()
