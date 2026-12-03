"""Weighted residual and guard directional jets, matching 151/weighted.py."""
import numpy as np
from cycle import sym
from step_jet import step_jet
from phase_jet import cheb_partials, commutator_jet


def phase_jet(pair, direction, acceleration, paths):
    R=pair[0].R
    S=np.array([p.cs[0] for p in pair])
    D=np.array([sym(c) for c in np.asarray(direction).reshape(S.shape)])
    E=np.array([sym(c) for c in np.asarray(acceleration).reshape(S.shape)])
    A,B=[tuple(cheb_partials(c,R) for c in arr) for arr in zip(S,D,E)]
    result=np.array([commutator_jet(A,B,path) for path in paths]).reshape(-1,4)
    return result[:,:2].ravel(),result[:,2:].ravel()


def residual_jet(state, direction, train, direct_train, guard, direct_guard, weight=100., direct_weight=300., acceleration=None):
    """state as in 151/weighted.py, paths from evalpts on fixed grids.

    Returns residual first, second, guard first, second. The input is
    V+e*direction+e²*acceleration/2. No new nonlinear root solves.
    """
    p,S,A,B,M,_,_,_=state
    u=np.asarray(direction);v=np.zeros_like(u) if acceleration is None else np.asarray(acceleration)
    n=S[0].n
    ref=np.tile(((-1.)**(np.arange(n+1)[:,None]+np.arange(n+1))).ravel(),2)
    a=[step_jet(s,x,y) for s,x,y in zip(S,u,v)]
    aa=step_jet(A,*a[0]);bb=step_jet(B,*aa);mm=step_jet(M,*a[1])
    direct=[p[0],S[0].out,A.out]
    d1=[u[0],a[0][0],aa[0]];d2=[v[0],a[0][1],aa[1]]
    def phase_stack(p,u,v,paths):
        values=[phase_jet(*args) for args in zip(p,u,v,paths)]
        return [np.concatenate([a[i] for a in values]) for i in (0,1)]
    g=phase_stack(p,u,v,train);gd=phase_stack(direct,d1,d2,direct_train)
    cg=phase_stack(p,u,v,guard);cd=phase_stack(direct,d1,d2,direct_guard)
    result=[];constraints=[]
    for i,inp in enumerate((u,v)):
        x,y,z=inp;la,lb,lc=[q[i] for q in a];lc=lc*ref
        t=bb[i]*ref;w=mm[i]*ref
        f=np.array([lc-x,la-y,lb-z]);h=np.array([f[0],t-w,w-lc]);d=t-x
        np.testing.assert_allclose(h.sum(axis=0),d,rtol=1e-10,atol=1e-11)
        result.append(np.r_[f.ravel(),h.ravel(),d,weight*g[i],direct_weight*gd[i]])
        constraints.append(np.r_[cg[i],cd[i]])
    return *result,*constraints
