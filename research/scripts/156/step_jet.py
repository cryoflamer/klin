"""Analytic second directional jet for research/scripts/138/cycle.Step."""
import numpy as np
from numpy.polynomial import chebyshev as ch
from cycle import sym


def partials(pair, z, ids, R, order):
    """Batch derivatives, last axis indexes links, all earlier axes are nodes."""
    out = {}
    for i in range(order+1):
        for j in range(order+1-i):
            cs = [ch.chebder(ch.chebder(c, i, axis=0), j, axis=1)/R**(i+j) for c in pair]
            out[i,j] = np.stack([ch.chebval2d(z[...,k]/R,z[...,k+1]/R,cs[a])
                                  for k,a in enumerate(ids)],axis=-1)
    return out


def gradient(d):
    g = np.zeros(d[1,0].shape[:-1]+(d[1,0].shape[-1]+1,))
    g[...,:-1] += d[1,0]; g[...,1:] += d[0,1]
    return g


def hessian(d):
    n = d[1,1].shape[-1]+1
    H = np.zeros(d[1,1].shape[:-1]+(n,n))
    k = np.arange(n-1)
    H[...,k,k] += d[2,0]; H[...,k+1,k+1] += d[0,2]
    H[...,k,k+1] += d[1,1]; H[...,k+1,k] += d[1,1]
    return H


def total(S,D,E,u,v,i,j,order):
    a,b = u[...,:-1],u[...,1:]
    if order == 1:
        return D[i,j]+S[i+1,j]*a+S[i,j+1]*b
    c,d = v[...,:-1],v[...,1:]
    return (E[i,j]+2*(D[i+1,j]*a+D[i,j+1]*b)
            +S[i+2,j]*a*a+2*S[i+1,j+1]*a*b+S[i,j+2]*b*b
            +S[i+1,j]*c+S[i,j+1]*d)


def solve(K,b):
    return np.linalg.solve(K,b[...,None])[...,0]


def chain_jet(S,D,E,u,v,anchor=False):
    H = hessian(S); K = H[...,1:-1,1:-1]
    u[...,1:-1] = -solve(K,(gradient(D)+(H@u[...,None])[...,0])[...,1:-1])
    def grad(order):
        return gradient({k:total(S,D,E,u,v,*k,order) for k in [(1,0),(0,1)]})
    v[...,1:-1] = -solve(K,grad(2)[...,1:-1])
    W = np.array([total(S,D,E,u,v,0,0,k).sum(axis=-1) for k in (1,2)])
    if not anchor:
        return W
    U = np.zeros((len(u),2)); U[0,0]=U[-1,1]=1
    U[1:-1] = -np.linalg.solve(K,H[1:-1][:,[0,-1]])
    def hess(order):
        return hessian({k:total(S,D,E,u,v,*k,order) for k in [(2,0),(1,1),(0,2)]})
    H1,H2 = hess(1),hess(2); B = (H1@U)[1:-1]
    C1 = (U.T@H1@U)[0,1]
    C2 = (U.T@H2@U-2*B.T@np.linalg.solve(K,B))[0,1]
    P = np.array([(g[-1]-g[0])/2 for g in (grad(1),grad(2))])
    return W,P,C1,C2


def step_jet(step,direction,acceleration=None):
    """Return T' and total T'' for input V+e*d+e²*a/2, no new roots."""
    n,R = step.n,step.R
    S = np.array([p.cs[0] for p in step.pair])
    D = np.array([sym(c) for c in np.asarray(direction).reshape(S.shape)])
    E = np.zeros_like(D) if acceleration is None else np.array([sym(c) for c in np.asarray(acceleration).reshape(S.shape)])
    def data(z,ids,anchor=False):
        return (partials(S,z,ids,R,4 if anchor else 3),
                partials(D,z,ids,R,3 if anchor else 2),
                partials(E,z,ids,R,2 if anchor else 1))
    u,v = np.zeros_like(step.z),np.zeros_like(step.z)
    W,P,C1,C2 = chain_jet(*data(step.z,step.ids,True),u,v,anchor=True)
    r = step.r; C = step.v[4]; ar = step.area
    if r == 0 or C == 0: raise ValueError('singular normalization')
    r1,r2 = np.sign(step.z[1])*np.array([u[1],v[1]])
    a1 = 2*r*r1*abs(C)+r*r*np.sign(C)*C1
    a2 = 2*(r1*r1+r*r2)*abs(C)+4*r*r1*np.sign(C)*C1+r*r*np.sign(C)*C2
    z = step.coords; X,Y=step.X,step.Z
    u,v = np.zeros_like(z),np.zeros_like(z)
    u[...,0],u[...,-1]=r1*X,r1*Y
    v[...,0],v[...,-1]=r2*X,r2*Y
    J = chain_jet(*data(z,step.ids),u,v)-W[:,None,None]
    z,u,v = z[...,[0,-1]],u[...,[0,-1]],v[...,[0,-1]]
    s,d,e = data(z,[0]); single = np.array([total(s,d,e,u,v,0,0,k)[...,0] for k in (1,2)])
    single -= np.array([ch.chebval2d(0,0,c[0]) for c in (D,E)])[:,None,None]
    linear = np.array([P[0]*r+step.P*r1,P[1]*r+2*P[0]*r1+step.P*r2])[:,None,None]*(Y-X)
    N = np.stack([J,single],axis=1)-linear[:,None,:,:]
    w1 = (N[0]-a1*step.raw)/ar
    w2 = (N[1]-2*a1*w1-a2*step.raw)/ar
    def coeff(w):
        return np.array([sym(step.Vinv@a@step.Vinv.T) for a in step.gauge(w)]).ravel()
    return coeff(w1),coeff(w2)
