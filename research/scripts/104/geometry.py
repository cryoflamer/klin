import numpy as np
from numpy.polynomial.legendre import leggauss
import hashlib
from pathlib import Path

# Classical square lattice, spacing a=1, spin angular momentum j=.37.
a=1.; j=.37

def sites(R):
    n=int(np.ceil(R/a))+3
    xy=np.arange(-n,n+1)*a
    return np.stack(np.meshgrid(xy,xy,indexing='ij'),axis=-1).reshape(-1,2)

def profile(xy,R,w):
    x,y=np.moveaxis(xy,-1,0); r=np.hypot(x,y); t=np.minimum(r/R,1); u=t**w
    theta=np.pi*(1-(15*u-10*u**3+3*u**5)/8)
    dtheta=-np.pi*(15/8)*(1-u*u)**2*w*t**(w-1)/R
    az=w*np.arctan2(y,x)
    f=np.divide(w*np.sin(theta)*dtheta,r,out=np.zeros_like(r),where=r>0)
    if w==1: f=np.where(r==0,-(15*np.pi/(8*R))**2,f)
    n=np.stack([np.sin(theta)*np.cos(az),np.sin(theta)*np.sin(az),np.cos(theta)],axis=-1)
    return n,f

def curv(P,R,w,xy):
    return profile(xy-P[...,None,:],R,w)[1].sum(axis=-1)

def cell(R,w,N):
    xy=sites(R); q=(np.arange(N)+.5)*a/N
    p=np.stack(np.meshgrid(q,q,indexing='ij'),axis=-1)
    f=curv(p,R,w,xy)
    return f.mean()*a*a/(4*np.pi),f.min(),f.max()

def wrap(x): return np.arctan2(np.sin(x),np.cos(x))

def holonomy(R,w,N):
    xy=sites(R); corners=np.array([[.13,.19],[.61,.19],[.61,.72],[.13,.72],[.13,.19]])
    start=profile(xy-corners[0],R,w)[0]; n=start.copy()
    ref=np.tile([0.,0.,1.],(len(n),1));ref[abs(n[:,2])>.8]=[1.,0.,0.]
    v0=ref-n*np.sum(ref*n,axis=1)[:,None];v0/=np.linalg.norm(v0,axis=1)[:,None];v=v0.copy()
    for p,q in zip(corners[:-1],corners[1:]):
        for u in np.linspace(0,1,N+1)[1:]:
            nn=profile(xy-(p+u*(q-p)),R,w)[0]
            k=np.cross(n,nn); den=1+np.sum(n*nn,axis=1); assert den.min()>.5
            v+=np.cross(k,v)+np.cross(k,np.cross(k,v))/den[:,None]; n=nn
    phase=np.arctan2(np.sum(start*np.cross(v0,v),axis=1),np.sum(v0*v,axis=1)).sum()
    g,wt=leggauss(100); x=.13+.48*(g+1)/2; y=.19+.53*(g+1)/2
    pp=np.stack(np.meshgrid(x,y,indexing='ij'),axis=-1)
    flux=.48*.53/4*np.sum(curv(pp,R,w,xy)*wt[:,None]*wt[None,:])
    return phase,flux,abs(wrap(phase-flux)),np.max(abs(np.sum(v*start,axis=1))),np.max(abs(np.linalg.norm(v,axis=1)-1))

if __name__=='__main__':
    print('numpy',np.__version__,'sha256',hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    for R,w in [(.65,1),(1.3,1),(2.5,1),(1.3,2),(2.5,2)]:
        for N in [16,32,64,128]:
            Q,fmin,fmax=cell(R,w,N);print('cell',R,w,N,Q,fmin,fmax)
        for N in [32,128,512]:
            print('loop',R,w,N,*holonomy(R,w,N))
