"""Quantum correction of the rounded classical profiles in research 58."""
import numpy as np
import scipy
from scipy.linalg import eigh,eig
from scipy.optimize import linear_sum_assignment
from scipy.special import roots_legendre,eval_laguerre
from numpy.polynomial import Polynomial, Chebyshev
from functools import lru_cache
from threadpoolctl import threadpool_limits

l=np.array([-.0980228537,-.0118887167,.000458762735,3.44267598e-6,-7.09784839e-7,8.28029522e-10,1.31661953e-9,4.53118154e-11,-3.36794020e-12])
r=np.array([-.130597732,-.00378146987,-.000838616807,-1.09502857e-6,6.61432209e-8,9.10999632e-8,1.74567060e-9,6.62323915e-11,-5.11959170e-12])
theta=2*np.arctan(.5); phi=theta/2; Imax=400; b=.08/(2*Imax)

def pot(x,coef):
    pp=Chebyshev(coef,domain=[0,1]).convert(kind=Polynomial)
    return Imax*(pp*Polynomial([0,1])).integ()(x*x/(2*Imax))

@lru_cache(None)
def grid(N,M):
    X=np.diag(np.sqrt(np.arange(1,N)/2),1); x,W=eigh(X+X.T)
    t,w=roots_legendre(512); u=7*(t+1);w=7*w
    F=np.cos(2*x[:,None]*u)@(4*u[:,None]*np.exp(-u[:,None]**2)*w[:,None]*np.stack([eval_laguerre(m,2*u*u) for m in range(M)],axis=1))
    rot=np.exp(-1j*phi*np.arange(N))
    D=np.exp(-1j*theta*(np.arange(N)+.5))
    return x,W,F,rot,D

def calc(N,M,coef=None,ref=None,levels=64,jac=False,mode='pattern'):
    x,W,F,rot,D=grid(N,M)
    if mode=='poly':
        F=np.polynomial.chebyshev.chebvander(2*x*x/(2*64)-1,M-1)
    L=pot(x,l);R=pot(x,r)
    if coef is not None:L=L+F@coef[:M];R=R+F@coef[M:]
    U=(W*np.exp(1j*L))@W.T @ ((D*rot.conj())[:,None]*((W*np.exp(1j*R))@W.T)*rot)
    ev,V=eig(U);V/=np.linalg.norm(V,axis=0)
    if ref is None:ref=np.eye(N)[:,:levels]
    O=abs(ref.conj().T@V)**2
    rows,cols=linear_sum_assignment(-O);V=V[:,cols];ev=ev[cols]
    n=np.arange(levels); ph=np.angle(ev/(D[:levels]*np.exp(-1j*b*n*(n+1))))
    J=np.hstack(((abs(W.T@V)**2).T@F,(abs(W.T@(rot[:,None]*V))**2).T@F)) if jac else None
    return ph,V,ev,O[rows,cols],J,U

def fitpoly(M,train=32,N=256,mode='poly',maxit=5):
    cc=np.zeros(2*M); ref=None
    for it in range(maxit):
        p,V,e,o,J,U=calc(N,M,cc,ref,levels=train,jac=True,mode=mode)
        err=max(abs(p))
        if err<1e-13: break
        delta=np.linalg.lstsq(J[:,:M],-p,rcond=1e-12)[0]
        cc[:M]+=delta;ref=V
    print("fit",M,train,it,err,cc[:M],np.linalg.cond(J[:,:M]))
    return cc,V,e

if __name__=='__main__':
    with threadpool_limits(1):
        np.set_printoptions(precision=17)
        print(np.__version__,scipy.__version__)
        for N in [192,320,448]:
            p,V,e,o,J,U=calc(N,32,levels=64)
            print("initial",N,max(abs(p[:32])),max(abs(p[32:])),min(o),p[:5])
        fits={}
        for M in [2,3,4,5,6]:
            cc,V,e=fitpoly(M);fits[M]=cc
            for N in [256,384,512]:
                p,V2,e2,o,J,U=calc(N,M,cc,levels=96,mode='poly')
                print(N,[max(abs(p[a:z])) for a,z in [(0,32),(32,64),(64,96)]],min(o))
        cc=fits[5];print("coeffs",cc[:5])
        p,V,e,o,J,U=calc(256,5,cc,levels=96,mode='poly')
        for N in [384,512,640]:
            ref=np.pad(V,((0,N-256),(0,0)))
            p2,V2,e2,o2,J2,U2=calc(N,5,cc,ref,levels=96,mode='poly')
            rr=np.linalg.norm(U2@ref-ref*e,axis=0)
            print(N,"residual",[max(rr[a:z]) for a,z in [(0,32),(32,64),(64,96)]],"overlap",min(o2),"phase",max(abs(p2)),"unitarity",np.linalg.norm(U2.conj().T@U2-np.eye(N),ord='fro'))
        p0,V0,e0,o0,_,_=calc(512,5,levels=96,mode='poly')
        print("base",max(abs(p0)),max(abs(p0-p0[0])),min(o0))
        print("coeff power",Chebyshev(cc[:5],domain=[0,128]).convert(kind=Polynomial).coef)
