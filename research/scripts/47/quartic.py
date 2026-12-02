"""Two-wall quartic phase synthesis, DVR diagnostic, hbar=1."""
import numpy as np
import scipy
from scipy.linalg import eigh,eig
from scipy.special import roots_legendre,eval_laguerre
from scipy.optimize import linear_sum_assignment
from functools import lru_cache
TH=np.arccos(.6); PH=np.arctan(.5); B=1e-4; M=16
@lru_cache(None)
def grid(N):
    X=np.diag(np.sqrt(np.arange(1,N)/2),1); X=X+X.T
    x,W=eigh(X)
    t,w=roots_legendre(512); u=7*(t+1); w=7*w
    F=np.cos(2*x[:,None]*u)@(4*u[:,None]*np.exp(-u[:,None]**2)*w[:,None]*np.stack([eval_laguerre(m,2*u*u) for m in range(M)],axis=1))
    # t=2u^2, dt=4u du
    q=-2*B/3*x**4+B/2
    r=np.exp(-1j*PH*np.arange(N)); D=np.exp(-1j*TH*(np.arange(N)+.5))
    return W,F,q,r,D

def model(N,w,c):
    W,F,q,r,D=grid(N)
    L=w*q+F@c[:M]; R=(1-w)*q+F@c[M:]
    l=np.exp(1j*L); rr=np.exp(1j*R)
    return (W*l)@W.T @ ((D*r.conj())[:,None]*((W*rr)@W.T)*r)

def calc(N,w,c,ref=None,jac=False):
    W,F,q,r,D=grid(N); U=model(N,w,c)
    ev,V=eig(U); V/=np.linalg.norm(V,axis=0)
    if ref is None:ref=np.eye(N)[:,:M]
    O=abs(ref.conj().T@V)**2
    row,col=linear_sum_assignment(-O); V=V[:,col]; ev=ev[col]
    ph=np.angle(ev/(D[:M]*np.exp(-1j*B*np.arange(M)*(np.arange(M)+1))))
    if not jac:return ph,V,ev,O[row,col]
    J=np.hstack(((abs(W.T@V)**2).T@F,(abs(W.T@(r[:,None]*V))**2).T@F))
    return ph,V,ev,O[row,col],J

def fit(N,w,c=None,ref=None):
    if c is None:c=np.zeros(2*M)
    for it in range(10):
        ph,V,ev,ov,J=calc(N,w,c,ref,True); err=max(abs(ph))
        if it==0: initial=err
        if err<2e-13: return c,V,ev,J,initial,it
        step=np.linalg.lstsq(J,-ph,rcond=1e-12)[0]
        for ls in range(12):
            cc=c+step*2.**-ls
            p,V1,_,_=calc(N,w,cc,V)
            if max(abs(p))<err: c,ref=cc,V1; break
        else:raise RuntimeError('line search')
    raise RuntimeError('iteration limit')

def validate(N,w,c,V,ev):
    ref=np.pad(V,((0,N-len(V)),(0,0))); ph,V2,e2,ov=calc(N,w,c,ref)
    residual=np.linalg.norm(model(N,w,c)@ref-ref*ev,axis=0)
    return max(abs(ph)),max(residual),min(ov)

if __name__=='__main__':
    print('versions',np.__version__,scipy.__version__,flush=True)
    for w in [-1.,0.,.25,.5,.75,1.,2.]:
        c,V,ev,J,initial,it=fit(128,w)
        print('w',w,'initial',initial,'final',max(abs(calc(128,w,c,V)[0])),'iterations',it,'norm',np.linalg.norm(c),'cond',np.linalg.cond(J),'validation',validate(384,w,c,V,ev),flush=True)
        np.savez(f'w{w}.npz',c=c,V=V,ev=ev,J=J)
