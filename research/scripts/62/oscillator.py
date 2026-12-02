import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"58"))
import numpy as np
import scipy
from scipy.special import roots_legendre
from scipy.optimize import brentq,linear_sum_assignment
from scipy.linalg import eig_banded,eigh_tridiagonal,eig
from numpy.polynomial import Polynomial,Chebyshev
from numpy.polynomial.chebyshev import chebvander
from functools import lru_cache
from direct import Problem,phi,s
lam=.0002; Imax=160.;theta=2*phi

def classical(I,ng=64):
    t,w=roots_legendre(ng);u=(t+1)*np.pi/4;w=w*np.pi/4
    a=1+np.sin(u)**2
    def action(z):return 2*z/np.pi*np.sum(w*np.cos(u)**2*np.sqrt(1+2*lam*z*a))
    z=brentq(lambda z:action(z)-I,0,2*I+1,xtol=1e-13) if I else 0.
    return z/2+lam*z*z, np.pi/(2*np.sum(w/np.sqrt(1+2*lam*z*a)))
T=theta*(classical(Imax)[1]-1)
def spectrum(N,levels=112):
    n=np.arange(N,dtype=float); ab=np.zeros((5,N));ab[4]=n+.5+lam*(6*n*n+6*n+3)/4
    k=n[:-2];ab[2,2:]=lam*(2*k+3)*np.sqrt((k+1)*(k+2))/2
    k=n[:-4];ab[0,4:]=lam*np.sqrt((k+1)*(k+2)*(k+3)*(k+4))/4
    return eig_banded(ab,lower=False,eigvals_only=True,select='i',select_range=(0,levels-1))
class General(Problem):
    def __init__(self,*args,**kw):
        super().__init__(T,*args,**kw)
        self.alpha=np.array([theta*classical(Imax*v)[1]/2 for v in self.v]);self.D=2*np.cos(self.alpha[:,None]*self.k);self.W=np.sin(self.alpha[:,None]*self.k)*self.k/s
        self.Js=np.einsum('im,ik,ka->iamk',self.B,self.D,self.C).reshape(self.nv,self.na,-1)
def classical_fit():
    K,M,P=10,9,9
    p=General(K,M,P,nv=22,na=84);q=General(K,M,P,nv=61,na=129,hold=True);a=p.fit();print('sym',a.status,a.nfev,q.stats(a.x),flush=True)
    p=General(K,M,P,nv=22,na=84,sym=False);q=General(K,M,P,nv=61,na=129,hold=True,sym=False)
    best=None
    for d in [.02,-.1]:
        init=np.r_[a.x,a.x];init[K*M]+=d*T;init[p.n+K*M]-=d*T
        z=p.fit(init);stats=q.stats(z.x);print('asym',d,z.status,z.nfev,stats,flush=True)
        if best is None or stats[0]<best[0]:best=(stats[0],z.x)
    l,r=p.decode(best[1])[2:];np.savez('profiles.npz',l=l,r=r,params=best[1]);return l,r
@lru_cache(None)
def grid(N):
    x,W=eigh_tridiagonal(np.zeros(N),np.sqrt(np.arange(1,N)/2));rot=np.exp(-1j*phi*(np.arange(N)+.5));return x,W,rot

def pot(x,c):
    p=Chebyshev(c,domain=[0,1]).convert(kind=Polynomial)
    return Imax*(p*Polynomial([0,1])).integ()(x*x/(2*Imax))

def calc(l,r,cc,N,energies,ref=None,t=1.,scale=112.):
    x,W,rot=grid(N);F=chebvander(x*x/scale-1,len(cc)-1); L=t*pot(x,l)+F@cc;R=t*pot(x,r)
    U=((W*np.exp(1j*L))@W.T)@(rot[:,None]*((W*np.exp(1j*R))@W.T)*rot)
    ev,V=eig(U);V/=np.linalg.norm(V,axis=0)
    if ref is None:ref=np.eye(N)[:,:len(energies)]
    O=abs(ref.conj().T@V)**2;row,col=linear_sum_assignment(-O);V=V[:,col];ev=ev[col]
    err=np.angle(ev*np.exp(1j*theta*energies));J=(abs(W.T@V)**2).T@F
    return err,V,ev,O[row,col],J,U

def quantum(l,r,E):
    N=256; levels=len(E);train=np.arange(96)[np.arange(96)%3!=2];hold=np.arange(96)[np.arange(96)%3==2];ref=None;cc=np.zeros(8);ovs=[]
    for t in np.linspace(0,1,25)[1:]:
        e,V,ev,o,J,U=calc(l,r,cc,N,E,ref,t=t);ref=V;ovs.append(min(o))
    def stats(e):return [float(max(abs(e[a]))) for a in [train,hold,np.arange(96,levels)]]
    print('base',stats(e),'min continuation overlap',min(ovs),flush=True)
    for M in [3,5,8]:
        c0=np.zeros(M);rr=ref.copy()
        for it in range(6):
            e,V,ev,o,J,U=calc(l,r,c0,N,E,rr)
            delta=np.linalg.lstsq(J[train],-e[train],rcond=1e-12)[0]
            if np.linalg.norm(delta)<1e-14:break
            for ls in range(10):
                test=c0+delta*2.**(-ls);ee,*_=calc(l,r,test,N,E,V)
                if np.linalg.norm(ee[train])<np.linalg.norm(e[train]):c0=test;rr=V;break
            else:break
        e,V,ev,o,J,U=calc(l,r,c0,N,E,rr);print('fit',M,it,stats(e),'c',repr(c0),'cond',np.linalg.cond(J[train]),flush=True)
        for NN in [384,512]:
            vv=np.pad(V,((0,NN-N),(0,0)));ee,V2,ev2,o2,J2,U2=calc(l,r,c0,NN,E,vv);res=np.linalg.norm(U2@vv-vv*ev,axis=0)
            print('validation',M,NN,stats(ee),'res',max(res),'overlap',min(o2),flush=True)
        np.savez(f'fit{M}.npz',l=l,r=r,cc=c0)
if __name__=='__main__':
    print(np.__version__,scipy.__version__,'lambda',lam,'T',T,flush=True)
    for I in [0,.5,10,40,80,160]:print('action',I,classical(I),classical(I,128),flush=True)
    E=spectrum(640)
    print('spectrum',[(i,E[i]) for i in [0,1,2,10,31,63,95,111]],'diff256',max(abs(E-spectrum(256))),'diff384',max(abs(E-spectrum(384))),flush=True)
    l,r=classical_fit();quantum(l,r,E)
