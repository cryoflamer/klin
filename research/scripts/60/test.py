import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"58"))
import numpy as np, scipy
from direct import Problem,phi,s
from scipy.linalg import eigh_tridiagonal,eig
from scipy.optimize import linear_sum_assignment
from numpy.polynomial import Polynomial,Chebyshev
from numpy.polynomial.chebyshev import chebvander
from functools import lru_cache
Imax=160.; T=.08; theta=2*phi

def law(name,v):
    v=np.asarray(v)
    if name=='cubic':return v*v,v**3/3
    if name=='mixed':return .5*v+.5*v*v,.25*v*v+v**3/6
    a=.125 if name=='fractional_shift' else 0.
    denom=(1+a)**(1/3)-a**(1/3)
    return ((v+a)**(1/3)-a**(1/3))/denom, ((.75*((v+a)**(4/3)-a**(4/3))-a**(1/3)*v)/denom)

def target(name,n):
    j=np.asarray(n)+.5
    return np.exp(-1j*(theta*j+T*Imax*(law(name,j/Imax)[1]-law(name,.5/Imax)[1])))

class General(Problem):
    def __init__(self,name,*args,**kwargs):
        super().__init__(T,*args,**kwargs)
        self.alpha=phi+T*law(name,self.v)[0]/2
        self.D=2*np.cos(self.alpha[:,None]*self.k);self.W=np.sin(self.alpha[:,None]*self.k)*self.k/s
        self.Js=np.einsum('im,ik,ka->iamk',self.B,self.D,self.C).reshape(self.nv,self.na,-1)

def classical(name):
    K,M,P=7,8,8
    p=General(name,K,M,P,nv=20,na=60);res=p.fit()
    q=General(name,K,M,P,nv=61,na=129,hold=True)
    print(name,'sym',res.status,res.nfev,q.stats(res.x),flush=True)
    p=General(name,K,M,P,nv=20,na=60,sym=False);q=General(name,K,M,P,nv=61,na=129,hold=True,sym=False)
    init=np.r_[res.x,res.x];init[K*M]+=.02*T;init[p.n+K*M]-=.02*T
    res=p.fit(init);print(name,'asym',res.status,res.nfev,q.stats(res.x),flush=True)
    l,r=p.decode(res.x)[2:];np.savez(name+'.npz',l=l,r=r,params=res.x)
    return l,r

@lru_cache(None)
def grid(N):
    x,W=eigh_tridiagonal(np.zeros(N),np.sqrt(np.arange(1,N)/2)); rot=np.exp(-1j*phi*(np.arange(N)+.5));return x,W,rot

def pot(x,coef):
    p=Chebyshev(coef,domain=[0,1]).convert(kind=Polynomial)
    return Imax*(p*Polynomial([0,1])).integ()(x*x/(2*Imax))

def calc(name,l,r,cc,N,levels,ref=None,scale=64.):
    x,W,rot=grid(N);F=chebvander(x*x/scale-1,len(cc)-1)
    L=pot(x,l)+F@cc;R=pot(x,r)
    U=((W*np.exp(1j*L))@W.T) @ (rot[:,None]*((W*np.exp(1j*R))@W.T)*rot)
    ev,V=eig(U);V/=np.linalg.norm(V,axis=0)
    if ref is None:ref=np.eye(N)[:,:levels]
    O=abs(ref.conj().T@V)**2;row,col=linear_sum_assignment(-O);V=V[:,col];ev=ev[col]
    err=np.angle(ev/target(name,np.arange(levels)));J=(abs(W.T@V)**2).T@F
    return err,V,ev,O[row,col],J,U

def bands(e):return [float(max(abs(e[a:b]))) for a,b in [(0,32),(32,64),(64,96)] if len(e)>=b]

def quantum(name,l,r):
    for M in [5,8]:
        cc=np.zeros(M);ref=None
        for it in range(8):
            e,V,ev,o,J,U=calc(name,l,r,cc,256,32,ref)
            if it==0: print(name,M,'initial32',max(abs(e)),min(o),flush=True)
            if max(abs(e))<1e-13:break
            step=np.linalg.lstsq(J,-e,rcond=1e-12)[0]
            for ls in range(8):
                test=cc+step*2.**(-ls);e2,*_=calc(name,l,r,test,256,32,V)
                if np.linalg.norm(e2)<np.linalg.norm(e):cc=test;ref=V;break
            else:break
        print(name,M,'fit',it,max(abs(e)),np.linalg.norm(cc),np.linalg.cond(J),flush=True)
        e,V,ev,o,J,U=calc(name,l,r,cc,256,96)
        print(name,M,'256',bands(e),min(o),flush=True)
        for N in [384,512]:
            ref=np.pad(V,((0,N-256),(0,0)));ee,V2,ev2,o2,J2,U2=calc(name,l,r,cc,N,96,ref)
            rr=np.linalg.norm(U2@ref-ref*ev,axis=0)
            print(name,M,N,bands(ee),min(o2),max(rr),flush=True)
        np.save(name+'_c'+str(M)+'.npy',cc)
    e,*_=calc(name,l,r,np.zeros(1),512,96);print(name,'base',bands(e),flush=True)

if __name__=='__main__':
 print(np.__version__,scipy.__version__,flush=True)
 for name in sys.argv[1:]:
    l,r=classical(name);quantum(name,l,r)
