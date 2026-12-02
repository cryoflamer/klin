from test import *
from numpy.polynomial.chebyshev import chebval,chebder
from scipy.optimize import least_squares
class Fractional(General):
    def __init__(self,*args,**kwargs):
        super().__init__('fractional',*args,**kwargs)
        z=np.cbrt(self.v);self.B=z[:,None]*chebvander(2*z-1,self.M-1)
        self.J0=np.einsum('im,ka->iamk',self.B,self.C).reshape(self.nv,self.na,-1)
        self.Js=np.einsum('im,ik,ka->iamk',self.B,self.D,self.C).reshape(self.nv,self.na,-1)
    def evaluate(self,x,jac=False):
        F,G,l,r=self.decode(x);u=F@self.C;w=G@self.C;v=self.v[:,None]
        def kick(u,l):
            t=np.cbrt(v*u*u);z=2*t-1;V=chebvander(z,self.P-1);p=V@l
            return u*t*p,t*((5/3)*p+(4/3)*t*chebval(z,chebder(l))),u[:,:,None]*t[:,:,None]*V
        kl,dl,vl=kick(u,l);kr,dr,vr=kick(w,r)
        eL=(G*self.D)@self.C-2*c*u-s*kl;eR=(F*self.D)@self.C-2*c*w-s*kr;area=np.sum(F*G*self.W,axis=1)-1
        if not jac:return np.r_[eL.ravel(),area*np.sqrt(self.na)] if self.sym else np.r_[eL.ravel(),eR.ravel(),area*np.sqrt(self.na)]
        JL=(-2*c-s*dl[:,:,None])*self.J0;JR=(-2*c-s*dr[:,:,None])*self.J0
        AL=np.einsum('im,ik->imk',self.B,G*self.W).reshape(self.nv,-1)*np.sqrt(self.na);AR=np.einsum('im,ik->imk',self.B,F*self.W).reshape(self.nv,-1)*np.sqrt(self.na)
        Z=np.zeros((self.nv,self.P));Z2=np.zeros_like(vl)
        if self.sym:return np.vstack((np.concatenate((JL+self.Js,-s*vl),axis=2).reshape(-1,self.n),np.c_[AL+AR,Z]))
        return np.vstack((np.concatenate((JL,-s*vl,self.Js,Z2),axis=2).reshape(-1,2*self.n),np.concatenate((self.Js,Z2,JR,-s*vr),axis=2).reshape(-1,2*self.n),np.c_[AL,Z,AR,Z]))
from direct import c

def fpot(x,coef):
    p=Chebyshev(coef,domain=[0,1]).convert(kind=Polynomial)
    return 3*Imax*(p*Polynomial([0,0,0,1])).integ()(np.cbrt(x*x/(2*Imax)))

def classical_fractional(K,M,P):
    p=Fractional(K,M,P,nv=24,na=max(96,8*K+4));q=Fractional(K,M,P,nv=61,na=129,hold=True)
    sol=p.fit();print('sym',K,M,P,sol.status,sol.nfev,q.stats(sol.x),flush=True)
    rng=np.random.default_rng(42);d=rng.normal(size=len(sol.x));d/=np.linalg.norm(d);h=1e-6
    dd=(p.evaluate(sol.x+h*d)-p.evaluate(sol.x-h*d))/(2*h);aa=p.evaluate(sol.x,True)@d
    print('jac rel',np.linalg.norm(dd-aa)/np.linalg.norm(aa),flush=True)
    l,r=p.decode(sol.x)[2:];np.savez(f'frac_sym_{K}.npz',l=l,r=r)
    p=Fractional(K,M,P,nv=24,na=max(96,8*K+4),sym=False);q=Fractional(K,M,P,nv=61,na=129,hold=True,sym=False)
    init=np.r_[sol.x,sol.x];init[K*M]+=.02*T;init[p.n+K*M]-=.02*T
    sol=p.fit(init);print('asym',K,M,P,sol.status,sol.nfev,q.stats(sol.x),flush=True)
    l,r=p.decode(sol.x)[2:];np.savez(f'frac_asym_{K}.npz',l=l,r=r)

if __name__=='__main__':
    classical_fractional(7,8,8)
    classical_fractional(12,8,8)
