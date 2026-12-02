import numpy as np
from numpy.polynomial.chebyshev import chebvander,chebval,chebder
from scipy.optimize import least_squares
phi=np.arctan(.5); c=np.cos(phi);s=np.sin(phi)
class Problem:
 def __init__(self,T,K,M,P,nv=16,na=48,sym=True,hold=False):
  self.T=T;self.K=K;self.M=M;self.P=P;self.sym=sym;self.n=K*M+P;self.nv=nv;self.na=na
  self.v=(np.arange(nv)+.5)/nv if hold else (1-np.cos(np.pi*(np.arange(nv)+.5)/nv))/2
  self.psi=(np.arange(na)+(.37 if hold else 0))*2*np.pi/na
  self.k=np.arange(1,2*K,2);self.C=np.cos(self.k[:,None]*self.psi);self.alpha=phi+T*self.v/2
  self.B=self.v[:,None]*chebvander(2*self.v-1,M-1);self.D=2*np.cos(self.alpha[:,None]*self.k);self.W=np.sin(self.alpha[:,None]*self.k)*self.k/s
  self.J0=np.einsum('im,ka->iamk',self.B,self.C).reshape(nv,na,-1)
  self.Js=np.einsum('im,ik,ka->iamk',self.B,self.D,self.C).reshape(nv,na,-1)
 def decode(self,x):
  a=x[:self.K*self.M].reshape(self.M,self.K);l=x[self.K*self.M:self.n];F=self.B@a;F[:,0]+=1
  if self.sym:return F,F,l,l
  b=x[self.n:self.n+self.K*self.M].reshape(self.M,self.K);r=x[self.n+self.K*self.M:];G=self.B@b;G[:,0]+=1
  return F,G,l,r
 def init(self):
  x=np.zeros(self.n);x[self.K*self.M]=-4/3*self.T
  return x if self.sym else np.r_[x,x]
 def evaluate(self,x,jac=False):
  F,G,l,r=self.decode(x);u=F@self.C;w=G@self.C;v=self.v[:,None]
  def kick(u,l):
   z=2*v*u*u-1;V=chebvander(z,self.P-1);p=V@l
   return v*u**3*p,v*(3*u*u*p+4*v*u**4*chebval(z,chebder(l))),v[:,:,None]*u[:,:,None]**3*V
  kl,dl,vl=kick(u,l);kr,dr,vr=kick(w,r)
  eL=(G*self.D)@self.C-2*c*u-s*kl;eR=(F*self.D)@self.C-2*c*w-s*kr;area=np.sum(F*G*self.W,axis=1)-1
  if not jac:return np.r_[eL.ravel(),area*np.sqrt(self.na)] if self.sym else np.r_[eL.ravel(),eR.ravel(),area*np.sqrt(self.na)]
  JL=(-2*c-s*dl[:,:,None])*self.J0;JR=(-2*c-s*dr[:,:,None])*self.J0
  AL=np.einsum('im,ik->imk',self.B,G*self.W).reshape(self.nv,-1)*np.sqrt(self.na);AR=np.einsum('im,ik->imk',self.B,F*self.W).reshape(self.nv,-1)*np.sqrt(self.na)
  Z=np.zeros((self.nv,self.P));Z2=np.zeros_like(vl)
  if self.sym:return np.vstack((np.concatenate((JL+self.Js,-s*vl),axis=2).reshape(-1,self.n),np.c_[AL+AR,Z]))
  return np.vstack((np.concatenate((JL,-s*vl,self.Js,Z2),axis=2).reshape(-1,2*self.n),np.concatenate((self.Js,Z2,JR,-s*vr),axis=2).reshape(-1,2*self.n),np.c_[AL,Z,AR,Z]))
 def fit(self,x=None):
  return least_squares(self.evaluate,self.init() if x is None else x,jac=lambda x:self.evaluate(x,True),max_nfev=100,ftol=1e-12,gtol=1e-14,xtol=1e-12)
 def stats(self,x):
  e=self.evaluate(x);m=self.nv*self.na*(1 if self.sym else 2);return np.sqrt(np.mean(e[:m]**2)),np.max(abs(e[:m])),np.max(abs(e[m:]))/np.sqrt(self.na)
 def geometry(self,x):
  F,G,l,r=self.decode(x);a=x[:self.K*self.M].reshape(self.M,self.K);b=a if self.sym else x[self.n:self.n+self.K*self.M].reshape(self.M,self.K)
  Bp=chebvander(2*self.v-1,self.M-1)
  for j in range(self.M):
   z=np.zeros(self.M);z[j]=1;Bp[:,j]+=2*self.v*chebval(2*self.v-1,chebder(z))
  Fv=Bp@a;Gv=Bp@b;Sk=-self.k[:,None]*np.sin(self.k[:,None]*self.psi)
  def shift(H,t,d=False):
   z=self.k[None,:,None]*(self.psi[None,None,:]+t[:,None,None]);return np.einsum('ik,ika->ia',H,-self.k[None,:,None]*np.sin(z) if d else np.cos(z))
  u=F@self.C;up=F@Sk;uv=Fv@self.C;w=shift(G,self.alpha);wp=shift(G,self.alpha,True);wv=shift(Gv,self.alpha)+self.T/2*wp
  p=(w-c*u)/s;pp=(wp-c*up)/s;pv=(wv-c*uv)/s;v=self.v[:,None];det=(u+2*v*uv)*pp-up*(p+2*v*pv)
  X=np.sqrt(v)*u;Y=np.sqrt(v)*p
  def step(X,Y,coef):
   xx=c*X+s*Y;yy=-s*X+c*Y;return xx,yy+xx**3*chebval(2*xx**2-1,coef)
  X1,Y1=step(X,Y,r);X2,Y2=step(X1,Y1,l);u2=shift(F,2*self.alpha);p2=(shift(G,3*self.alpha)-c*u2)/s
  err=np.hypot(X2-np.sqrt(v)*u2,Y2-np.sqrt(v)*p2)
  return np.max(abs(det+1)),np.min(det),np.max(det),np.sqrt(np.mean(err**2)),np.max(err)
if __name__=='__main__':
 for T in [.02,.08,.15,.3]:
  for K,M,P in [(4,4,4),(7,6,6)]:
   p=Problem(T,K,M,P);res=p.fit();q=Problem(T,K,M,P,61,129,hold=True);print(T,K,M,P,res.status,res.nfev,'train',p.stats(res.x),'hold',q.stats(res.x),'geom',q.geometry(res.x),flush=True);np.save(f'fit_{T}_{K}.npy',res.x)
