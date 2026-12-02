import numpy as np, scipy
from scipy.linalg import eigh_tridiagonal,eig
from scipy.special import roots_legendre,eval_laguerre
from scipy.optimize import linear_sum_assignment
from fractions import Fraction
A=np.array([float(Fraction(x)) for x in ['8/15','8/25','613407/3932500','856/16875','969459176133419169019253/419230796432307932337890625','0','-864539458447392290978755542782519/56976483696884960621832168750000000']])
B=np.array([float(Fraction(x)) for x in ['-2/3','3/5','-1871807/3146000','52507673/84942000','-1239657658983127078968227/1839824295200071383060000','210930131232421572618821873/272476457603184125491200000','-2775994132156676232321313129997239/3500635158336611980605368448000000']])
theta=np.arccos(.6); b=1e-4; eps=np.sqrt(55*b/7); shift=-101/660*eps**2+float(Fraction('1462742054035037/24103923386400000'))*eps**6
class Model:
 def __init__(self,N,M,kind='order8',quad=512):
  self.N=N; self.M=M; self.kind=kind;self.x,self.W=eigh_tridiagonal(np.zeros(N),np.sqrt(np.arange(1,N)/2));self.D=np.exp(-1j*theta*(np.arange(N)+.5));self.r=np.exp(-1j*np.arctan(.5)*np.arange(N));z,w=roots_legendre(quad);u=(z+1)*7; w=w*7; t=u*u
  self.F=(np.cos(np.sqrt(2)*self.x[:,None]*u[None,:])*(w*2*u*np.exp(-t/2))[None,:])@np.stack([eval_laguerre(j,t) for j in range(M)],axis=1)
  p=np.sqrt(2)*self.x;q=np.sqrt(2.5)*self.x
  if kind=='order8':
   self.L=sum(c*eps**(i+1)*p**(i+3) for i,c in enumerate(B));self.R=sum(c*eps**(i+1)*q**(i+3) for i,c in enumerate(A));self.target=shift-b*(np.arange(M)+.5)**2
  else:
   self.L=-2*b/3*self.x**4+b/2;self.R=np.zeros(N);self.target=-b*np.arange(M)*(np.arange(M)+1)
 def calc(self,c,ref=None,jac=False,labels=None):
  N,M=self.N,self.M; labels=np.arange(M) if labels is None else labels
  l=np.exp(1j*(self.L+self.F@c[:M]));r=np.exp(1j*(self.R+self.F@c[M:]));W=self.W;Z=self.r
  U=(W*l)@W.T@((self.D*Z.conj())[:,None]*((W*r)@W.T))*Z[None,:]
  ev,vec=eig(U,check_finite=False);ref=np.eye(N)[:,labels] if ref is None else ref
  overlap=abs(ref.conj().T@vec)**2;rows,cols=linear_sum_assignment(-overlap);ev=ev[cols];vec=vec[:,cols];ph=np.angle(ev/self.D[labels]);ov=overlap[rows,cols]
  if not jac:return ph,vec,ev,ov,U
  J=np.concatenate([abs(W.T@vec).T**2@self.F,abs(W.T@(Z[:,None]*vec)).T**2@self.F],axis=1)
  return ph,vec,ev,ov,U,J
 def track(self):
  L,R=self.L.copy(),self.R.copy();ref=np.eye(self.N)[:,:self.M];minimum=1.
  for f in np.linspace(0,1,41):
   self.L=sum(c*(f*eps)**(i+1)*(np.sqrt(2)*self.x)**(i+3) for i,c in enumerate(B));self.R=sum(c*(f*eps)**(i+1)*(np.sqrt(2.5)*self.x)**(i+3) for i,c in enumerate(A));ph,ref,ev,ov,U=self.calc(np.zeros(2*self.M),ref);minimum=min(minimum,min(ov))
  self.L,self.R=L,R
  print('continuation minimum adjacent overlap',minimum,flush=True)
  return ref
 def fit(self,both):
  c=np.zeros(2*self.M);ref=self.track() if self.kind=='order8' else None;ph,v,e,o,U,J=self.calc(c,ref,jac=True);print('initial',self.N,self.M,max(abs(self.target-ph)),min(o),flush=True)
  for it in range(10):
   err=max(abs(self.target-ph));print('iter',it,err,'cond',np.linalg.cond(J if both else J[:,:self.M]),flush=True)
   if err<2e-13:break
   dc=np.linalg.lstsq(J if both else J[:,:self.M],self.target-ph,rcond=1e-12)[0];dc=dc if both else np.r_[dc,np.zeros(self.M)]
   for ls in range(12):
    cc=c+dc*2.**(-ls);pp,vv,ee,oo,UU,JJ=self.calc(cc,v,jac=True)
    if max(abs(self.target-pp))<err:c,ph,v,e,o,U,J=cc,pp,vv,ee,oo,UU,JJ;break
   else:print('line search failed',flush=True);break
  return c,v,e

def run(M,kind,both):
 print('CASE',M,kind,both,flush=True);m=Model(128,M,kind);c,v,e=m.fit(both);print('coefficient norm',np.linalg.norm(c),flush=True)
 for N in (128,256,384):
  w=Model(N,M,kind);ref=np.pad(v,((0,N-128),(0,0)));ph,vv,ee,ov,U=w.calc(c,ref);p0,_,_,_,_=w.calc(np.zeros(2*M),ref); print('VALID',N,'base',max(abs(w.target-p0)),'phase',max(abs(w.target-ph)),'residual',max(np.linalg.norm(U@ref-ref*e,axis=0)),'overlap',min(ov),flush=True)
  
 return c,v,e
if __name__=='__main__':
 print('versions',np.__version__,scipy.__version__,'eps',eps,flush=True)
 for kind,both in [('quartic',False),('order8',False),('order8',True)]: run(16,kind,both)
