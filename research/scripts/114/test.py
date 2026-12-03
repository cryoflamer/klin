import numpy as np, scipy, sys
from scipy.linalg import null_space, solve
from scipy.interpolate import CubicSpline
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.optimize import brentq
TW=2*np.pi
KS=[.804725446277794,.721016128065553,.647356321036747,.584791177298598,.532152919285599,.487794620108218,.450173079046931]
BS=[(-.00105537703749,.00182445242465),(.000337169346556,-.000611760456209),(-.000103618247256,.000175256530046),(.0000389903448692,-.0000673129439527),(-.0000146508450224,.0000241740061574),(.00000613479528409,-.0000102688271729),(-.00000260641475014,.00000423234178840)]
class Cell:
 def __init__(self,m,K,b=1):
  self.m=m;self.K=K;self.b=b;self.q=m*b;self.j=np.arange(self.q);self.base=self.j/m;self.freq=np.fft.fftfreq(self.q)*TW
  I=np.eye(self.q);self.H0=2*I-np.roll(I,1,axis=0)-np.roll(I,-1,axis=0);self.u=np.zeros(self.q)
 def obs(self,u,k):
  x=self.base+u;dx=1/self.m+np.roll(u,-1)-u;W=np.sum(dx**2/2+k/TW**2*(1-np.cos(TW*x)));g=self.H0@u+k/TW*np.sin(TW*x);H=self.H0+np.diag(k*np.cos(TW*x));return W,g,H
 def root(self,t,k):
  t=np.array(t);s=self.m*(np.arange(self.b)+.5)+t;ang=(s[:,None,None]-self.j[None,:,None])*self.freq[None,None,:];C=np.cos(ang).mean(axis=2);rhs=-t/self.m;Z=null_space(C);P=C.T@np.linalg.inv(C@C.T);u=P@rhs+Z@(Z.T@self.u)
  for i in range(60):
   W,g,H=self.obs(u,k);f=Z.T@g;err=max(abs(f))
   if err<3e-15:break
   step=Z@solve(Z.T@H@Z,-f,assume_a='sym')
   for j in range(25):
    w=u+step*2.**(-j)
    if max(abs(Z.T@self.obs(w,k)[1]))<err:break
   else:raise ValueError(('damp',self.m,t,k,err))
   u=w
  else:raise ValueError('iterations')
  self.u=u;return W
 def init(self):
  for k in np.linspace(0,self.K,101):self.root(np.zeros(self.b),k)
def profile(m,K,N=64):
 c=Cell(m,K);c.init();w=np.array([c.root([t],K) for t in np.arange(N)/N]);a=np.fft.rfft(w-w.mean())/N*2;return w.mean(),a[1:3].real*np.array([(-1)**m,1])
class Model:
 def __init__(self,m,K,N=64):
  self.m=m;qs=np.arange(m-1,m+7);data=[profile(q,K,N) for q in [*qs,32]];self.spl=[CubicSpline(qs,np.log([z[0]-data[-1][0] for z in data[:-1]]))]+[CubicSpline(qs,np.log([abs(z[1][j]) for z in data[:-1]])) for j in range(2)];self.sign=np.sign(data[1][1]);self.bs=np.array(BS[m-4]);self.lo,self.hi=qs[0],qs[-1];self.mix=0
  c=Cell(m,K,2);c.init();grid=np.arange(N)/N;res=[]
  for a in [0,.025,.05,.25]:
   w=np.array([c.root([t-a,t+a],K) for t in grid]);p=np.array([self.value(np.array([t-a+m/2,t+a+1.5*m]),np.array([m+2*a,m-2*a]),1).sum() for t in grid]);amp=lambda w:2*np.fft.rfft(w-w.mean())[1].real/N
   res.append(amp(w)-amp(p));print('profile',m,a,amp(w),amp(p),flush=True)
  z=np.array([.05,.1]);fit=np.linalg.solve(np.stack([z*z,z**4],1),np.array(res[1:3])/2);print('fit',m,fit,self.bs,flush=True);self.fit=fit
 def value(self,x,d,L):
  y=x+d;v=np.exp(self.spl[0](d));z=d-self.m;b2,b4=self.bs
  for i in range(1,3):v+=.5*L*self.sign[i-1]*np.exp(self.spl[i](d))*(np.cos(i*TW*x)+np.cos(i*TW*y))
  return v+L*self.mix*(b2*z*z+b4*z**4)*np.cos(TW*(x+d/2))
 def deriv(self,x,d,L):
  if min(d)<self.lo or max(d)>self.hi:raise ValueError('spacing')
  y=x+d;v=self.spl[0];a=np.exp(v(d));b=v(d,1);g1=-a*b;g2=-g1;h11=a*(v(d,2)+b*b);h22=h11.copy();h12=-h11.copy()
  for i in range(1,3):
   v=self.spl[i];k=i*TW;a=L*self.sign[i-1]*np.exp(v(d));b=v(d,1);c=a*(v(d,2)+b*b);b=a*b;cx=np.cos(k*x);cy=np.cos(k*y);sx=k*np.sin(k*x);sy=k*np.sin(k*y)
   g1-=.5*(b*(cx+cy)+a*sx);g2+=.5*(b*(cx+cy)-a*sy);h11+=.5*c*(cx+cy)+b*sx-.5*a*k*k*cx;h22+=.5*c*(cx+cy)-b*sy-.5*a*k*k*cy;h12+=-.5*c*(cx+cy)+.5*b*(sy-sx)
  z=d-self.m;b2,b4=self.bs;B=L*self.mix*(b2*z*z+b4*z**4);D=L*self.mix*(2*b2*z+4*b4*z**3);E=L*self.mix*(2*b2+12*b4*z*z);c=np.cos(TW*(x+d/2));s=np.sin(TW*(x+d/2));p=np.pi
  g1+=-D*c-p*B*s;g2+=D*c-p*B*s;h11+=(E-p*p*B)*c+2*p*D*s;h22+=(E-p*p*B)*c-2*p*D*s;h12+=(-E-p*p*B)*c
  return g1,g2,h11,h22,h12
class Orbit:
 def __init__(self,m,p,q,j):
  self.q=q;self.rho=p/q;self.m=m;h=q//2
  if j==0 or q%2:ph=j/2;idx=np.arange(1,h+1 if q%2 else h);rev=q-idx
  else:ph=p/(2*q);idx=np.arange(h);rev=q-idx-1
  n=len(idx);self.P=coo_matrix((np.r_[np.ones(n),-np.ones(n)],(np.r_[idx,rev],np.r_[np.arange(n),np.arange(n)])),shape=(q,n)).tocsr();self.v=np.zeros(n);self.x=np.arange(q)*p%q/q+ph;self.ids=np.arange(q)
 def obs(self,model,L,v):
  U=self.P@v;x=self.x+U;d=self.m+self.rho+np.roll(U,-1)-U;g1,g2,A,B,b=model.deriv(x,d,L);return g1+np.roll(g2,1),A+np.roll(B,1),b,A,B,d,x
 def move(self,model,L):
  v=self.v.copy();q=self.q;i=self.ids;P=self.P
  for it in range(50):
   g,diag,b,*_=self.obs(model,L,v);f=P.T@g;err=max(abs(f))
   if err<2e-16:break
   H=coo_matrix((np.r_[diag,b,b],(np.r_[i,i,(i+1)%q],np.r_[i,(i+1)%q,i])),shape=(q,q)).tocsr();step=spsolve(P.T@H@P,-f)
   for j in range(25):
    w=v+step*2.**(-j)
    try:en=max(abs(P.T@self.obs(model,L,w)[0]))
    except ValueError:continue
    if en<err:break
   else:raise ValueError(('damping',q,L,err))
   v=w
  else:raise ValueError(('iterations',q,L,err))
  self.v=v;g,diag,b,A,B,d,x=self.obs(model,L,v)
  if max(abs(g))>1e-13 or max(b)>=0:raise ValueError(('invalid',q,L,max(abs(g)),max(b)))
  scale=np.median(-b);M=np.eye(2,dtype=np.longdouble)
  for l,r,k in zip(A.astype(np.longdouble),B.astype(np.longdouble),b.astype(np.longdouble)):
   J=np.array([[-l/k,-scale/k],[(k-r*l/k)/scale,-r/k]],dtype=np.longdouble);M=J@M
  order=np.argsort(self.x%1);xx=self.x[order]%1+(self.P@v)[order];gap=min(np.diff(np.r_[xx,xx[0]+1]))
  return float((2-np.trace(M))/4),max(abs(g)),min(d),max(d),gap,np.sum(model.value(x,d,L),dtype=np.longdouble)
def crossing(model,mix):
 model.mix=mix;m=model.m;p,q=m,m*m+1;P,Q=q,m*q+p;orbs=[Orbit(m,a,b,j) for a,b in [(p,q),(P,Q)] for j in range(2)]
 def vals(L):return [o.move(model,L) for o in orbs]
 def f(L):
  v=vals(L);return max(v[2][0],v[3][0])-max(v[0][0],v[1][0])
 old=None;last=0
 for L in np.linspace(0,1.5,61 if m==10 else 151):
  v=vals(L);r=max(v[0][0],v[1][0]);g=max(v[2][0],v[3][0])-r
  if old is not None and old*g<0 and r>.02:
   root=brentq(f,last,L,xtol=2e-12);v=vals(root);eps=1e-5;vm=vals(root-eps);vp=vals(root+eps);delta=(max(vp[2][0],vp[3][0])-max(vm[2][0],vm[3][0]))/(max(vp[0][0],vp[1][0])-max(vm[0][0],vm[1][0]));wq=abs(v[0][-1]-v[1][-1]);wQ=abs(v[2][-1]-v[3][-1]);print('CROSS',m,mix,root,[z[0] for z in v],delta,float(wq),float(wQ),max(z[1] for z in v),min(z[2] for z in v),max(z[3] for z in v),min(z[4] for z in v),flush=True);return
  old=g;last=L
 print('NO CROSS',m,mix,flush=True)
if __name__=='__main__':
 print(np.__version__,scipy.__version__,flush=True)
 for m in map(int,sys.argv[1:] or range(4,11)):
  try:
   model=Model(m,KS[m-4]);
   for mix in [0,1]:
    try:crossing(model,mix)
    except Exception as e:print('FAIL',m,mix,repr(e),flush=True)
  except Exception as e:print('FAIL MODEL',m,repr(e),flush=True)
