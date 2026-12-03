import numpy as np
from scipy.linalg import null_space, solve, eigvalsh
from scipy.interpolate import CubicSpline
import scipy
TW=2*np.pi
KS=[.804725446277794,.721016128065553,.647356321036747,.584791177298598,.532152919285599,.487794620108218,.450173079046931]
class Cell:
 def __init__(self,q,K,b=1):
  self.q=q;self.K=K;self.b=b;self.n=q*b;self.base=np.arange(self.n)/q
  self.C=np.kron(np.eye(b),np.ones((1,q)));self.Z=null_space(self.C);self.P=self.C.T/q
  I=np.eye(self.n);self.H0=2*I-np.roll(I,1,axis=0)-np.roll(I,-1,axis=0);self.v=np.zeros(self.n-b)
 def obs(self,t,k,v):
  u=-self.P@t+self.Z@v;x=self.base+u;dx=1/self.q+np.roll(u,-1)-u
  W=np.sum(dx**2/2+k/TW**2*(1-np.cos(TW*x)));g=self.H0@u+k/TW*np.sin(TW*x);H=self.H0+np.diag(k*np.cos(TW*x))
  return W,g,H,x,dx
 def root(self,t,k):
  v=self.v.copy()
  for _ in range(50):
   W,g,H,x,dx=self.obs(t,k,v);f=self.Z.T@g;err=max(abs(f))
   if err<3e-15:break
   step=solve(self.Z.T@H@self.Z,-f,assume_a='sym')
   for j in range(25):
    w=v+step*2.**(-j)
    if max(abs(self.Z.T@self.obs(t,k,w)[1]))<err:break
   else:raise RuntimeError(('damp',self.q,t,k,err))
   v=w
  else:raise RuntimeError('iterations')
  self.v=v
  A=self.Z.T@H@self.Z;B=self.Z.T@H@self.P;D=self.P.T@H@self.P-B.T@solve(A,B,assume_a='sym')
  return W,-self.P.T@g,D,eigvalsh(A)[0],err,min(dx)
 def init(self):
  for k in np.linspace(0,self.K,101):self.root(np.zeros(self.b),k)

def profile(q,K,N=64):
 c=Cell(q,K);c.init();w=np.array([c.root(np.array([t]),K)[0] for t in np.arange(N)/N]);a=np.fft.rfft(w)/N*2;return w.mean(),a[1:3].real*np.array([(-1)**q,1])

def run(m,K,N):
 qs=np.arange(m-1,m+7);data=[profile(q,K) for q in [*qs,32]];V=CubicSpline(qs,np.log([x[0]-data[-1][0] for x in data[:-1]]));A=[CubicSpline(qs,np.log([abs(x[1][j]) for x in data[:-1]])) for j in range(2)]
 def model(c,a,n):
  d=np.array([m+2*a,m-2*a]);x=c-a+m/2;y=c+a+m/2;v=np.exp(V(d)).sum()+2*data[-1][0]
  for j in range(n):v+=.5*np.exp(A[j](d)).sum()*(np.cos(TW*(j+1)*x)+np.cos(TW*(j+1)*y))
  return v
 cell=Cell(m,K,2);cell.init();grid=np.arange(N)/N
 ref=np.array([cell.root(np.array([c,c]),K)[0] for c in grid])
 for a in [0,.025,.05,.1,.15,.2,.25]:
  vals=[cell.root(np.array([c-a,c+a]),K) for c in grid];w=np.array([v[0] for v in vals]);w0=w.mean();amp=np.fft.rfft(w-w0)*2/N;models=[np.array([model(c,a,n) for c in grid]) for n in [1,2]];md=[np.fft.rfft(z-z.mean())*2/N for z in models]
  if a==0:ref0=w0;refmod=models[0].mean();diag=max(abs(w-ref));hess=np.mean([np.array([-1,1])@v[2]@np.array([-1,1]) for v in vals]);hmod=8*np.exp(V(m))*(V(m,2)+V(m,1)**2)
  print(m,N,a,'delta_mean',w0-ref0,'model_mean',models[0].mean()-refmod,'amp1',amp[1].real,'model_amp1',md[0][1].real,'amp2',amp[2].real,'model_amp2',md[1][2].real,'imag',max(abs(amp[1:3].imag)),'res',max(v[4] for v in vals),'eig',min(v[3] for v in vals),'dx',min(v[5] for v in vals),'diag',diag,'hess',hess,'hmod',hmod,flush=True)
if __name__=='__main__':
 import sys
 print(np.__version__,scipy.__version__)
 for m in map(int,sys.argv[2:] or range(4,11)):run(m,KS[m-4],int(sys.argv[1]))
