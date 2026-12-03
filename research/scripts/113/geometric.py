import numpy as np
import scipy
from scipy.linalg import null_space, solve, eigvalsh
from scipy.interpolate import CubicSpline
from two import KS,TW
class Cell:
 def __init__(self,m,K,b=1):
  self.m=m;self.K=K;self.b=b;self.q=m*b;self.j=np.arange(self.q);self.base=self.j/m;self.freq=np.fft.fftfreq(self.q)*TW
  I=np.eye(self.q);self.H0=2*I-np.roll(I,1,axis=0)-np.roll(I,-1,axis=0);self.u=np.zeros(self.q)
 def obs(self,u,k):
  x=self.base+u;dx=1/self.m+np.roll(u,-1)-u;W=np.sum(dx**2/2+k/TW**2*(1-np.cos(TW*x)));g=self.H0@u+k/TW*np.sin(TW*x);H=self.H0+np.diag(k*np.cos(TW*x));return W,g,H,dx
 def root(self,t,k):
  t=np.array(t);s=self.m*(np.arange(self.b)+.5)+t;ang=(s[:,None,None]-self.j[None,:,None])*self.freq[None,None,:];C=np.cos(ang).mean(axis=2);Cp=-(np.sin(ang)*self.freq).mean(axis=2);rhs=-t/self.m;Z=null_space(C);P=C.T@np.linalg.inv(C@C.T);u=P@rhs+Z@(Z.T@self.u)
  for i in range(60):
   W,g,H,dx=self.obs(u,k);f=Z.T@g;err=max(abs(f))
   if err<3e-15:break
   step=Z@solve(Z.T@H@Z,-f,assume_a='sym')
   for j in range(25):
    w=u+step*2.**(-j)
    if max(abs(Z.T@self.obs(w,k)[1]))<err:break
   else:raise ValueError(('damp',self.m,t,k,err))
   u=w
  else:raise ValueError('iterations')
  self.u=u;mu=P.T@g;F=mu*(-1/self.m-Cp@u)
  return W,F,eigvalsh(Z.T@H@Z)[0],err,min(dx),max(abs(C@u-rhs))
 def init(self):
  for k in np.linspace(0,self.K,101):self.root(np.zeros(self.b),k)
def profile(m,K,N=64):
 c=Cell(m,K);c.init();w=np.array([c.root([t],K)[0] for t in np.arange(N)/N]);a=np.fft.rfft(w-w.mean())/N*2;return w.mean(),a[1:5].real*np.array([(-1)**m,1,(-1)**m,1])
def run(m,K,N):
 qs=np.arange(m-1,m+7);data=[profile(q,K,N) for q in [*qs,32]];V=CubicSpline(qs,np.log([x[0]-data[-1][0] for x in data[:-1]]));A=[CubicSpline(qs,np.log([abs(x[1][j]) for x in data[:-1]])) for j in range(2)]
 def model(c,a,n):
  d=np.array([m+2*a,m-2*a]);x=c-a+m/2;y=c+a+m/2;v=np.exp(V(d)).sum()+2*data[-1][0]
  for j in range(n):v+=.5*np.sign(data[m-(m-1)][1][j])*np.exp(A[j](d)).sum()*(np.cos(TW*(j+1)*x)+np.cos(TW*(j+1)*y))
  return v
 cell=Cell(m,K,2);cell.init();grid=np.arange(N)/N
 for a in [0,.025,.05,.1,.15,.2,.25]:
  vals=[cell.root([c-a,c+a],K) for c in grid];w=np.array([v[0] for v in vals]);w0=w.mean();amp=np.fft.rfft(w-w0)*2/N;models=[np.array([model(c,a,n) for c in grid]) for n in [1,2]];md=[np.fft.rfft(z-z.mean())*2/N for z in models];F=np.array([v[1].sum() for v in vals]);cf=np.fft.rfft(F)*2/N;err=np.max(abs(cf[1:5]-1j*TW*np.arange(1,5)*amp[1:5]));s0=cell.root([-a,a],K)[0];s1=cell.root([1-a,1+a],K)[0]
  if a==0:ref0=w0;refmod=models[0].mean();diag=max(abs(w-models[1]));refamp=amp[1].real
  print(m,N,a,'delta_mean',w0-ref0,'model_mean',models[0].mean()-refmod,'amp1',amp[1].real,'model_amp1',md[0][1].real,'amp2',amp[2].real,'model_amp2',md[1][2].real,'imag',max(abs(amp[1:3].imag)),'res',max(v[3] for v in vals),'eig',min(v[2] for v in vals),'dx',min(v[4] for v in vals),'period',abs(s1-s0),'env',err,'constraint',max(v[5] for v in vals),'diag',diag,flush=True)
if __name__=='__main__':
 import sys
 print(np.__version__,scipy.__version__)
 for m in map(int,sys.argv[2:] or range(4,11)):run(m,KS[m-4],int(sys.argv[1]))
