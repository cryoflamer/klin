from search import *
from scipy.linalg import solve
from scipy.optimize import brentq
import sys
omega=2/(4+np.sqrt(20))
def mapv(z,k):
 p,y=z.T;x=np.sqrt(1+2*p)-1;t=x+y;u=k*(t+t*t/2)-p;X=np.sqrt(1+2*u)-1;b=k*(1+t);a=b/(1+x)-1;d=1/(1+x);c=1/(1+X)
 return np.stack([u,X-t],1),a,b,c*a-d,c*b-1
def interp(Z,t):
 N=len(Z);m=np.fft.fftfreq(N)*N;return (np.exp(2j*np.pi*np.outer(t,m))@np.fft.fft(Z,axis=0)/N).real
def curve(k,N,seed):
 t=np.arange(N)/N;m=np.fft.fftfreq(N)*N;shift=np.fft.ifft(np.exp(-2j*np.pi*m*omega)[:,None]*np.fft.fft(np.eye(N),axis=0),axis=0).real
 Z=interp(seed,t);ref=Z.copy();tan=np.fft.ifft((2j*np.pi*m)[:,None]*np.fft.fft(ref,axis=0),axis=0).real;tan/=np.linalg.norm(tan);normal=np.stack([-tan[:,1],tan[:,0]],1);lam=0.
 for i in range(20):
  W,a,b,c,d=mapv(Z,k);res=np.r_[(W-shift@Z+lam*normal).T.ravel(),np.sum((Z-ref)*tan)]
  if np.linalg.norm(res,np.inf)<2e-13:break
  J=np.block([[np.diag(a)-shift,np.diag(b),normal[:,0,None]],[np.diag(c),np.diag(d)-shift,normal[:,1,None]],[tan[:,0][None,:],tan[:,1][None,:],np.zeros((1,1))]])
  dx=solve(J,-res);Z+=dx[:-1].reshape(2,N).T;lam+=dx[-1]
 else:raise RuntimeError('Newton')
 test=(np.arange(8*N)+.37)/(8*N);p=interp(Z,test);W,*_=mapv(p,k);err=np.max(abs(W-interp(Z,test-omega)));mm=np.array([margins(z,k) for z in p]);der=np.fft.ifft((2j*np.pi*m)[:,None]*np.fft.fft(Z,axis=0),axis=0).real;S=abs(np.mean(Z[:,0]*der[:,1]));print('CURVE',k,N,err,lam,S,*mm.min(axis=0),np.mean(np.min(mm,axis=1)>0),flush=True);return Z
if __name__=='__main__':
 k=1.09;cen=np.zeros(2);_,J,*_=it(cen,k,1);C=metric(J);Ci=np.linalg.inv(C);r=brentq(lambda r:freq(Ci@[r,0],k,1,8192,C,cen)[0]+omega,.002,.2);print('radius',r,flush=True)
 Z=Ci@[r,0];pts=[]
 for i in range(4096):pts.append(Z);Z,_=step(Z,k)
 th=(-omega*np.arange(len(pts)))%1;m=np.arange(-32,33);coef=np.linalg.lstsq(np.exp(2j*np.pi*np.outer(th,m)),pts,rcond=None)[0];Z=(np.exp(2j*np.pi*np.outer(np.arange(65)/65,m))@coef).real
 Z=curve(k,65,Z);Z=curve(k,129,Z);np.save('c%.6f.npy'%k,Z)
 for k in np.arange(1.092,1.301,.002):
  try:Z=curve(k,129,Z);np.save('c%.6f.npy'%k,Z)
  except Exception as e:print('FAIL',k,e,flush=True);break
