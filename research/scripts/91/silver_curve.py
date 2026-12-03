from silver_scan import *
from scipy.linalg import solve
from scipy.optimize import brentq
omega=np.sqrt(2)-1
def mapv(z,k):
 p,y=z.T;x=np.sqrt(1+2*p)-1;t=x+y;u=k*(t+t*t/2)-p;X=np.sqrt(1+2*u)-1;b=k*(1+t);a=b/(1+x)-1;d=1/(1+x);c=1/(1+X)
 return np.stack([u,X-t],1),a,b,c*a-d,c*b-1
def interp(Z,t):
 N=len(Z);m=np.fft.fftfreq(N)*N;return (np.exp(2j*np.pi*np.outer(t,m))@np.fft.fft(Z,axis=0)/N).real
def curve(k,N,seed=None):
 _,_,C=parent(k,1);Ci=np.linalg.inv(C);t=np.arange(N)/N;m=np.fft.fftfreq(N)*N;shift=np.fft.ifft(np.exp(-2j*np.pi*m*omega)[:,None]*np.fft.fft(np.eye(N),axis=0),axis=0).real
 if seed is None:
  r=brentq(lambda r:measure(Ci@[r,0.],k,8192,C)[0]+omega,.01,.4);Z=(np.stack([np.cos(2*np.pi*t),np.sin(2*np.pi*t)],1)*r)@Ci.T
 else: Z=interp(seed,t)
 ref=Z.copy();tan=np.fft.ifft((2j*np.pi*m)[:,None]*np.fft.fft(ref,axis=0),axis=0).real;tan/=np.linalg.norm(tan);normal=np.stack([-tan[:,1],tan[:,0]],1);lam=0.
 for i in range(15):
  W,a,b,c,d=mapv(Z,k);res=np.r_[(W-shift@Z+lam*normal).T.ravel(),np.sum((Z-ref)*tan)]
  if np.linalg.norm(res,np.inf)<2e-13:break
  J=np.block([[np.diag(a)-shift,np.diag(b),normal[:,0,None]],[np.diag(c),np.diag(d)-shift,normal[:,1,None]],[tan[:,0][None,:],tan[:,1][None,:],np.zeros((1,1))]])
  dx=solve(J,-res);Z+=dx[:-1].reshape(2,N).T;lam+=dx[-1]
 else:raise RuntimeError('Newton')
 test=(np.arange(8*N)+.37)/(8*N);p=interp(Z,test);W,*_=mapv(p,k);err=np.max(abs(W-interp(Z,test-omega)));pp,yy=p.T;c=(1-np.sqrt(1+4*k))/2;alpha=np.arccos(c)/2;ds=2/(2-c);r=np.sqrt(1+2*pp);d=ds*r*r;tau=-ds*r*yy*np.tan(alpha);height=1-(d*d+tau*tau)/(2*d);v=-np.sqrt(ds)*np.sin(alpha)*(r+yy);ok=np.array([physical(z,k) for z in p]);area=.5*abs(np.sum(pp*np.roll(yy,-1)-yy*np.roll(pp,-1)));print('curve',k,N,'err',err,'lam',lam,'area',area,'height min',height.min(),'max vx',v.max(),'physical fraction',ok.mean(),flush=True);return Z
if __name__=='__main__':
 z=curve(.14,65);z=curve(.14,129,z)
 for k in [.1395,.139,.138,.137,.136,.135,.134,.133,.132,.131,.13,.129,.128,.127,.126,.125]:
  try:z=curve(k,129,z)
  except Exception as e:print('fail',k,e,flush=True);break
