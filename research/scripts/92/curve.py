from scan import *
from scipy.linalg import solve
from scipy.optimize import brentq
import sys
omega=np.sqrt(2)-1

def mapv(z,k):
 a=np.broadcast_to(np.eye(2),(len(z),2,2)).copy()
 margin=1.; flight=2.
 for j in range(5):
  p,y=z.T;t=np.arcsin(p)+y;u=k*np.sin(t)-p;X=np.arcsin(u);b=k*np.cos(t);r=1/np.sqrt(1-p*p);s=1/np.sqrt(1-u*u);aa=b*r-1
  M=np.array([[aa,b],[s*aa-r,s*b-1]]).transpose(2,0,1);a=M@a
  Q=np.sqrt(1-p*p);V=np.stack([-np.cos(t),-np.sin(t)],1);N=np.stack([-V[:,1],V[:,0]],1);w=np.array([-k,0])+p[:,None]*N-Q[:,None]*V;h=1-np.sum(w*w,axis=1);B=np.sum(w*V,axis=1);L=-B+np.sqrt(np.maximum(0,B*B+h));margin=min(margin,h.min());flight=min(flight,(2*Q-L).min(),L.min());z=np.stack([u,X-t],1)
 return z,a,margin,flight

def interp(Z,t):
 N=len(Z);m=np.fft.fftfreq(N)*N;return (np.exp(2j*np.pi*np.outer(t,m))@np.fft.fft(Z,axis=0)/N).real

def curve(k,N,seed=None):
 cen,J,C=parent(k);Ci=np.linalg.inv(C);t=np.arange(N)/N;m=np.fft.fftfreq(N)*N;shift=np.fft.ifft(np.exp(-2j*np.pi*m*omega)[:,None]*np.fft.fft(np.eye(N),axis=0),axis=0).real
 if seed is None:
  r=brentq(lambda r:freq(cen+Ci@[r,0.],k,C,cen,4096)[0]+omega,.0001,.004);Z=cen+(np.stack([np.cos(2*np.pi*t),np.sin(2*np.pi*t)],1)*r)@Ci.T
 else: Z=interp(seed,t)
 ref=Z.copy();tan=np.fft.ifft((2j*np.pi*m)[:,None]*np.fft.fft(ref,axis=0),axis=0).real;tan/=np.linalg.norm(tan);normal=np.stack([-tan[:,1],tan[:,0]],1);lam=0.
 for i in range(20):
  W,A,*_=mapv(Z,k);res=np.r_[(W-shift@Z+lam*normal).T.ravel(),np.sum((Z-ref)*tan)]
  if np.linalg.norm(res,np.inf)<3e-14:break
  J=np.block([[np.diag(A[:,0,0])-shift,np.diag(A[:,0,1]),normal[:,0,None]],[np.diag(A[:,1,0]),np.diag(A[:,1,1])-shift,normal[:,1,None]],[tan[:,0][None,:],tan[:,1][None,:],np.zeros((1,1))]])
  dx=solve(J,-res);Z+=dx[:-1].reshape(2,N).T;lam+=dx[-1]
 else:raise RuntimeError('Newton')
 test=(np.arange(8*N)+.37)/(8*N);p=interp(Z,test);W,_,h,L=mapv(p,k);err=np.max(abs(W-interp(Z,test-omega)));der=np.fft.ifft((2j*np.pi*m)[:,None]*np.fft.fft(Z,axis=0),axis=0).real;S=abs(np.mean(Z[:,0]*der[:,1]));print('curve',k,N,'err',err,'lam',lam,'area',S,'h',h,'flight',L,flush=True);return Z
if __name__=='__main__':
 z=curve(1.4979,65);z=curve(1.4979,129,z)
 for k in np.arange(1.49795,1.50001,.00005):
  try:z=curve(k,129,z);np.save('curve'+format(k,'.8f')+'.npy',z)
  except Exception as e:print('fail',k,e,flush=True);break
