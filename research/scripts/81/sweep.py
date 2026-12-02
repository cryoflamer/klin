import numpy as np
from scipy.fft import fft,ifft,next_fast_len,fftfreq
from scipy.optimize import root
import scipy

def step(z,k):
 p,y=z;x=np.arcsin(p);t=x+y;u=k*np.sin(t)-p;X=np.arcsin(u);a=k*np.cos(t)/np.sqrt(1-p*p)-1;b=k*np.cos(t);c=1/np.sqrt(1-u*u);d=1/np.sqrt(1-p*p)
 return np.array([u,X-t]),np.array([[a,b],[c*a-d,c*b-1]])
def it(z,k,n):
 J=np.eye(2)
 for _ in range(n):z,M=step(z,k);J=M@J
 return z,J
def geom(k):
 def fun(z):w,J=it(z,k,5);return w-z,J-np.eye(2)
 z=root(fun,[.74570416,-.64274621],jac=True,tol=1e-11).x;w,J=it(z,k,5);assert np.linalg.norm(w-z)<1e-12
 L=np.array([[1,0],[1/np.sqrt(1-z[0]**2),1]]);J=L@J@np.linalg.inv(L);c=np.trace(J)/2;G=np.array([[-J[1,0],(J[0,0]-J[1,1])/2],[(J[0,0]-J[1,1])/2,J[0,1]]])/np.sqrt(1-c*c)
 if G[0,0]<0:G=-G
 G/=np.sqrt(np.linalg.det(G));return z[0],np.arcsin(z[0])+z[1],G,c

def run(k,h,T=32,box=1.25,ext=0,nstates=2):
 P0,t0,G,c=geom(k);N=2*next_fast_len(int(np.ceil(box/h)));P=(np.arange(N)-N//2)*h
 t=2*np.pi*fftfreq(N);v=np.clip(P,-1,1);B=2*(v*np.arcsin(v)+np.sqrt(np.maximum(0,1-v*v))-1)+np.pi*np.maximum(abs(P)-1,0)+ext*np.maximum(abs(P)-1,0)**2
 b=np.exp(1j*B/h);a=np.exp(1j*k*(1-np.cos(t))/h);ix=(-np.arange(N))%N
 def U(w):return b[:,None]*ifft(a[:,None]*fft(w[ix],axis=0),axis=0)
 l=np.sqrt(G[1,1]);u=(P-P0)/(l*np.sqrt(h));chirp=-G[0,1]/G[1,1];phase=np.exp(1j*(t0*(P-P0)+chirp*(P-P0)**2/2)/h);w0=np.exp(-u*u/2)*phase;w0/=np.linalg.norm(w0);w=[w0];prev=np.zeros_like(w0)
 for j in range(1,nstates):new=np.sqrt(2/j)*u*w[-1]-np.sqrt((j-1)/j)*prev;prev=w[-1];w.append(new)
 W=np.stack(w,axis=1);assert np.max(abs(W.conj().T@W-np.eye(nstates)))<1e-10
 V=W.copy();ac=np.empty((T+1,nstates),complex);ac[0]=1;normerr=0
 for j in range(1,T+1):
  for _ in range(5):V=U(V)
  ac[j]=np.sum(W.conj()*V,axis=0);normerr=max(normerr,max(abs(np.sum(abs(V)**2,axis=0)-1)))
  if j==1:e=np.linalg.norm(V-W*ac[j],axis=0);one=np.abs(ac[j])**2
 win=ac*(1-np.arange(T+1)[:,None]/(T+1));spec=np.fft.fft(np.r_[win,np.conj(win[1:][::-1])],axis=0).real/(2*T+1)
 assert spec.min()>-1e-10
 peak=spec.max(axis=0);ipr=np.sum(spec**2,axis=0);mean=np.mean(abs(ac[1:])**2,axis=0)
 print('case',k,h,'N',N,'ext',ext,'T',T,'trace',2*c,'normerr',normerr,'one',one,'mean',mean,'ipr',ipr,'peak',peak,'e',e,flush=True)
 return ac,spec
if __name__=='__main__':
 print(np.__version__,scipy.__version__,flush=True)
 Jref=.0002754011086084264/(2*np.pi);ratios=[.5,.65,.8,.9,.95,1.,1.05,1.1,1.2,1.35,1.5,1.75,2.,2.25,2.5,3.]
 for k in [1.49746,1.497]:
  for r in ratios:run(k,r*Jref,T=32,nstates=2)
