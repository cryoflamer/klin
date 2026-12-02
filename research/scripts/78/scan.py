import numpy as np
from numba import njit
from scipy.optimize import root
@njit
def step(z,k,kind):
 p,y=z
 if kind==0:
  if 1+2*p<=0:return np.full(2,np.nan),np.full((2,2),np.nan)
  x=2*p/(1+np.sqrt(1+2*p)); t=x+y;u=k*(t+t*t/2)-p
  if 1+2*u<=0:return np.full(2,np.nan),np.full((2,2),np.nan)
  X=2*u/(1+np.sqrt(1+2*u)); a=k*(1+t)/(1+x)-1;b=k*(1+t);c=1/(1+X);d=1/(1+x)
 else:
  if abs(p)>=1:return np.full(2,np.nan),np.full((2,2),np.nan)
  x=np.arcsin(p);u=k*np.sin(x+y)-p
  if abs(u)>=1:return np.full(2,np.nan),np.full((2,2),np.nan)
  X=np.arcsin(u);d=1/np.sqrt(1-p*p);c=1/np.sqrt(1-u*u);b=k*np.cos(x+y);a=b*d-1
 return np.array([u,X-x-y]),np.array([[a,b],[c*a-d,c*b-1]])
@njit
def it(z,k,n,kind):
 J=np.eye(2)
 for i in range(n):
  z,M=step(z,k,kind);J=M@J
  if not np.isfinite(z[0]):break
 return z,J
@njit
def orbit(z,k,n,kind):
 out=np.empty((n,2))
 for i in range(n):out[i]=z;z,_=step(z,k,kind)
 return out
if __name__=='__main__':
 for kind in [0,1]:
  for k in [.25,.35,.45,.55,.65,.8,1.1,1.25,1.4,1.5,1.6,1.7]:
   for n in [3,4,5,6,7,8]:
    found=[]
    for x in np.linspace(-.22,.22,7):
     for y in np.linspace(-.4,.4,7):
      def fun(z):
       w,J=it(z,k,n,kind);return w-z,J-np.eye(2)
      a=root(fun,[x,y],jac=True,tol=1e-9);z=a.x;w,J=it(z,k,n,kind)
      if not np.isfinite(w).all() or np.linalg.norm(w-z)>1e-10 or np.linalg.norm(z)<1e-5:continue
      o=orbit(z,k,n,kind)
      if min(np.linalg.norm(o[1:]-z,axis=1))<1e-5 or any(np.min(np.linalg.norm(o-v,axis=1))<1e-5 for v in found):continue
      found.append(z);tr=np.trace(J)
      if abs(tr)<2:print(kind,k,n,z,tr,'rot',np.arccos(tr/2)/(2*np.pi),flush=True)
