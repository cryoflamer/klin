import numpy as np
from numba import njit
from scipy.optimize import root
@njit
def step(z,k):
 p,y=z
 if abs(p)>=1:return np.full(2,np.nan),np.full((2,2),np.nan)
 t=np.arcsin(p)+y;u=k*np.sin(t)-p
 if abs(u)>=1:return np.full(2,np.nan),np.full((2,2),np.nan)
 X=np.arcsin(u); b=k*np.cos(t);r=1/np.sqrt(1-p*p);s=1/np.sqrt(1-u*u);a=b*r-1
 return np.array([u,X-t]),np.array([[a,b],[s*a-r,s*b-1]])
@njit
def it(z,k,n):
 M=np.eye(2)
 for j in range(n):
  z,J=step(z,k);M=J@M
 return z,M
@njit
def physical(z,k):
 p,y=z;t=np.arcsin(p)+y;Q=np.sqrt(1-p*p);V=np.array([-np.cos(t),-np.sin(t)]);N=np.array([-V[1],V[0]]);w=np.array([-k,0.])+p*N-Q*V;h=1-w@w;B=w@V
 if h<=0:return False
 L=-B+np.sqrt(B*B+h)
 return 0<L<2*Q
@njit
def freq(z,k,C,cen,N):
 v=C@(z-cen);th=np.arctan2(v[1],v[0]);s=0.;r=np.linalg.norm(v);lo=r;hi=r
 for j in range(N):
  for i in range(5):
   if not physical(z,k):return np.nan,np.nan
   z,_=step(z,k)
   if not np.isfinite(z[0]):return np.nan,np.nan
  v=C@(z-cen);a=np.arctan2(v[1],v[0]);s+=(a-th+np.pi)%(2*np.pi)-np.pi;th=a;r=np.linalg.norm(v);lo=min(lo,r);hi=max(hi,r)
 return s/(2*np.pi*N),hi/lo

def parent(k,seed=np.array([.74570416,-.64274621])):
 def fn(z):w,J=it(z,k,5);return w-z,J-np.eye(2)
 z=root(fn,seed,jac=True,tol=1e-11).x;w,J=it(z,k,5);assert np.linalg.norm(w-z)<1e-10 and abs(np.trace(J))<2
 G=np.array([[-J[1,0],(J[0,0]-J[1,1])/2],[(J[0,0]-J[1,1])/2,J[0,1]]]);G*=np.sign(G[0,0]);C=np.linalg.cholesky(G/np.sqrt(np.linalg.det(G))).T;return z,J,C
if __name__=='__main__':
 seed=np.array([.74570416,-.64274621]);omega=2/(4+np.sqrt(20))
 for k in np.arange(1.4875,1.4599,-.0005):
  try:z,J,C=parent(k,seed);seed=z
  except:continue
  lin=np.arccos(np.trace(J)/2)/(2*np.pi); vals=[]
  for r in np.geomspace(.0002,.035,22):
   w,s=freq(z+np.linalg.solve(C,[r,0]),k,C,z,2048)
   if np.isfinite(w):vals.append((float(r),float(w),float(s)))
  print(k,lin,[(round(r,6),round(w,7),round(s,3)) for r,w,s in vals if abs(w+omega)<.035],flush=True)
