import numpy as np
from scipy.optimize import root,brentq
from numba import njit
@njit
def step(z,k):
 p,y=z
 if p<=-.5:return np.full(2,np.nan),np.full((2,2),np.nan)
 x=np.sqrt(1+2*p)-1;t=x+y;u=k*(t+t*t/2)-p
 if u<=-.5:return np.full(2,np.nan),np.full((2,2),np.nan)
 X=np.sqrt(1+2*u)-1;a=k*(1+t)/(1+x)-1;b=k*(1+t);c=1/(1+X);d=1/(1+x)
 return np.array([u,X-t]),np.array([[a,b],[c*a-d,c*b-1]])
@njit
def it(z,k,n):
 J=np.eye(2)
 for i in range(n):
  z,M=step(z,k);J=M@J
  if not np.isfinite(z[0]):break
 return z,J
@njit
def orbit(z,k,n):
 o=np.empty((n,2))
 for i in range(n):o[i]=z;z,_=step(z,k)
 return o
@njit
def fre(z,k,n,N,C,c):
 a=C@(z-c);ang=np.arctan2(a[1],a[0]);total=0.;rr=np.linalg.norm(a);lo=rr;hi=rr
 for j in range(N):
  for _ in range(n):z,_=step(z,k)
  if not np.isfinite(z[0]):return np.nan,np.nan
  a=C@(z-c);aa=np.arctan2(a[1],a[0]);total+=(aa-ang+np.pi)%(2*np.pi)-np.pi;ang=aa;rr=np.linalg.norm(a);lo=min(lo,rr);hi=max(hi,rr)
 return total/(2*np.pi*N),hi/lo

def parent(k,n):
 if n==1:z=np.zeros(2)
 else:
  def g(z):w,J=it(z,k,n);return w-z,J-np.eye(2)
  z=root(g,[-.4574,0],jac=True,tol=1e-11).x
 w,J=it(z,k,n);assert np.linalg.norm(w-z)<1e-10 and abs(np.trace(J))<2
 G=np.array([[-J[1,0],(J[0,0]-J[1,1])/2],[(J[0,0]-J[1,1])/2,J[0,1]]]);G*=np.sign(G[0,0]);C=np.linalg.cholesky(G/np.sqrt(np.linalg.det(G))).T
 return z,J,C
if __name__=='__main__':
 for n,ks in [(7,[.898,.9,.901,.902,.9025,.903]),(1,[.24,.25,.26,.27,.28,.29,.3,.32,.34])]:
  for k in ks:
   try:z,J,C=parent(k,n)
   except:continue
   print('parent',n,k,z,np.arccos(np.trace(J)/2)/(2*np.pi),flush=True)
   for r in np.geomspace(.0001,.2 if n==1 else .02,18):
    w,s=fre(z+np.linalg.solve(C,[r,0]),k,n,2048,C,z)
    print('%.6g %.8f %.3f'%(r,w,s),end='; ')
   print(flush=True)
