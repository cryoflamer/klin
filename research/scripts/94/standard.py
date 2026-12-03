import numpy as np
from scipy.linalg import solve_banded
from numba import njit
from scipy.optimize import brentq
import sys

def geom(p,q,kind):
 h=q//2
 if kind==0 or q%2:
  ph=0 if kind==0 else .5; i=np.arange(1,h+1 if q%2 else h); left=0;right=-1 if q%2 else 0
 else:
  ph=p/(2*q);i=np.arange(h);left=right=-1
 return ((i*p)%q)/q+ph,left,right

def solve(p,q,kind,K,u=None):
 x,l,r=geom(p,q,kind);n=len(x);u=np.zeros(n) if u is None else u.copy();ab=np.ones((3,n));ab[0,0]=ab[2,-1]=0
 for j in range(50):
  t=2*np.pi*(x+u);g=np.r_[l*u[0],u[:-1]]-2*u+np.r_[u[1:],r*u[-1]]-K/(2*np.pi)*np.sin(t)
  if np.max(abs(g))<2e-14:return u
  ab[1]=-2-K*np.cos(t);ab[1,0]+=l;ab[1,-1]+=r;du=solve_banded((1,1),ab,-g);fac=1.
  while fac>1e-5:
   v=u+fac*du;res=np.r_[l*v[0],v[:-1]]-2*v+np.r_[v[1:],r*v[-1]]-K/(2*np.pi)*np.sin(2*np.pi*(x+v))
   if np.max(abs(res))<np.max(abs(g)):break
   fac*=.5
  u=v
 raise ValueError(('Newton',p,q,kind,K,np.max(abs(g))))

def full(p,q,kind,u):
 if q%2:return np.r_[0.,u,-u[::-1]], (0. if kind==0 else .5)
 if kind==0:return np.r_[0.,u,0.,-u[::-1]],0.
 return np.r_[u,-u[::-1]],p/(2*q)
@njit
def residue(x,K):
 a=d=1.;b=c=0.
 for t in x:
  v=K*np.cos(2*np.pi*t);a,b,c,d=(1+v)*a+c,(1+v)*b+d,v*a+c,v*b+d
 return (2-a-d)/4

def getR(p,q,kind,K,u):
 v,ph=full(p,q,kind,u);x=(np.arange(q)*p%q)/q+ph+v;return residue(x,K)

def conv(m,N):
 p0,p1=1,0;q0,q1=0,1
 for _ in range(N):
  p0,p1=p1,m*p1+p0;q0,q1=q1,m*q1+q0
  if q1>3:yield p1,q1

def track(m):
 pq=list(conv(m,12));pq=[(p,q) for p,q in pq if 10<=q<=15000]; print('pairs',pq,flush=True)
 for p,q in pq:
  if q<20:continue
  u=[None,None]
  for K in np.arange(0,1.001,.005):
   try:u=[solve(p,q,j,K,u[j]) for j in range(2)];R=[getR(p,q,j,K,u[j]) for j in range(2)]
   except Exception as e:print('fail',p,q,K,e,flush=True);break
   if max(R)>.01:print(p,q,round(K,6),*R,flush=True)
   if max(R)>2:break
if __name__=='__main__':track(int(sys.argv[1]))
