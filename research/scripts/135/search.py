import numpy as np
from numba import njit
from scipy.optimize import root
@njit
def step(z,k):
 p,y=z
 if p<=-.5:return np.full(2,np.nan),np.full((2,2),np.nan)
 x=np.sqrt(1+2*p)-1;t=x+y;u=k*(t+t*t/2)-p
 if u<=-.5:return np.full(2,np.nan),np.full((2,2),np.nan)
 X=np.sqrt(1+2*u)-1;a=k*(1+t)/(1+x)-1;b=k*(1+t);c=1/(1+X);d=1/(1+x)
 return np.array([u,X-t]),np.array([[a,b],[c*a-d,c*b-1]])
@njit
def margins(z,k):
 p,Y=z
 if p<=-.5:return -1.,-1.,-1.
 c=(1-np.sqrt(1+4*k))/2;alpha=np.arccos(c)/2;ds=2/(2-c);r=np.sqrt(1+2*p);d=ds*r*r;sa,ca=np.sin(alpha),np.cos(alpha);vt=-np.sqrt(ds)*Y*np.tan(alpha);h=1-(d+vt*vt)/2;vx=vt*ca-np.sqrt(d)*sa;vy=vt*sa+np.sqrt(d)*ca;T1=2*np.sqrt(d)/ca;b=sa*vx+ca*vy;dis=b*b+4*ca*ca*h
 if dis<0:return h,-1.,-vx
 T2=(b+np.sqrt(dis))/ca
 return h,min(T2,T1-T2),-vx
@njit
def it(z,k,n):
 J=np.eye(2);h=10.;f=10.;v=10.
 for i in range(n):
  a,b,c=margins(z,k);h=min(h,a);f=min(f,b);v=min(v,c);z,M=step(z,k);J=M@J
  if not np.isfinite(z[0]):break
 return z,J,h,f,v
@njit
def freq(z,k,n,N,C,cen):
 a=C@(z-cen);ang=np.arctan2(a[1],a[0]);total=0.;lo=10.;hi=0.;h=10.;f=10.;v=10.
 for j in range(N):
  z,_,hh,ff,vv=it(z,k,n);h=min(h,hh);f=min(f,ff);v=min(v,vv)
  if min(h,f,v)<=0 or not np.isfinite(z[0]):return np.nan,np.nan,h,f,v
  a=C@(z-cen);aa=np.arctan2(a[1],a[0]);total+=(aa-ang+np.pi)%(2*np.pi)-np.pi;ang=aa;rr=np.linalg.norm(a);lo=min(lo,rr);hi=max(hi,rr)
 return total/(2*np.pi*N),hi/lo,h,f,v

def metric(J):
 G=np.array([[-J[1,0],(J[0,0]-J[1,1])/2],[(J[0,0]-J[1,1])/2,J[0,1]]]);G*=np.sign(G[0,0]);return np.linalg.cholesky(G/np.sqrt(np.linalg.det(G))).T
if __name__=='__main__':
 w=2/(4+np.sqrt(20));print('target',w,'linear',1+np.cos(2*np.pi*w),flush=True)
 for k in np.linspace(.92,1.25,34):
  z=np.zeros(2);_,J,*_=it(z,k,1);C=metric(J);rs=[]
  for r in np.geomspace(.002,.65,34):
   a=freq(np.linalg.solve(C,[r,0.]),k,1,1024,C,z)
   if np.isfinite(a[0]):rs.append((r,*a))
  if rs:
   print('K',k,'omega',min(abs(a[1]) for a in rs),max(abs(a[1]) for a in rs),'last',rs[-1],'cross',min(abs(a[1]) for a in rs)<w<max(abs(a[1]) for a in rs),flush=True)
