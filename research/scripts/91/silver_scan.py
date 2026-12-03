import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'90'))
from wedge import *
from numba import njit
@njit
def physical(z,k):
 p,Y=z;c=(1-np.sqrt(1+4*k))/2;alpha=np.arccos(c)/2;ds=2/(2-c);r=np.sqrt(1+2*p);d=ds*r*r;tau=-ds*r*Y*np.tan(alpha);height=1-(d*d+tau*tau)/(2*d)
 sa,ca=np.sin(alpha),np.cos(alpha);vt=tau/np.sqrt(d);vx=vt*ca-np.sqrt(d)*sa;vy=vt*sa+np.sqrt(d)*ca;T1=2*np.sqrt(d)/ca;x=height*ca/sa;h=sa*x+ca*height;b=sa*vx+ca*vy;dis=b*b+2*ca*h
 if height<=0 or dis<0:return False
 T2=(b+np.sqrt(dis))/ca
 return T2>0 and T2<T1 and vx<0
@njit
def measure(z,k,N,C):
 a=C@z;ang=np.arctan2(a[1],a[0]);total=0.;r0=np.linalg.norm(a);lo=r0;hi=r0
 for j in range(N):
  if not physical(z,k):return np.nan,np.nan,j
  z,_=step(z,k)
  if not np.isfinite(z[0]):return np.nan,np.nan,j
  a=C@z;aa=np.arctan2(a[1],a[0]);total+=(aa-ang+np.pi)%(2*np.pi)-np.pi;ang=aa;r=np.linalg.norm(a);lo=min(lo,r);hi=max(hi,r)
 return total/(2*np.pi*N),hi/lo,N
if __name__=='__main__':
 print('k0',1+np.cos(2*np.pi*(np.sqrt(2)-1)),flush=True)
 for k in np.linspace(.10,.20,21):
  z,J,C=parent(k,1);print('k',round(k,6),'linear',np.arccos(np.trace(J)/2)/(2*np.pi),flush=True)
  for r in np.geomspace(.001,.24,17):
   w,s,n=measure(np.linalg.solve(C,[r,0.]),k,4096,C)
   if np.isfinite(w):print('%.6g %.8f %.4f'%(r,w,s),end='; ')
  print(flush=True)
