import mpmath as m,numpy as np
from scipy.optimize import brentq
m.mp.dps=65
n=1292;h=305;K=m.mpf('1.1813714997082354');k=float(K)
f=lambda q:q+q*q/2
Phi=lambda q:q*q/2+q**3/6
F=lambda q,p:(2*(m.sqrt(1+2*(K*f(q)-p))-1)-q,K*f(q)-p)
R=lambda z,r:(z[0],K*f(z[0])-z[1]) if r==1 else (2*(m.sqrt(1+2*z[1])-1)-z[0],z[1])
g=lambda z,r:z[1]-K*f(z[0])/2 if r==1 else z[0]-(m.sqrt(1+2*z[1])-1)
def phy(q,p):
 c=(1-np.sqrt(1+4*k))/2;ca=np.sqrt((1+c)/2);sa=np.sqrt((1-c)/2);ds=2/(2-c);r=np.sqrt(1+2*p);Y=q-r+1
 d=ds*r*r;vt=-np.sqrt(ds)*Y*sa/ca;hh=1-(d+vt*vt)/2;vx=vt*ca-np.sqrt(d)*sa;vy=vt*sa+np.sqrt(d)*ca
 b=sa*vx+ca*vy;T=(b+np.sqrt(b*b+4*ca*ca*hh))/ca;T1=2*np.sqrt(d)/ca
 return np.minimum.reduce([hh,-vx,T,T1-T])
def shot(t):
 z=(t,K*f(t)/2)
 for i in range(n//2):z=F(*z)
 return g(z,1)
rt=m.findroot(shot,(m.mpf('.668760514965931038381086311312088'),m.mpf('.668760514966931038381086311312088')),tol=m.mpf('1e-55'))
s=m.matrix([rt,K*f(rt)/2]);z=tuple(s);M=m.eye(2);orb=[]
def DF(z,Z):
 a=K*(1+z[0]);d=m.sqrt(1+2*Z[1]);return m.matrix([[2*a/d-1,-2/d],[a,-1]])
for i in range(n):
 orb.append(z);Z=F(*z);M=DF(z,Z)*M;z=Z
assert m.norm(m.matrix(z)-s)<m.mpf('1e-45')
tr=m.trace(M) if hasattr(m,'trace') else M[0,0]+M[1,1];mu=(tr+m.sqrt(tr*tr-4))/2;v=m.matrix([M[0,1],mu-M[0,0]]);v/=m.norm(v);v=v if v[0]>0 else -v
arr=np.array([[str(q),str(p)] for q,p in orb],dtype=np.longdouble);vv=np.array([str(x) for x in v],dtype=np.longdouble);kl=np.longdouble(str(K));mul=np.longdouble(str(mu));gap=min(np.linalg.norm(arr[1:]-arr[0],axis=1));print('orbit',str(rt),str(mu),'gap',gap,'margin',min(phy(*arr.T)),flush=True)
def step(x,y,j):
 q,p=arr[j%n];P0=arr[(j+1)%n,1];P=kl*x*(1+q+x/2)-y;d=np.sqrt(1+2*(P0+P));d0=np.sqrt(1+2*P0);return 4*P/(d+d0)-x,P
def scan(sign):
 ts=np.linspace(1,mul,1025,dtype=np.longdouble)*gap*1e-7*sign;x=ts*vv[0];y=ts*vv[1];good=np.ones(len(ts),bool);cand=[]
 for j in range(1,36*n+1):
  x,y=step(x,y,j-1);q,p=arr[j%n,0]+x,arr[j%n,1]+y;good &= np.isfinite(q)&np.isfinite(p)&(phy(q,p)>0)
  for r in (1,2):
   nu=(h*(int(r==2)-2*j))%n
   if nu not in (1,2):continue
   gg=p-kl*f(q)/2 if r==1 else q-(np.sqrt(1+2*p)-1)
   for i in np.flatnonzero(good[:-1]&good[1:]&(gg[:-1]*gg[1:]<0)):
    zz=np.array([q[i],p[i]]);dist=min(np.linalg.norm(arr-zz,axis=1))
    if dist<gap*1e-4:continue
    cand.append((j,r,nu,float(ts[i]),float(ts[i+1]),float(dist/gap)))
  if not good.any():break
 return cand
if __name__=='__main__':
 for sign in (-1,1):print('scan',sign,scan(sign),flush=True)
