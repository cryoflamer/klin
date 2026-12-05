import numpy as np
from scipy.optimize import brentq
import warnings
warnings.filterwarnings('ignore',category=RuntimeWarning)
f=lambda q:q+q*q/2
X=lambda p:np.sqrt(1+2*p)-1

def F(q,p,k):
 P=k*f(q)-p;return 2*X(P)-q,P

def phy(q,p,k):
 c=(1-np.sqrt(1+4*k))/2;ca=np.sqrt((1+c)/2);sa=np.sqrt((1-c)/2);ds=2/(2-c);r=np.sqrt(1+2*p);Y=q-r+1
 d=ds*r*r;vt=-np.sqrt(ds)*Y*sa/ca;h=1-(d+vt*vt)/2;vx=vt*ca-np.sqrt(d)*sa;vy=vt*sa+np.sqrt(d)*ca
 b=sa*vx+ca*vy;T=(b+np.sqrt(b*b+4*ca*ca*h))/ca;T1=2*np.sqrt(d)/ca
 return np.minimum.reduce([h,-vx,T,T1-T])

def mat(q,p,k):
 P=k*f(q)-p; a=k*(1+q);d=np.sqrt(1+2*P);return np.array([[2*a/d-1,-2/d],[a,-1]])

def shot(x,k,n):
 q=x;p=f(x)
 for _ in range(n//2):q,p=F(q,p,k)
 return p-k*f(q)/2 if n%2 else p-f(q)

def saddles(k,n):
 xs=np.linspace(-.95,.7,5001);ys=shot(xs,k,n)
 for i in np.where(ys[:-1]*ys[1:]<0)[0]:
  try: x=brentq(lambda x:shot(x,k,n),xs[i],xs[i+1],xtol=1e-14)
  except ValueError:continue
  s=np.array([x,f(x)]);z=s.copy();orb=[];M=np.eye(2)
  for j in range(n):orb.append(z.copy());M=mat(*z,k)@M;z=np.array(F(*z,k))
  if np.linalg.norm(z-s)>1e-8 or min(np.linalg.norm(a-s) for a in orb[1:])<1e-5:continue
  if min(phy(*a,k) for a in orb)<1e-4:continue
  if abs(np.trace(M))<=2.0001:continue
  val,v=np.linalg.eig(M);idx=np.argmax(abs(val));yield s,val[idx],v[:,idx],np.array(orb)

def search(k,n,s,mu,v,orb):
 # check each forward segment from small eigenvector segment, and R images for physical return
 for sign in [-1,1]:
  ts=np.linspace(1,abs(mu)**2 if mu<0 else mu,801)*1e-8*sign
  q=s[0]+ts*v[0];p=s[1]+ts*v[1];valid=np.ones(len(q),bool)
  for j in range(1,121):
   valid &= phy(q,p,k)>1e-5
   q,p=F(q,p,k)
   valid &= phy(q,p,k)>1e-5
   for R in [1,2]:
    if R==1: g=p-k*f(q)/2
    else:g=q-X(p)
    for i in np.where(valid[:-1]&valid[1:]&(g[:-1]*g[1:]<0))[0]:
     if min(np.linalg.norm(np.array([q[i],p[i]])-a) for a in orb)<1e-3:continue
     def tr(t):
      z=s+t*v;T=v.copy();path=[z.copy()]
      for _ in range(j):T=mat(*z,k)@T;z=np.array(F(*z,k));path.append(z.copy())
      return z,T,path
     def fun(t):
      (Q,P),_,_=tr(t);return P-k*f(Q)/2 if R==1 else Q-X(P)
     try: t=brentq(fun,min(ts[i:i+2]),max(ts[i:i+2]),xtol=1e-20);z,T,path=tr(t)
     except ValueError:continue
     if R==1: W=np.array([[1,0],[k*(1+z[0]),-1]])@T;ref=lambda q,p:(q,k*f(q)-p)
     else: W=np.array([[-1,2/np.sqrt(1+2*z[1])],[0,1]])@T;ref=lambda q,p:(2*X(p)-q,p)
     margin=min(min(phy(*a,k),phy(*ref(*a),k)) for a in path)
     angle=abs(np.linalg.det(np.array([T,W])))/(np.linalg.norm(T)*np.linalg.norm(W))
     if margin>1e-4 and angle>.01:
      print('FOUND',k,n,s.tolist(),mu,v.tolist(),R,j,t,z.tolist(),angle,margin,flush=True);return True
   if not valid.any():break
 return False
if __name__=='__main__':
 for k in [.68,.65,.62,.6,.58,.55,.72,.74,.76,.5,.4,.3,.2,1.4,1.5]:
  for n in [3,4,5,6,7,8,9,10,11,12,13,17]:
   for s,mu,v,orb in saddles(k,n):
    print('saddle',k,n,s,mu,flush=True)
    if search(k,n,s,mu,v,orb):raise SystemExit
