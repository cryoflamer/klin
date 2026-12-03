import numpy as np
from numpy.polynomial import chebyshev as ch
from scipy.linalg import solve_banded
from pathlib import Path
import sys

def nodes(n,R):return -R*np.cos(np.arange(n+1)*np.pi/n)
class Poly:
 def __init__(self,w,R):
  self.R=R;n=len(w)-1;V=ch.chebvander(nodes(n,1),n);c=np.linalg.solve(V,np.linalg.solve(V,w).T).T
  self.cs=[c,ch.chebder(c,axis=0)/R,ch.chebder(c,axis=1)/R,ch.chebder(c,2,axis=0)/R**2,ch.chebder(ch.chebder(c,axis=0),axis=1)/R**2,ch.chebder(c,2,axis=1)/R**2]
 def eval(self,x,z):
  if max(np.max(abs(x)),np.max(abs(z)))>self.R+1e-12:raise ValueError('outside')
  return np.array([ch.chebval2d(x/self.R,z/self.R,c) for c in self.cs]).T

def load(path,n,R):
 w=np.full((n+1,n+1,2),np.nan);ref=[]
 for line in Path(path).read_text().splitlines():
  a=line.split()
  if a[0]=='ROW':
   i,j=map(int,a[4:6]);v=np.array(list(map(float,a[7:]))).reshape(2,10);w[i,j]=v[:,0];ref.append((i,j,v))
 if not np.isfinite(w).all():raise ValueError('incomplete input')
 A,B=[Poly(w[:,:,k],R) for k in range(2)];x=nodes(n,R);err=np.max([abs(P.eval(x[i],x[j])-v[k,:6]) for i,j,v in ref for k,P in enumerate([A,B])],axis=0);print('INPUT',n,R,*err,flush=True)
 return A,B
class Chain:
 def __init__(self,A,B,m):self.A=A;self.B=B;self.m=m
 def obs(self,z):
  v=np.vstack([self.A.eval(z[:-2],z[1:-1]),self.B.eval(z[-2],z[-1])]);f=v[:-1,2]+v[1:,1];d=v[:-1,5]+v[1:,3];e=v[1:-1,4]
  return v,f,d,e
 def run(self,x,y,seed):
  z=np.r_[x,seed,y];m=self.m
  for it in range(30):
   v,f,d,e=self.obs(z);err=max(abs(f))
   if err<2e-11:break
   ab=np.zeros((3,m));ab[1]=d;ab[0,1:]=ab[2,:-1]=e;step=solve_banded((1,1),ab,-f)
   for fac in 2.**-np.arange(20):
    zz=z.copy();zz[1:-1]+=fac*step
    try:en=max(abs(self.obs(zz)[1]))
    except ValueError:continue
    if en<err:break
   else:raise ValueError('join damping')
   z=zz
  else:raise ValueError('join iterations')
  # reduced Hessian by Schur complement, stable for positive join Hessian
  H=np.diag(d)+np.diag(e,1)+np.diag(e,-1);L=np.zeros((m,2));L[0,0]=v[0,4];L[-1,1]=v[-1,4];T=np.diag([v[0,3],v[-1,5]])-L.T@np.linalg.solve(H,L)
  if min(np.linalg.eigvalsh(H))<=0 or max(v[:,4])>=0:raise ValueError('nonregular')
  return np.r_[v[:,0].sum(),v[0,1],v[-1,2],T[0,0],T[0,1],T[1,1]],z,err

def step(A,B,m,n,R,sign):
 C=Chain(A,B,m);u=sign*np.arange(1,m+1)/m
 # fixed point on diagonal, solve its horizontal displacement if needed
 a=0.
 for k in range(12):
  v,z,er=C.run(a,a,u);u=z[1:-1];f=v[1]+v[2];print('CENTER',k,a,f,z,flush=True)
  if abs(f)<2e-10:break
  a-=f/(v[3]+2*v[4]+v[5])
 else:raise ValueError('fixed point')
 r=abs(z[1]-a);t=r*abs(v[4]);area=r*t;P=(v[2]-v[1])/2;W=v[0];o=z[1:-1].copy();base=A.eval(a,a)[0];npts=nodes(n,R);w=np.empty((n+1,n+1,2));extent=0;res=0
 for i,X in enumerate(npts):
  for j,Z in enumerate(npts):
   x=a+r*X;y=a+r*Z
   
   try:v,z,err=C.run(x,y,o)
   except Exception as e:raise ValueError(('grid',i,j,X,Z,str(e)))
   extent=max(extent,max(abs(z)));res=max(res,err);w[i,j,0]=(v[0]-W-P*(y-x))/area;w[i,j,1]=(A.eval(x,y)[0]-base-P*(y-x))/area
 k=n//2;F=(w[:,k,0]-w[k,:,0])/2;w-= (F[:,None]-F[None,:])[:,:,None]
 print('STEP',a,r,t,area,P,extent,res,flush=True)
 return Poly(w[:,:,0],R),Poly(w[:,:,1],R)
if __name__=='__main__':
 m,n,R,steps=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]);A,B=load(sys.argv[5],n,R)
 for j in range(steps):
  try:A,B=step(A,B,m,n,float(sys.argv[6]) if j==steps-1 and len(sys.argv)>6 else R,(-1)**j)
  except Exception as e:print('FAIL',j,repr(e),flush=True);break
