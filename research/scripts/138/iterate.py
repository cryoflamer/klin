import sys
from pathlib import Path
import numpy as np
from numpy.polynomial import chebyshev as ch
from scipy.linalg import solve_banded
from numba import njit
@njit
def ev(cs,x,z):
 n=cs.shape[1];a=np.ones(n);b=np.ones(n);a[1]=x;b[1]=z
 for k in range(2,n):a[k]=2*x*a[k-1]-a[k-2];b[k]=2*z*b[k-1]-b[k-2]
 out=np.zeros(6)
 for k in range(6):
  for i in range(n):
   v=0.
   for j in range(n):v+=cs[k,i,j]*b[j]
   out[k]+=a[i]*v
 return out
class Poly:
 def __init__(self,w,R):
  self.R=R;n=len(w)-1;V=ch.chebvander(nodes(n,1),n);w=(w+w[::-1,::-1].T)/2;c=np.linalg.solve(V,np.linalg.solve(V,w).T).T;c=(c+(-1.)**(np.arange(n+1)[:,None]+np.arange(n+1))*c.T)/2
  cs=[c,ch.chebder(c,axis=0)/R,ch.chebder(c,axis=1)/R,ch.chebder(c,2,axis=0)/R**2,ch.chebder(ch.chebder(c,axis=0),axis=1)/R**2,ch.chebder(c,2,axis=1)/R**2];self.cs=np.array([np.pad(a,((0,n+1-a.shape[0]),(0,n+1-a.shape[1]))) for a in cs])
 def eval(self,x,z):
  if max(abs(x),abs(z))>self.R+1e-12:raise ValueError('outside')
  return ev(self.cs,x/self.R,z/self.R)
def nodes(n,R):return -R*np.cos(np.arange(n+1)*np.pi/n)
def load(path,n,R):
 data={};meta={};controls=[]
 for l in Path(path).read_text().splitlines():
  a=l.split()
  if a[0]=='META':meta[int(a[3])]=[int(a[2]),*map(float,a[4:])]
  if a[0]=='FAIL':raise ValueError(l)
  if a[0]!='ROW':continue
  q,i,j=map(int,a[1:4]);v=np.array(list(map(float,a[4:]))).reshape(2,8);w=data.setdefault(q,np.full((2,n+1,n+1,6),np.nan));w[:,i,j]=v[:,:6];w[:,n-j,n-i]=v[:,[0,2,1,5,4,3]]*np.array([1,-1,-1,1,1,1]);controls.extend(v[:,6:])
 print('SAMPLE',len(controls),np.min(controls,axis=0),np.max(controls,axis=0),flush=True)
 pairs={};x=nodes(n,R)
 for q,w in data.items():
  assert np.isfinite(w).all();k=n//2;g=w[0];f=(g[:,k,0]-g[k,:,0])/2;fp=(g[:,k,1]-g[k,:,2])/2;fpp=(g[:,k,3]-g[k,:,5])/2
  w[:,:,:,0]-=f[:,None]-f[None,:];w[:,:,:,1]-=fp[:,None];w[:,:,:,2]+=fp[None,:];w[:,:,:,3]-=fpp[:,None];w[:,:,:,5]+=fpp[None,:];pairs[q]=[Poly(v[:,:,0],R) for v in w];e=np.max(abs(np.array([[[p.eval(i,j) for j in x] for i in x] for p in pairs[q]])-w),axis=(1,2));print('INTERP',q,e,flush=True)
 return pairs,meta
class Chain:
 def __init__(self,A,B,m):self.seq=[A]*(m//2)+[B]+[A]*(m//2) if m%2==0 else [A]*(m//2)+[B]+[A]*(m-m//2);self.m=m
 def obs(self,z):
  v=np.array([a.eval(x,y) for a,x,y in zip(self.seq,z,z[1:])]);return v,v[:-1,2]+v[1:,1],v[:-1,5]+v[1:,3],v[1:-1,4]
 def run(self,x,y,seed):
  z=np.r_[x,seed,y];m=self.m
  for it in range(40):
   v,f,d,e=self.obs(z);err=max(abs(f))
   if err<2e-12:break
   ab=np.zeros((3,m));ab[1]=d;ab[0,1:]=ab[2,:-1]=e;step=solve_banded((1,1),ab,-f)
   for fac in 2.**-np.arange(24):
    zz=z.copy();zz[1:-1]+=fac*step
    try:en=max(abs(self.obs(zz)[1]))
    except ValueError:continue
    if en<err:break
   else:raise ValueError('join damping')
   z=zz
  else:raise ValueError('join iterations')
  H=np.diag(d)+np.diag(e,1)+np.diag(e,-1);L=np.zeros((m,2));L[0,0]=v[0,4];L[-1,1]=v[-1,4];T=np.diag([v[0,3],v[-1,5]])-L.T@np.linalg.solve(H,L)
  if min(np.linalg.eigvalsh(H))<=0 or max(v[:,4])>=0:raise ValueError('nonregular')
  return np.r_[v[:,0].sum(),v[0,1],v[-1,2],T[0,0],T[0,1],T[1,1]],z,err

def step(pair,m,n,R,sign):
 A,B=pair;C=Chain(A,B,m);seed=sign*np.r_[np.arange(1,m//2+1),np.arange(-(m//2),0)]/m if m%2==0 else sign*np.r_[np.arange(1,m//2+1),np.arange(-(m-m//2),0)]/m
 v,z,err=C.run(0.,0.,seed);print('ANCHOR',z,'force',v[1]+v[2],flush=True);r=abs(z[1]);t=r*abs(v[4]);area=r*t;P=(v[2]-v[1])/2;W=v[0];base=A.eval(0,0)[0];o=z[1:-1];x=nodes(n,R);w=np.empty((2,n+1,n+1));k=n//2;sol={(k,k):o};extent=0;er=0
 for i,j in sorted([(i,j) for i in range(n+1) for j in range(n+1)],key=lambda ij:abs(ij[0]-k)+abs(ij[1]-k)):
  X,Z=x[i],x[j];a,b=r*X,r*Z;near=(i-int(np.sign(i-k)),j) if i!=k else (i,j-int(np.sign(j-k)))
  v,z,err=C.run(a,b,sol.get(near,o));sol[i,j]=z[1:-1];extent=max(extent,max(abs(z)));er=max(er,err);w[:,i,j]=[(v[0]-W-P*(b-a))/area,(A.eval(a,b)[0]-base-P*(b-a))/area]
 asym=np.max(abs(w-w[:,::-1,::-1].transpose(0,2,1)),axis=(1,2));w=(w+w[:,::-1,::-1].transpose(0,2,1))/2;f=(w[0,:,k]-w[0,k,:])/2;w-= (f[:,None]-f[None,:])[None,:,:];out=[Poly(c,R) for c in w];print('STEP',area,r,t,extent,er,asym,flush=True);return out,area

def diff(a,b,R):
 x=np.linspace(-min(.75,R),min(.75,R),13);aa=np.array([[[p.eval(i,j) for j in x] for i in x] for p in a]);bb=np.array([[[p.eval(i,j) for j in x] for i in x] for p in b]);d=np.max(abs(aa-bb),axis=(1,2));return d[:,0],d[:,4],d[:,0]/np.max(abs(bb[:,:,:,0]),axis=(1,2))
def res(A):a,b,c=A.eval(0,0)[3:6];return (a+2*b+c)/(4*b)
if __name__=='__main__':
 m,n,R,q,steps=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]);pairs,meta=load(sys.argv[6],n,R);p=pairs[q];j=meta[q][0];sign=(-1)**j;qs=sorted(meta);qprev=qs[qs.index(q)-1];history=[p]
 for i in range(steps):
  try:p,area=step(p,m,n,R,sign)
  except Exception as e:print('FAIL_STEP',i+1,repr(e),flush=True);break
  qnext=m*q+qprev;qprev,q=q,qnext;print('RESULT',q,res(p[0]),'area relative error',area/(meta[q][2]/meta[qprev][2])-1 if q in meta else None,flush=True)
  if q in pairs:print('EXACT_DIFF',q,diff(p,pairs[q],R),flush=True)
  for c in (2,3,6):
   if len(history)>=c:print('CYCLE',c,diff(p,history[-c],R),flush=True)
  history.append(p);sign=-sign
