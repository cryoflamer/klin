import numpy as np
from numpy.polynomial import chebyshev as ch
from scipy.optimize import brentq
from scipy.linalg import solve_banded
from pathlib import Path
import sys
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

def nodes(n,R):return -R*np.cos(np.arange(n+1)*np.pi/n)
class Poly:
    def __init__(self,w,R,sym):
        self.R=R;n=len(w)-1
        if sym:w=(w+w[::-1,::-1].T)/2
        V=ch.chebvander(nodes(n,1),n);c=np.linalg.solve(V,np.linalg.solve(V,w).T).T
        if sym:c=(c+(-1.)**(np.arange(n+1)[:,None]+np.arange(n+1))*c.T)/2
        cs=[c,ch.chebder(c,axis=0)/R,ch.chebder(c,axis=1)/R,ch.chebder(c,2,axis=0)/R**2,ch.chebder(ch.chebder(c,axis=0),axis=1)/R**2,ch.chebder(c,2,axis=1)/R**2];self.cs=np.array([np.pad(a,((0,n+1-a.shape[0]),(0,n+1-a.shape[1]))) for a in cs])
    def eval(self,x,z):
        if max(abs(x),abs(z))>self.R+1e-12:raise ValueError('outside')
        return ev(self.cs,x/self.R,z/self.R)

def load(path,n,R,sym):
    w=np.full((n+1,n+1,2),np.nan)
    for line in Path(path).read_text().splitlines():
        a=line.split()
        if a[0]=='ROW':
            i,j=map(int,a[4:6]);w[i,j]=np.array(list(map(float,a[7:]))).reshape(2,10)[:,0]
    assert np.isfinite(w).all();return [Poly(w[:,:,k],R,sym) for k in range(2)]

def hold(pair,path,N,R):
    x=nodes(N,R);err=[]
    for line in Path(path).read_text().splitlines():
        a=line.split()
        if a[0]=='ROW':
            i,j=map(int,a[4:6]);v=np.array(list(map(float,a[7:]))).reshape(2,10);err.extend([abs(p.eval(x[i],x[j])-v[k,:6]) for k,p in enumerate(pair)])
    print('HOLD',np.max(err,axis=0),flush=True)

def jac(v):
    a,b,c=v[3:6];return np.array([[-a/b,-1/b],[b-a*c/b,-c/b]])
# Unique twist root on sampled interval (test monotonicity on dense grid)
def forward(A,x,p):
    zgrid=np.linspace(-A.R,A.R,65);v=np.array([A.eval(x,z) for z in zgrid]);f=v[:,1]+p
    if max(v[:,4])>=0:raise ValueError('twist')
    if f[0]*f[-1]>0:raise ValueError('range')
    z=brentq(lambda z:A.eval(x,z)[1]+p,-A.R,A.R,xtol=1e-13);return z,A.eval(x,z)[2]

def comm(A,B):
    # AB endpoints -> stationary join; compare actual two map orders on resulting phase point
    errors=[];attempts=0;multi=0;bad=0
    for x in np.linspace(-.2,.2,5):
        for z in np.linspace(-.2,.2,5):
            grid=np.linspace(-A.R,A.R,97)
            def f(y):return A.eval(x,y)[2]+B.eval(y,z)[1]
            fs=[f(y) for y in grid];roots=[]
            for a,b,fa,fb in zip(grid[:-1],grid[1:],fs[:-1],fs[1:]):
                if fa*fb<0:
                    y=brentq(f,a,b,xtol=1e-13);v=A.eval(x,y);w=B.eval(y,z)
                    if v[5]+w[3]>0 and v[4]<0 and w[4]<0:roots.append(y)
            multi+=len(roots)>1
            for y in roots:
                attempts+=1;p=-A.eval(x,y)[1];out=np.array([z,B.eval(y,z)[2]])
                try:
                    yy,pp=forward(B,x,p);zz,pz=forward(A,yy,pp);errors.append(np.abs(out-[zz,pz]))
                except ValueError:bad+=1
    print('COMM',attempts,len(errors),bad,multi,np.max(errors,axis=0) if errors else [],flush=True)

class Chain:
    def __init__(self,A,B,m,pal):self.seq=[A]*(m//2)+[B]+[A]*(m//2) if pal else [A]*m+[B];self.m=m
    def obs(self,z):
        v=np.array([a.eval(x,y) for a,x,y in zip(self.seq,z,z[1:])]);return v,v[:-1,2]+v[1:,1],v[:-1,5]+v[1:,3],v[1:-1,4]
    def run(self,x,y,seed):
        z=np.r_[x,seed,y];m=self.m
        for it in range(40):
            v,f,d,e=self.obs(z);err=max(abs(f))
            if err<2e-11:break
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

def step(A,B,m,n,R,sign,pal,sym):
    C=Chain(A,B,m,pal);u=sign*np.r_[np.arange(1,m//2+1),np.arange(-m//2,0)]/m if pal else sign*np.arange(1,m+1)/m
    a=0.
    for k in range(12):
        v,z,er=C.run(a,a,u);u=z[1:-1];f=v[1]+v[2]
        if k==0:print('CENTER_FORCE',f,flush=True)
        if abs(f)<2e-10:break
        a-=f/(v[3]+2*v[4]+v[5])
    else:raise ValueError('fixed point')
    r=abs(z[1]-a);t=r*abs(v[4]);area=r*t;P=(v[2]-v[1])/2;W=v[0];o=z[1:-1].copy();base=A.eval(a,a)[0];npts=nodes(n,R);w=np.empty((n+1,n+1,2));extent=0;res=0
    print('SCALE',a,r,t,area,P,flush=True)
    # grow from center, using already solved nearest neighbor
    k=n//2;sol={(k,k):o};order=sorted([(i,j) for i in range(n+1) for j in range(n+1)],key=lambda ij:abs(ij[0]-k)+abs(ij[1]-k))
    for i,j in order:
        X,Z=npts[i],npts[j];x=a+r*X;y=a+r*Z
        near=(i-int(np.sign(i-k)),j) if i!=k else (i,j-int(np.sign(j-k)));seed=sol.get(near,o)
        try:v,z,err=C.run(x,y,seed)
        except Exception as e:raise ValueError(('grid',i,j,X,Z,str(e)))
        sol[i,j]=z[1:-1];extent=max(extent,max(abs(z)));res=max(res,err);w[i,j,0]=(v[0]-W-P*(y-x))/area;w[i,j,1]=(A.eval(x,y)[0]-base-P*(y-x))/area
    F=(w[:,k,0]-w[k,:,0])/2;w-=(F[:,None]-F[None,:])[:,:,None]
    print('STEP',extent,res,'sym raw',np.max(abs(w-w[::-1,::-1,:].transpose(1,0,2)),axis=(0,1)),flush=True)
    return [Poly(w[:,:,i],R,sym) for i in range(2)]
if __name__=='__main__':
    n=int(sys.argv[1]);pal=bool(int(sys.argv[2]));sym=bool(int(sys.argv[3]));R=1.25;A,B=load(sys.argv[4],n,R,sym);hold([A,B],sys.argv[5],13,R);comm(A,B)
    for j in range(3):
        try:A,B=step(A,B,4,n,R,(-1)**j,pal,sym);comm(A,B)
        except Exception as e:print('FAIL',j,repr(e),flush=True);break
