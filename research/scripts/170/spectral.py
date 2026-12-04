import numpy as np
from refine import cycle,pts,dcomm,cdef,LinearOperator,eigs,R
from cycle import vec
from phase import forward
from numpy.polynomial import chebyshev as ch
from scipy.optimize import root
import sys

def F(A,z):
 x,p=z;y,q,(_,_,v)=forward(A,x,p);a,b,c=v[3:6];return np.array([y,q]),np.array([[-a/b,-1/b],[b-c*a/b,-c/b]])
I=np.diag([-1.,1.])
def embedding(s):
 k=s.n//2;w=s.raw;w=(w+w[:,::-1,::-1].transpose(0,2,1))/2;f=(w[0,:,k]-w[0,k,:])/2
 # fit the actual gauge applied to normalized raw values, not the old gauge
 c=np.linalg.solve(ch.chebvander(s.x/R,s.n),f);d=ch.chebder(c)/R;dd=ch.chebder(d)/R
 def E(z):
  x,p=z;y=np.array([s.r*x,s.t*(p-ch.chebval(x/R,d))+s.P]);J=np.array([[s.r,0],[-s.t*ch.chebval(x/R,dd),s.t]])
  for _ in range(2):
   v,M=F(s.pair[0],I@y);y=I@v;J=I@M@I@J
  return y,J
 return E

def main(path):
 a=np.load(path,allow_pickle=False);v=a['c'];n=int(np.sqrt(len(v)/2))-1;s,t=cycle(v,n,int(a['sign']));print('BASE',np.linalg.norm(vec(t.out)-v),'scale',1/(s.t*t.t),s.r*t.r,'area',s.area*t.area,flush=True)
 op=LinearOperator((len(v),len(v)),matvec=lambda u:t.matvec(s.matvec(u)),dtype=float);es,vs=eigs(op,k=5,which='LM',tol=1e-9,maxiter=150,v0=np.random.default_rng(170).normal(size=len(v)));xy=pts(s.pair,12,.76);xy1=pts(s.out,12,.76);print('DEF',len(xy),len(xy1),np.max(abs(cdef(xy))),np.max(abs(cdef(xy1))),flush=True)
 for e,u in zip(es,vs.T):
  w=s.matvec(u.real)+1j*s.matvec(u.imag);q=dcomm(xy,n,u.real)+1j*dcomm(xy,n,u.imag);q1=dcomm(xy1,n,w.real)+1j*dcomm(xy1,n,w.imag);err=np.linalg.norm(op@u.real+1j*(op@u.imag)-e*u);print('EIG',e,err,np.sqrt(np.mean(abs(q)**2)),np.sqrt(np.mean(abs(q1)**2)),flush=True)
 np.savez_compressed('spectrum.npz',c=v,sign=a['sign'],R=R,eigenvalues=es,eigenvectors=vs,phase1=vec(s.out),phase2=vec(t.out),scales=[s.r,s.t,t.r,t.t],grid0=np.array([p[:2] for p in xy]),grid1=np.array([p[:2] for p in xy1]))
 E0,E1=embedding(s),embedding(t)
 def P(z):
  a,L=E1(z);b,M=E0(a);return b,M@L
 roots=[];valid=0
 for x in np.linspace(-.85,.85,9):
  for p in np.linspace(-2,2,17):
   z=np.array([x,p]);
   try:
    y,J=P(z);valid+=1
    for _ in range(30):
     e=y-z
     if np.linalg.norm(e,np.inf)<1e-10:break
     step=np.linalg.solve(J-np.eye(2),-e)
     for fac in 2.**-np.arange(15):
      zz=z+fac*step
      try:yy,JJ=P(zz)
      except ValueError:continue
      if np.linalg.norm(yy-zz)<np.linalg.norm(e):z,y,J=zz,yy,JJ;break
     else:break
    if np.linalg.norm(y-z,np.inf)<1e-9 and all(np.linalg.norm(z-a)>1e-6 for a in roots):
     roots.append(z);ev=np.linalg.eigvals(J);print('ROOT',z,'res',np.linalg.norm(y-z,np.inf),'eig',ev,'inv',1/ev,'det',np.linalg.det(J),flush=True)
   except (ValueError,np.linalg.LinAlgError):pass
 print('VALID',valid,'ROOTS',len(roots),flush=True)
if __name__=='__main__':main(sys.argv[1])
