import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.linalg import schur
from scipy.optimize import linear_sum_assignment
from scipy.special import ai_zeros
from scipy.interpolate import CubicSpline
import json
import scipy
K=3/8; T=.44; L=8; ORDER=16
SLOPE12=-42.559031428067026089017397151239606207686644871808
SLOPE14=-1001/640
H12_BASE=-1.9703921821953856554340697520112575222501004044282
BASE=np.array([0,0,.25,0,-.132714852449418445,0,0,0,-.480239340408515928,0,.491977358643351915])
rmax=np.array([(j+2)/(L+1) for j in range(L)])
NORMS=np.array([rmax[j]**(j+2)*(1-rmax[j])**(L-1-j) for j in range(L)])
def h(t,z):
 r=(t/T)**6
 v=np.polynomial.polynomial.polyval(t,BASE)+sum(z[j]*r**(j+2)*(1-r)**(L-1-j)/NORMS[j] for j in range(L))
 if ORDER==20:
  v=v+H12_BASE*t**12-(SLOPE12/SLOPE14)*z[0]/NORMS[0]*(t/T)**12*t*t
 return v
def potential(p,z,grid=4097):
 t=np.linspace(-T,T,grid); hh=h(t,z); x=t+hh
 if np.min(np.diff(x))<.15*2*T/(grid-1) or hh.min()<-.2 or hh.max()>.2:raise ValueError('invalid t branch')
 m=CubicSpline(x,hh,extrapolate=False);c=np.sin(x);y=x.copy()
 for n in range(1,7):
  y=m(y)
  if not np.all(np.isfinite(y)):raise ValueError('m domain')
  c+=(-1)**n*np.sin(y)
 if np.min(np.diff(c))<.15*2*T/(grid-1):raise ValueError('invalid C branch')
 b=CubicSpline(c,x,extrapolate=False);u=p/K;anti=b.antiderivative();v=2*K*(anti(u)-anti(0))
 if not np.all(np.isfinite(v)):raise ValueError('B domain')
 return v,b(u)
class Map:
 def __init__(self,N):
  j=np.arange(-(N//2),N//2+1); self.p=2*K*.39*j/N; self.hbar=2*K*.39/N;self.N=N
  F=np.exp(2j*np.pi*np.outer(j,j)/N)/np.sqrt(N);q=2*np.pi*j/N
  self.base=((F*np.exp(1j*K*(1-np.cos(q))/self.hbar))@F.conj().T)[::-1,:]
 def eig(self,z):
  v,b=potential(self.p,z);U=np.exp(1j*v/self.hbar)[:,None]*self.base
  S,Z=schur(U,output='complex');t=np.angle(np.diag(S));i=np.argsort(t);return t[i],Z[:,i],U,b
 def jac(self,z,Z,eps=1e-7):
  D=[]
  for j in range(L):
   dz=np.zeros(L);dz[j]=eps
   for _ in range(12):
    try:
     d=(potential(self.p,z+dz)[0]-potential(self.p,z-dz)[0])/(2*dz[j]);D.append(d);break
    except ValueError:dz*=.5
   else:raise ValueError("no valid derivative step")
  return (abs(Z)**2).T@np.array(D).T/self.hbar,np.array(D).T
def wrap(x):return np.angle(np.exp(1j*x))
def align(t,Z,t0,Z0):
 i,j=linear_sum_assignment(-abs(Z0.conj().T@Z)**2);return t0+wrap(t[j]-t0),Z[:,j],np.min(abs(np.sum(Z0.conj()*Z[:,j],axis=0))**2)
def run(N,kind,n=3,scale=1.):
 M=Map(N);z=np.zeros(L);t,Z,U,b=M.eig(z);t0=t.copy();D,_=M.jac(z,Z)
 shape=np.arange(n) if kind=='osc' else -ai_zeros(n)[0];shape=(shape-shape[0])/(shape[-1]-shape[0]);cand=[]
 for i in range(1,N-n-1):
  idx=np.arange(i,i+n);goal=t[i]+(t[i+n-1]-t[i])*shape;goal=t[idx]+scale*(goal-t[idx]);s=np.linalg.svd(D[idx],compute_uv=False)
  if min(np.diff(t[i-1:i+n+1]))>1e-4:cand.append((np.linalg.norm(np.linalg.pinv(D[idx])@(goal-t[idx])),i,goal,s))
 _,i,goal,s=min(cand,key=lambda c:c[0]);idx=np.arange(i,i+n)
 print('start',N,kind,n,scale,'idx',idx,'err',max(abs(goal-t[idx])),'sing',s,flush=True)
 trace=[];minov=1
 for it in range(40):
  err=goal-t[idx];trace.append(float(max(abs(err))))
  if trace[-1]<1e-10:break
  D,dv=M.jac(z,Z[:,idx]);step=np.linalg.lstsq(D,err,rcond=1e-10)[0]
  rate=min(1.,.1*M.hbar/max(1e-30,max(abs(dv@step))),.005/max(1e-30,max(abs(step))))
  for _ in range(25):
   try:
    zn=z+rate*step;tn,Vn,Un,bn=M.eig(zn);tn,Vn,ov=align(tn,Vn,t,Z)
    if np.linalg.norm(goal-tn[idx])<np.linalg.norm(err) and ov>.5:
     M.jac(zn,Vn[:,idx]) # keep a finite difference margin
     z,t,Z,U,b=zn,tn,Vn,Un,bn;minov=min(minov,ov);break
   except ValueError:pass
   rate*=.5
  else:break
 if trace[-1]!=float(max(abs(goal-t[idx]))):trace.append(float(max(abs(goal-t[idx]))))
 D,_=M.jac(z,Z[:,idx]);ss=np.linalg.svd(D,compute_uv=False)
 v1,_=potential(M.p,z,8193);v0,_=potential(M.p,z);disc=float(max(abs(v1-v0))/M.hbar)
 out=dict(order=ORDER,N=N,kind=kind,n=n,scale=scale,idx=idx.tolist(),initial=t0[idx].tolist(),target=goal.tolist(),final=t[idx].tolist(),trace=trace,z=z.tolist(),sv_initial=s.tolist(),sv_final=ss.tolist(),min_overlap=float(minov),unitarity=float(np.linalg.norm(U.conj().T@U-np.eye(N),2)),max_shift_R=float(max(abs(2*np.arcsin(M.p)-2*b))),grid_phase_error=disc)
 print(json.dumps(out),flush=True);return out
if __name__=='__main__':
 import argparse,sys
 parser=argparse.ArgumentParser()
 parser.add_argument('--order',type=int,choices=[16,20],default=16)
 parser.add_argument('--phases',type=int,default=3)
 parser.add_argument('--scale',type=float,default=1.)
 parser.add_argument('--N',type=int,nargs='+',default=[63,95])
 args=parser.parse_args();ORDER=args.order
 print('versions',sys.version,np.__version__,scipy.__version__,flush=True)
 for N in args.N:
  for kind in ('osc','airy'):
   try:run(N,kind,args.phases,args.scale)
   except ValueError as e:print(json.dumps(dict(order=ORDER,N=N,kind=kind,n=args.phases,scale=args.scale,error=str(e))),flush=True)
