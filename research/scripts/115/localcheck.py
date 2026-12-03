import numpy as np
from scipy.linalg import null_space,solve,eigvalsh
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'113'))
from geometric import Cell,KS

def constraints(cell,t,kind):
 s=cell.m*(np.arange(cell.b)+.5)+np.asarray(t)
 if kind=='linear':
  C=np.zeros((cell.b,cell.q));Cp=C.copy();Cpp=C.copy();i=np.floor(s).astype(int);f=s-i;r=np.arange(cell.b);C[r,i%cell.q]=1-f;C[r,(i+1)%cell.q]=f;Cp[r,i%cell.q]=-1;Cp[r,(i+1)%cell.q]=1
 else:
  a=(s[:,None,None]-cell.j[None,:,None])*cell.freq[None,None,:];C=np.cos(a).mean(axis=2);Cp=-(np.sin(a)*cell.freq).mean(axis=2);Cpp=-(np.cos(a)*cell.freq**2).mean(axis=2)
 return C,Cp,Cpp

def root(cell,t,k,kind):
 C,Cp,Cpp=constraints(cell,t,kind);Z=null_space(C);P=C.T@np.linalg.inv(C@C.T);u=P@(-np.asarray(t)/cell.m)+Z@(Z.T@cell.u)
 for it in range(60):
  W,g,H,dx=cell.obs(u,k);f=Z.T@g;err=max(abs(f))
  if err<3e-15:break
  step=Z@solve(Z.T@H@Z,-f,assume_a='sym')
  for j in range(25):
   w=u+step*2.**(-j)
   if max(abs(Z.T@cell.obs(w,k)[1]))<err:break
  else:raise ValueError('damping')
  u=w
 else:raise ValueError('iterations')
 cell.u=u;mu=P.T@g;b=1/cell.m+Cp@u;n=cell.b;A=np.block([[H,-C.T],[C,np.zeros((n,n))]]);rhs=np.vstack([Cp.T*mu,-np.diag(b)]);r=solve(A,rhs);up=r[:cell.q];mup=r[cell.q:];HH=-b[:,None]*mup-mu[:,None]*(Cp@up+np.diag(Cpp@u));return HH,-mu*b,err,eigvalsh(Z.T@H@Z)[0],min(dx)
if __name__=='__main__':
 for m,K in enumerate(KS,4):
  for kind in ['fourier','linear']:
   n=4;c=Cell(m,K,n);t=np.linspace(-.12,.12,n)+.17
   for k in np.linspace(0,K,101):root(c,t,k,kind)
   HH,F,err,e,dx=root(c,t,K,kind);FD=np.zeros_like(HH);eps=1e-5
   for j in range(n):
    z=np.zeros(n);z[j]=eps;FD[:,j]=(root(c,t+z,K,kind)[1]-root(c,t-z,K,kind)[1])/(2*eps)
   ix=np.arange(n);dd=(ix[:,None]-ix)%n;near=(dd==1)|(dd==n-1);far=(dd!=0)&~near;print(m,kind,'near',max(abs(HH[near])),'far',max(abs(HH[far])),'ratio',max(abs(HH[far]))/max(abs(HH[near])),'sym',max(abs(HH-HH.T).flat),'fd',max(abs(HH-FD).flat),'res',err,'eig',e,'dx',dx,flush=True)
