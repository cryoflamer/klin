import numpy as np
from scipy.linalg import solve
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'113'))
from geometric import Cell,KS,TW

def exact(cell,t):
 W,F,e,err,dx,con=cell.root(t,cell.K);u=cell.u; t=np.array(t);s=cell.m*(np.arange(cell.b)+.5)+t;ang=(s[:,None,None]-cell.j[None,:,None])*cell.freq[None,None,:];C=np.cos(ang).mean(axis=2);Cp=-(np.sin(ang)*cell.freq).mean(axis=2);Cpp=-(np.cos(ang)*cell.freq**2).mean(axis=2);_,g,H,_=cell.obs(u,cell.K);mu=solve(C@C.T,C@g,assume_a='pos');b=1/cell.m+Cp@u;B=cell.b
 A=np.block([[H,-C.T],[C,np.zeros((B,B))]]);rhs=np.vstack([Cp.T*mu,-np.diag(b)]);r=solve(A,rhs);up=r[:cell.q];mup=r[cell.q:];HH=-b[:,None]*mup-mu[:,None]*(Cp@up+np.diag(Cpp@u));return HH,err,e,dx
if __name__=='__main__':
 for m,K in enumerate(KS,4):
  for n in [4,5,6]:
   c=Cell(m,K,n);c.init();u=np.linspace(-.12,.12,n);t=u+.17;HH,err,e,dx=exact(c,t);FD=np.zeros_like(HH);eps=1e-5
   for j in range(n):
    z=np.zeros(n);z[j]=eps;FD[:,j]=(c.root(t+z,K)[1]-c.root(t-z,K)[1])/(2*eps)
   ix=np.arange(n);dd=(ix[:,None]-ix)%n;near=(dd==1)|(dd==n-1);far=(dd!=0)&~near;print(m,n,'near',max(abs(HH[near])),'far',max(abs(HH[far])),'ratio',max(abs(HH[far]))/max(abs(HH[near])),'sym',max(abs(HH-HH.T).flat),'fd',max(abs(HH-FD).flat),'res',err,'eig',e,'dx',dx,flush=True)
