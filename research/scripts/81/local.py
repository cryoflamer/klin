from sweep import *
from itertools import permutations

def cubic(k):
 P,t,G,c=geom(k);z=np.array([P,t]);M=np.eye(2);H=np.zeros((2,2,2))
 for _ in range(5):
  p,t=z;u=k*np.sin(t)-p; a=np.array([-1,k*np.cos(t)]); A=np.stack([a,2*a/np.sqrt(1-u*u)-[0,1]])
  B=np.zeros((2,2,2));B[0,1,1]=-k*np.sin(t);B[1]=2*B[0]/np.sqrt(1-u*u)+2*u*np.outer(a,a)/(1-u*u)**1.5
  H=np.einsum('ij,jab->iab',A,H)+np.einsum('ijk,ja,kb->iab',B,M,M);M=A@M;z=np.array([u,2*np.arcsin(u)-t])
 C=np.linalg.cholesky(G).T;S=np.linalg.inv(C);R=C@M@S
 T=np.einsum('ij,jab,ac,bd->icd',np.linalg.inv(R)@C,H,S,S)/2
 a=-T[1,0,0]/3;b=T[0,0,0];c=T[0,0,1];d=T[0,1,1]/3
 assert np.max(abs(T[1,0,1]+b))<1e-8 and abs(T[1,1,1]+c)<1e-8
 N=12;A=np.diag(np.sqrt(np.arange(1,N)),1);Q=(A+A.T)/np.sqrt(2);P=(A-A.T)/(1j*np.sqrt(2))
 HH=a*Q@Q@Q+b*(Q@Q@P+Q@P@Q+P@Q@Q)/3+c*(P@P@Q+P@Q@P+Q@P@P)/3+d*P@P@P
 var=np.sum(abs(HH[:,:2])**2,axis=0)-abs(np.diag(HH)[:2])**2
 print('cubic',k,'coeff',a,b,c,d,'var',var,'scale',1/var,'det',np.linalg.det(R),'symplerr',np.linalg.norm(R.T@R-np.eye(2)),flush=True)
 return var
if __name__=='__main__':
 for k in [1.49746,1.497]:
  v=cubic(k)
  for h in [1e-5,5e-6,2.5e-6]:
   ac,_=run(k,h,T=1);print('ratio',k,h,(1-abs(ac[1])**2)/h/v,flush=True)
