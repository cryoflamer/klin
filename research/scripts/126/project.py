import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'125'))
from check import *
from scipy.linalg import lstsq

def coeffs(P,c):
 n=len(c);R=P.R
 cs=[c,ch.chebder(c,axis=0)/R,ch.chebder(c,axis=1)/R,ch.chebder(c,2,axis=0)/R**2,ch.chebder(ch.chebder(c,axis=0),axis=1)/R**2,ch.chebder(c,2,axis=1)/R**2];P.cs=np.array([np.pad(a,((0,n-a.shape[0]),(0,n-a.shape[1]))) for a in cs])

def basis(n,d):
 out=[];weights=[]
 for i in range(d+1):
  for j in range(i,d+1-i):
   if i+j==0:continue
   c=np.zeros((n+1,n+1));c[i,j]=1;c[j,i]+=(-1)**(i+j);c/=np.linalg.norm(c);out.append(c);weights.append((1+i+j)**2)
 return np.array(out),np.array(weights)

def jet(x,z,R,bs):
 n=len(bs[0]);a=ch.chebvander(x/R,n-1).ravel();b=ch.chebvander(z/R,n-1).ravel();da=np.r_[0.,[i*np.sin(i*np.arccos(np.clip(x/R,-1,1)))/np.sin(np.arccos(np.clip(x/R,-1,1)))/R for i in range(1,n)]] if abs(x/R)<1-1e-12 else np.r_[0.,[i*i*(1 if x>0 else (-1)**(i-1))/R for i in range(1,n)]];db=np.r_[0.,[i*np.sin(i*np.arccos(np.clip(z/R,-1,1)))/np.sin(np.arccos(np.clip(z/R,-1,1)))/R for i in range(1,n)]] if abs(z/R)<1-1e-12 else np.r_[0.,[i*i*(1 if z>0 else (-1)**(i-1))/R for i in range(1,n)]]
 return np.array([np.einsum('i,kij,j->k',u,bs,v) for u,v in [(a,b),(da,b),(a,db)]])

def join(A,B,x,z):
 def f(y):return A.eval(x,y)[2]+B.eval(y,z)[1]
 R=min(A.R,B.R);ys=np.linspace(-.98*R,.98*R,33);fs=[f(y) for y in ys];roots=[]
 for a,b,fa,fb in zip(ys[:-1],ys[1:],fs[:-1],fs[1:]):
  if fa*fb<0:
   y=brentq(f,a,b,xtol=1e-14);v=A.eval(x,y);w=B.eval(y,z);D=v[5]+w[3]
   if D>0 and v[4]<0 and w[4]<0:roots.append((y,v,w,D))
 if len(roots)!=1:raise ValueError('join')
 return roots[0]

def data(A,B,pts,bs=None):
 res=[];rows=[];used=[]
 for x,z in pts:
  try:y,v,w,D=join(A,B,x,z);Y,V,W,E=join(B,A,x,z)
  except ValueError:continue
  res.append([v[1]-V[1],w[2]-W[2]]);used.append((x,z))
  if bs is not None:
   a=jet(x,y,A.R,bs);b=jet(y,z,A.R,bs);c=jet(x,Y,A.R,bs);d=jet(Y,z,A.R,bs)
   # first and last endpoint gradient variations, including join displacement
   rows.append(np.array([np.r_[a[1]-v[4]*a[2]/D+V[4]*d[1]/E, -v[4]*b[1]/D-c[1]+V[4]*c[2]/E],np.r_[-w[4]*a[2]/D-d[2]+W[4]*d[1]/E,b[2]-w[4]*b[1]/D+W[4]*c[2]/E]]))
 return np.array(res),np.array(rows),used

def stat(v):return np.max(abs(v)),np.sqrt(np.mean(v*v))
def project(A,B,d,lam):
 n=len(A.cs[0])-1;bs,wt=basis(n,d);k=len(bs);train=[(x,z) for x in np.linspace(-.8,.8,13) for z in np.linspace(-.8,.8,13)];test=[(x,z) for x in np.linspace(-.76,.76,12) for z in np.linspace(-.76,.76,12)];v,M,pts=data(A,B,train,bs);vv,_,hold=data(A,B,test);old=[p.cs[0].copy() for p in (A,B)]
 # fixed sample sets during optimization; regularization against changing coefficients
 for _ in range(2):
  v,M,_=data(A,B,pts,bs);M=M.reshape(-1,2*k);rhs=-v.ravel();u=lstsq(np.vstack([M,lam*np.diag(np.tile(wt,2))]),np.r_[rhs,np.zeros(2*k)],lapack_driver='gelsd')[0];current=[p.cs[0].copy() for p in (A,B)]
  for fac in [1,.5,.25,.125]:
   for j,p in enumerate((A,B)):coeffs(p,current[j]+fac*np.einsum('k,kij->ij',u[j*k:(j+1)*k],bs))
   new,_,_=data(A,B,pts)
   if len(new)==len(pts) and stat(new)[1]<stat(v)[1]:break
  else:
   for j,p in enumerate((A,B)):coeffs(p,current[j]);
   break
 new,_,_=data(A,B,pts);hh,_,_=data(A,B,hold);change=max(np.linalg.norm(p.cs[0]-c) for p,c in zip((A,B),old));print('PROJ',d,lam,len(pts),len(hold),*stat(vv),*stat(hh),*stat(new),change,flush=True)
 return A,B
if __name__=='__main__':
 d=int(sys.argv[1]);lam=float(sys.argv[2]);R=.95;n=32;A,B=load(sys.argv[3],n,R,True);comm(A,B)
 for j in range(5):
  try:
   A,B=step(A,B,4,n,R,(-1)**j,True,True);comm(A,B)
   if j<4:project(A,B,d,lam);comm(A,B)
  except Exception as e:print('FAIL',j,repr(e),flush=True);break
