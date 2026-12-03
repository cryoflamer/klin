import project as pr
from project import *

def diagonal_basis(n,d):
 bs,wt=pr.original_basis(n,d)
 out=[];weights=[]
 for c,w in zip(bs,wt):
  c=c.copy();c[0,0]-=ch.chebval2d(0.,0.,c)
  # (X/R-Z/R)^2 times the symmetric polynomial; preserve diagonal and anchor Hessian.
  a=np.zeros_like(c);b=np.zeros_like(c);e=np.zeros_like(c)
  for i in range(n+1):
   for j in range(n+1):
    if c[i,j]!=0:
     aa=ch.chebmul([0.,0.,.5],np.eye(n+1)[i]);bb=ch.chebmul([0.,0.,.5],np.eye(n+1)[j]);ax=ch.chebmul([0.,1.],np.eye(n+1)[i]);bz=ch.chebmul([0.,1.],np.eye(n+1)[j]);a[:len(aa),j]+=c[i,j]*aa;b[i,:len(bb)]+=c[i,j]*bb;e[:len(ax),:len(bz)]+=c[i,j]*np.outer(ax,bz)
  z=c+a+b-2*e;nn=np.linalg.norm(z)
  if nn>1e-14:out.append(z/nn);weights.append(w)
 return np.array(out),np.array(weights)

if __name__=='__main__':
 pr.original_basis=pr.basis;pr.basis=diagonal_basis
 d=int(sys.argv[1]);lam=float(sys.argv[2]);R=.95;n=32;A,B=load(sys.argv[3],n,R,True);comm(A,B)
 for j in range(5):
  try:
   A,B=step(A,B,4,n,R,(-1)**j,True,True);comm(A,B)
   if j<4:
    x=np.linspace(-R,R,65);old=np.array([[p.eval(t,t)[0] for t in x] for p in (A,B)]);jet0=np.array([p.eval(0.,0.) for p in (A,B)])
    pr.project(A,B,d,lam);comm(A,B)
    new=np.array([[p.eval(t,t)[0] for t in x] for p in (A,B)]);jet1=np.array([p.eval(0.,0.) for p in (A,B)]);print('DIAG',np.max(abs(old-new)),np.max(abs(jet1-jet0)),flush=True)
  except Exception as e:print('FAIL',j,repr(e),flush=True);break
