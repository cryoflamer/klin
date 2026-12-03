import sys
from pathlib import Path
base=Path(__file__).resolve().parent.parent
for name in ('131','129','126','125','130'):
 sys.path.insert(0,str(base/name));sys.path.append('/tmp/klin'+name)
from resolution import *

def align(seed,n):
 p,sign=resize(seed,n,.95)
 if sign==-1:
  signs=(-1.)**(np.arange(n+1)[:,None]+np.arange(n+1));p=[fromc(a.cs[0]*signs,.95) for a in p];sign=1
 return p,sign

def audit(seed,n,spectrum):
 pair,sign=align(seed,n);s,t=cycle(pair,sign,n);v=vec(pair);f=vec(t.out)-v
 print('CHECK',n,np.linalg.norm(f),res(pair[0]),res(s.out[0]),1/np.sqrt(s.area*t.area),s.ext,t.ext,s.err,t.err,flush=True)
 x=np.linspace(-.9,.9,19);err=np.max(abs(np.array([[p.eval(i,j)-q.eval(i,j) for i in x for j in x] for p,q in zip(pair,t.out)])),axis=1);print('GRID',err,flush=True)
 pts=comm_joins(*pair);pts1=comm_joins(*s.out);print('COMM',len(pts),len(pts1),np.max(abs(cdef(pts))),np.max(abs(cdef(pts1))),flush=True)
 if spectrum:
  op=LinearOperator((len(v),len(v)),matvec=lambda u:t.matvec(s.matvec(u)),dtype=float);rng=np.random.default_rng(137);evs,vs=eigs(op,k=5,which='LM',tol=1e-9,maxiter=150,v0=rng.normal(size=len(v)))
  for e,u in zip(evs,vs.T):
   d=dcomm(pts,pair,n,.95,u.real)+1j*dcomm(pts,pair,n,.95,u.imag);print('EIG',e,np.linalg.norm(op@u.real+1j*(op@u.imag)-e*u),np.sqrt(np.mean(abs(d)**2)),flush=True)
 return pair,sign
if __name__=='__main__':
 n=int(sys.argv[1]);p,sign=audit(sys.argv[2],n,bool(int(sys.argv[3])));np.savez(sys.argv[4],c=vec(p),sign=sign)
