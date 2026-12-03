import sys
from pathlib import Path
sys.path[:0]=[str(Path(__file__).resolve().parent.parent/'129'),'/tmp/klin129','/tmp/klin126']
from physical import *

def resize(seed,n,R):
 a=np.load(seed);old=int(np.sqrt(len(a['c'])/2))-1
 pair=unpack(a['c'],old,.95);x=nodes(n,R)
 if R==.95 and n>=old:
  c=np.zeros((2,n+1,n+1));c[:,:old+1,:old+1]=a['c'].reshape(2,old+1,old+1);pair=unpack(c.ravel(),n,R)
 else:pair=[Poly(np.array([[p.eval(i,j)[0] for j in x] for i in x]),R,True) for p in pair]
 return pair,int(a['sign'])
if __name__=='__main__':
 seed,n,R=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]);pair,sign=resize(seed,n,R)
 s,t=cycle(pair,sign,n);v=vec(pair);f=vec(t.out)-v
 print('CHECK',n,R,np.linalg.norm(f),res(pair[0]),res(s.out[0]),1/np.sqrt(s.area*t.area),s.ext,t.ext,flush=True)
 x=np.linspace(-.9*R/.95,.9*R/.95,19);err=np.max(abs(np.array([[p.eval(i,j)-q.eval(i,j) for i in x for j in x] for p,q in zip(pair,t.out)])),axis=1);print('GRID',err,flush=True)
 op=LinearOperator((len(v),len(v)),matvec=lambda u:t.matvec(s.matvec(u)),dtype=float);evs,vs=eigs(op,k=7,which='LM',tol=1e-9,maxiter=150)
 pts=comm_joins(*pair);pts1=comm_joins(*s.out);print('COMM',len(pts),len(pts1),np.max(abs(cdef(pts))),np.max(abs(cdef(pts1))),flush=True)
 for e,u in zip(evs,vs.T):
  d=dcomm(pts,pair,n,R,u.real)+1j*dcomm(pts,pair,n,R,u.imag);print('EIG',e,np.linalg.norm(op@u.real+1j*(op@u.imag)-e*u),np.sqrt(np.mean(abs(d)**2)),flush=True)
 np.savez(f'padded{n}_{R}.npz',c=v,sign=sign)
