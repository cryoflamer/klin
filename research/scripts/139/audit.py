import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'138'))
sys.path.append('/tmp/klin138')
from cycle import *
def loadseed(path,n):
 a=np.load(path);R=float(a['R']);s=int(a['sign']);old=int(np.sqrt(a['c'].size/2))-1;c=np.zeros((2,n+1,n+1));c[:,:old+1,:old+1]=a['c'].reshape(2,old+1,old+1);return unpack(c.ravel(),n,R),s,R

def audit(m,n,path):
 p,s,R=loadseed(path,n);C=Cycle(p,m,2 if m%2==0 else 3,s,n,R);v=vec(p);print('CYCLE',m,n,np.linalg.norm(C.output-v),C.area,[res(a[0]) for a in C.pairs[:-1]],flush=True)
 pts=[joins(a,pts_at(a,12,.76)) for a in C.pairs[:-1]];print('COMM',list(map(len,pts)),[np.max(abs(cdef(a))) for a in pts],flush=True)
 x=np.linspace(-.9*R,.9*R,19);b=unpack(C.output,n,R);print('GRID',np.max(abs(np.array([[a.eval(i,j)-d.eval(i,j) for i in x for j in x] for a,d in zip(p,b)])),axis=1),flush=True)
 print('RAW', [np.max(abs(t.raw-t.raw[:,::-1,::-1].transpose(0,2,1))) for t in C.steps], [t.v[1]+t.v[2] for t in C.steps],flush=True)
 op=LinearOperator((len(v),len(v)),matvec=lambda u:C.tangent(u)[0],dtype=float);rng=np.random.default_rng(139);evs,vs=eigs(op,k=5,which='LM',tol=1e-9,maxiter=150,v0=rng.normal(size=len(v)))
 for e,u in zip(evs,vs.T):
  _,rr=C.tangent(u.real);_,ii=C.tangent(u.imag);d=[np.sqrt(np.mean(abs(dcomm(a,n,R,b)+1j*dcomm(a,n,R,c))**2)) for a,b,c in zip(pts,rr,ii)];print('EIG',e,np.linalg.norm(op@u.real+1j*(op@u.imag)-e*u),d,flush=True)
if __name__=='__main__':audit(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
