from phase import *
if __name__=='__main__':
 m,n=int(sys.argv[1]),int(sys.argv[2]);p,sign,R=loadseed(sys.argv[3],n);C=Cycle(p,m,2 if m%2==0 else 3,sign,n,R);v=vec(p);print('CYCLE',m,n,np.linalg.norm(C.output-v),C.area,flush=True)
 pts=[points(a,13,.78,.23) for a in C.pairs[:-1]];dd=[evalpts(a,x) for a,x in zip(C.pairs,pts)];print('PHASE',list(map(len,pts)),[np.max(abs(a)) for a,b in dd],flush=True)
 x=np.linspace(-.9*R,.9*R,19);b=unpack(C.output,n,R);print('GRID',np.max(abs(np.array([[a.eval(i,j)-d.eval(i,j) for i in x for j in x] for a,d in zip(p,b)])),axis=1),flush=True)
 op=LinearOperator((len(v),len(v)),matvec=lambda u:C.tangent(u)[0],dtype=float);rng=np.random.default_rng(140);evs,vs=eigs(op,k=5,which='LM',tol=1e-9,maxiter=150,v0=rng.normal(size=len(v)))
 for e,u in zip(evs,vs.T):
  _,rr=C.tangent(u.real);_,ii=C.tangent(u.imag);d=[np.sqrt(np.mean(abs(tangent(b,n,R,h)+1j*tangent(b,n,R,k))**2)) for (_,b),h,k in zip(dd,rr,ii)];print('EIG',e,np.linalg.norm(op@u.real+1j*(op@u.imag)-e*u),d,flush=True)
