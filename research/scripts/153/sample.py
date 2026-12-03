from phase import *

a=np.load('/tmp/klin152/correction.npz');V=a['c'];v=a['dv'];sg=int(a['sign']);R=float(a['R']);shape=V.shape;n=int(np.sqrt(shape[1]/2))-1;ref=np.tile(((-1.)**(np.arange(n+1)[:,None]+np.arange(n+1))).ravel(),2)
p=[unpack(u,n,R) for u in V];tr=[points(a,11,.75,.5) for a in p];hr=[points(a,13,.78,.23) for a in p]
assert list(map(len,tr))==[43,99,93] and list(map(len,hr))==[69,127,112]
e=float(sys.argv[1]);sign=int(sys.argv[2]);W=V+sign*e*v;p=[unpack(u,n,R) for u in W];S=[Step(a,3,sg*(-1)**i,n,R) for i,a in enumerate(p)];A=Step(S[0].out,3,-sg,n,R);B=Step(A.out,3,sg,n,R);M=Step(S[1].out,3,sg,n,R)
f=np.array([vec(S[2].out)*ref-W[0],vec(S[0].out)-W[1],vec(S[1].out)-W[2]])
h=np.array([f[0],(vec(B.out)-vec(M.out))*ref,(vec(M.out)-vec(S[2].out))*ref]);d=vec(B.out)*ref-W[0];assert np.linalg.norm(h.sum(axis=0)-d)<1e-12
def g(p,pts):return np.concatenate([evalpts(a,b)[0] for a,b in zip(p,pts)])
dp=[p[0],S[0].out,A.out];rf=np.r_[f.ravel(),h.ravel(),d,100*g(p,tr),300*g(dp,tr)];cv=np.r_[g(p,hr),g(dp,hr)];np.savez(f'curv_{e}_{sign}.npz',V=V,dv=v,g=cv,f=rf);print('SAVED',e,sign,flush=True)
