from phase import *
a=np.load('correction5.npz');V=a['c'];W=V+a['dv']+a['acc'];sg=int(a['sign']);R=float(a['R']);shape=V.shape;n=int(np.sqrt(shape[1]/2))-1;ref=np.tile(((-1.)**(np.arange(n+1)[:,None]+np.arange(n+1))).ravel(),2)
p=[unpack(u,n,R) for u in V];tr=[points(a,11,.75,.5) for a in p];hr=[points(a,13,.78,.23) for a in p];vr=[points(a,12,.77,.61) for a in p]
assert [list(map(len,x)) for x in [tr,hr,vr]]==[[43,99,93],[69,127,112],[58,115,96]]
p=[unpack(u,n,R) for u in W];S=[Step(a,3,sg*(-1)**i,n,R) for i,a in enumerate(p)];A=Step(S[0].out,3,-sg,n,R);B=Step(A.out,3,sg,n,R);M=Step(S[1].out,3,sg,n,R)
f=np.array([vec(S[2].out)*ref-W[0],vec(S[0].out)-W[1],vec(S[1].out)-W[2]])
h=np.array([f[0],(vec(B.out)-vec(M.out))*ref,(vec(M.out)-vec(S[2].out))*ref]);d=vec(B.out)*ref-W[0];assert np.linalg.norm(h.sum(axis=0)-d)<1e-12
def g(p,pts):return np.concatenate([evalpts(a,b)[0] for a,b in zip(p,pts)])
dp=[p[0],S[0].out,A.out];gg=g(p,tr);gd=g(dp,tr);hh=max(abs(g(p,hr)));dh=max(abs(g(dp,hr)));vi=max(abs(g(p,vr)));vd=max(abs(g(dp,vr)));F=np.r_[f.ravel(),h.ravel(),d,100*gg,300*gd];b=np.load('audit_0.05.npz')['basevec'];nf=f.size;nh=h.size;nd=d.size
print('TRIAL',np.linalg.norm(f),np.linalg.norm(h,axis=1),np.linalg.norm(d),np.linalg.norm(gg),np.linalg.norm(gd),hh,dh,vi,vd,np.linalg.norm(F),np.linalg.norm(b),flush=True)
ok=np.linalg.norm(F)<np.linalg.norm(b) and np.linalg.norm(f)<np.linalg.norm(b[:nf]) and np.linalg.norm(h)<np.linalg.norm(b[nf:nf+nh]) and np.linalg.norm(d)<np.linalg.norm(b[nf+nh:nf+nh+nd]) and np.linalg.norm(gd)<np.linalg.norm(b[-len(gd):])/300 and max(hh,dh)<=1.4458730213107174e-7 and max(vi,vd)<=1.3433677004126565e-7
print('ACCEPT',ok,flush=True)
if ok:np.savez('alternative.npz',c=W,sign=sg,R=R)
