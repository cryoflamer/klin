from phase import *
from scipy.linalg import lstsq

def main(path,n=48):
 p,sg,R=loadseed(path,n);v=vec(p);C=Cycle(p,3,3,sg,n,R)
 tr=[points(a,11,.75,.5) for a in C.pairs[:-1]];hr=[points(a,13,.78,.23) for a in C.pairs[:-1]]
 def measure(C,v):
  data=[evalpts(a,x) for a,x in zip(C.pairs,tr)];hold=[evalpts(a,x)[0] for a,x in zip(C.pairs,hr)]
  return C.output-v,np.concatenate([a for a,b in data]),np.concatenate(hold),[b for a,b in data]
 f,g,h,ps=measure(C,v);print('BASE',np.linalg.norm(f),np.linalg.norm(g),max(abs(g)),max(abs(h)),C.area, list(map(len,tr)),list(map(len,hr)),flush=True)
 op=LinearOperator((len(v),len(v)),matvec=lambda u:C.tangent(u)[0],dtype=float)
 E,U=eigs(op,k=2,which='LM',tol=1e-9,v0=np.random.default_rng(142).normal(size=len(v)))
 ix=np.argsort(-abs(E));E=E[ix].real;U=U[:,ix].real
 D=[];F=[]
 for i,u in enumerate(U.T):
  z,us=C.tangent(u);d=np.concatenate([tangent(a,n,R,b) for a,b in zip(ps,us)]);D.append(d);F.append(u-z)
  a=-d@g/(d@d);print('MODE',E[i],a,'phase remaining',np.linalg.norm(g+a*d)/np.linalg.norm(g),'cycle remaining',np.linalg.norm(f-a*(u-z))/np.linalg.norm(f),flush=True)
 D=np.array(D).T;F=np.array(F).T
 for k,w in [(1,0),(2,0),(2,1000)]:
  # w=0: commutator-only correction; w>0 joint objective
  a=lstsq(D[:,:k],-g)[0] if w==0 else lstsq(np.vstack([F[:,:k],w*D[:,:k]]),np.r_[f,-w*g])[0]
  dv=U[:,:k]@a;print('FIT',k,w,a,'lin',np.linalg.norm(f-F[:,:k]@a),np.linalg.norm(g+D[:,:k]@a),flush=True)
  for fac in [1,.5,.25]:
   try:
    vv=v+fac*dv;cc=Cycle(unpack(vv,n,R),3,3,sg,n,R);ff,gg,hh,_=measure(cc,vv);print('TEST',k,w,fac,np.linalg.norm(ff),np.linalg.norm(gg),max(abs(gg)),max(abs(hh)),cc.area,flush=True)
    if np.linalg.norm(ff)<np.linalg.norm(f) and max(abs(hh))<max(abs(h)):
     np.savez(f'modes{k}_{w}.npz',c=vv,sign=sg,R=R);break
   except Exception as ex:print('REJECT',k,w,fac,repr(ex),flush=True)
if __name__=='__main__':main(sys.argv[1])
