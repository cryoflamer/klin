from phase import *

def run(path,weight=100.,kmax=60,n=48):
 p,sg,R=loadseed(path,n);C=Cycle(p,3,3,sg,n,R);ref=C.reflect;V=np.array([vec(a) for a in C.pairs[:-1]]);shape=V.shape
 tr=[points(a,11,.75,.5) for a in C.pairs[:-1]];hr=[points(a,13,.78,.23) for a in C.pairs[:-1]]
 def make(V):
  p=[unpack(v,n,R) for v in V];S=[Step(a,3,sg*(-1)**i,n,R) for i,a in enumerate(p)];T=np.array([vec(S[2].out)*ref,vec(S[0].out),vec(S[1].out)])
  data=[evalpts(a,x) for a,x in zip(p,tr)];hold=[evalpts(a,x)[0] for a,x in zip(p,hr)]
  return S,(T-V).ravel(),np.concatenate([a for a,b in data]),np.concatenate(hold),[b for a,b in data]
 S,f,g,h,ps=make(V);print('BASE',np.linalg.norm(f),np.linalg.norm(g),max(abs(h)),list(map(len,tr)),list(map(len,hr)),flush=True)
 def L(u):
  a,b,c=u.reshape(shape);return np.array([S[2].matvec(c)*ref,S[0].matvec(a),S[1].matvec(b)]).ravel()
 def D(u):return np.concatenate([tangent(a,n,R,b) for a,b in zip(ps,u.reshape(shape))])
 # Block derivative check in a reproducible symmetric low-degree direction.
 rng=np.random.default_rng(143);u=np.zeros((3,2,n+1,n+1));u[:,:,:3,:3]=rng.normal(size=(3,2,3,3));u=np.array([[sym(a) for a in b] for b in u]).ravel();u/=np.linalg.norm(u);eps=1e-7
 fp=make(V+eps*u.reshape(shape))[1];fm=make(V-eps*u.reshape(shape))[1];d=L(u)-u;print('FD',np.linalg.norm((fp-fm)/(2*eps)-d)/np.linalg.norm(d),flush=True)
 Q=[];F=[];B=[];u=f/np.linalg.norm(f)
 for j in range(kmax):
  Q.append(u);z=L(u);F.append(u-z);B.append(D(u));q=np.array(Q)
  for _ in range(2):z-=q.T@(q@z)
  norm=np.linalg.norm(z)
  if norm<1e-13:break
  u=z/norm
 Q,F,B=np.array(Q).T,np.array(F).T,np.array(B).T;k=Q.shape[1];a=lstsq(np.vstack([F,weight*B,1e-3*np.eye(k)]),np.r_[f,-weight*g,np.zeros(k)],cond=1e-12)[0];dv=(Q@a).reshape(shape);print('LINEAR',np.linalg.norm(f-F@a),np.linalg.norm(g+B@a),np.linalg.norm(dv),flush=True)
 score=np.linalg.norm(np.r_[f,weight*g]);
 for fac in [1,.5,.25,.125,.0625,.03125]:
  try:
   W=V+fac*dv;ss,ff,gg,hh,_=make(W);merit=np.linalg.norm(np.r_[ff,weight*gg]);print('TRY',fac,np.linalg.norm(ff),np.linalg.norm(gg),max(abs(hh)),merit,flush=True)
   if merit<score and np.linalg.norm(ff)<np.linalg.norm(f) and max(abs(hh))<=max(abs(h)):
    np.savez('multiple.npz',c=W,sign=sg,R=R);print('ACCEPT',fac,[np.linalg.norm(a) for a in ff.reshape(shape)],flush=True)
    try:
     cc=Cycle(unpack(W[0],n,R),3,3,sg,n,R);d=cc.output-W[0];hh=np.concatenate([evalpts(a,x)[0] for a,x in zip(cc.pairs[:-1],hr)]);print('DIRECT',np.linalg.norm(d),max(abs(hh)),cc.area,flush=True)
    except Exception as ex:print('DIRECT_REJECT',repr(ex),flush=True)
    break
  except Exception as ex:print('REJECT',fac,repr(ex),flush=True)
 else:print('NO STEP',flush=True)
if __name__=='__main__':run(sys.argv[1],float(sys.argv[2]),int(sys.argv[3]))
