from phase import *

def run(path,weight=100.,kmax=60,n=48):
 a=np.load(path);V=a["c"].copy();sg=int(a["sign"]);R=float(a["R"]);shape=V.shape;n=int(np.sqrt(shape[1]/2))-1;ref=np.tile(((-1.)**(np.arange(n+1)[:,None]+np.arange(n+1))).ravel(),2);pairs=[unpack(v,n,R) for v in V]
 tr=[points(a,11,.75,.5) for a in pairs];hr=[points(a,13,.78,.23) for a in pairs]
 def make(V):
  p=[unpack(v,n,R) for v in V];S=[Step(a,3,sg*(-1)**i,n,R) for i,a in enumerate(p)];T=np.array([vec(S[2].out)*ref,vec(S[0].out),vec(S[1].out)])
  data=[evalpts(a,x) for a,x in zip(p,tr)];hold=[evalpts(a,x)[0] for a,x in zip(p,hr)]
  return S,(T-V).ravel(),np.concatenate([a for a,b in data]),np.concatenate(hold),[b for a,b in data]
 S,f,g,h,ps=make(V);C=Cycle(unpack(V[0],n,R),3,3,sg,n,R);fd=C.output-V[0];print("DIRECT_BASE",np.linalg.norm(fd),flush=True);print('BASE',np.linalg.norm(f),np.linalg.norm(g),max(abs(h)),list(map(len,tr)),list(map(len,hr)),flush=True)
 def L(u):
  a,b,c=u.reshape(shape);return np.array([S[2].matvec(c)*ref,S[0].matvec(a),S[1].matvec(b)]).ravel()
 def D(u):return np.concatenate([tangent(a,n,R,b) for a,b in zip(ps,u.reshape(shape))])
 Q=[];F=[];B=[];FD=[];u=f/np.linalg.norm(f)
 for j in range(kmax):
  Q.append(u);z=L(u);F.append(u-z);B.append(D(u));a0=u.reshape(shape)[0];FD.append(a0-C.tangent(a0)[0]);q=np.array(Q)
  for _ in range(2):z-=q.T@(q@z)
  norm=np.linalg.norm(z)
  if norm<1e-13:break
  u=z/norm
 Q,F,B,FD=np.array(Q).T,np.array(F).T,np.array(B).T,np.array(FD).T;k=Q.shape[1];a=lstsq(np.vstack([F,FD,weight*B,0.1*np.eye(k)]),np.r_[f,fd,-weight*g,np.zeros(k)],cond=1e-12)[0];dv=(Q@a).reshape(shape);print('LINEAR',np.linalg.norm(f-F@a),np.linalg.norm(g+B@a),np.linalg.norm(dv),np.linalg.norm(fd-FD@a),flush=True)
 score=np.linalg.norm(np.r_[f,fd,weight*g]);
 for fac in [1,.5,.25,.125,.0625,.03125]:
  try:
   W=V+fac*dv;ss,ff,gg,hh,_=make(W);cc=Cycle(unpack(W[0],n,R),3,3,sg,n,R);dd=cc.output-W[0];merit=np.linalg.norm(np.r_[ff,dd,weight*gg]);print('TRY',fac,np.linalg.norm(ff),np.linalg.norm(gg),max(abs(hh)),merit,np.linalg.norm(dd),flush=True)
   if merit<score and np.linalg.norm(ff)<np.linalg.norm(f) and max(abs(hh))<=max(abs(h)) and np.linalg.norm(dd)<np.linalg.norm(fd):
    np.savez('hybrid.npz',c=W,sign=sg,R=R);print('ACCEPT',fac,[np.linalg.norm(a) for a in ff.reshape(shape)],flush=True)
    try:
     cc=Cycle(unpack(W[0],n,R),3,3,sg,n,R);d=cc.output-W[0];print('DIRECT_RESIDUAL',np.linalg.norm(d),cc.area,flush=True);hh=np.concatenate([evalpts(a,x)[0] for a,x in zip(cc.pairs[:-1],hr)]);print('DIRECT',np.linalg.norm(d),max(abs(hh)),cc.area,flush=True)
    except Exception as ex:print('DIRECT_REJECT',repr(ex),flush=True)
    break
  except Exception as ex:print('REJECT',fac,repr(ex),flush=True)
 else:print('NO STEP',flush=True)
if __name__=='__main__':run(sys.argv[1],float(sys.argv[2]),int(sys.argv[3]))
