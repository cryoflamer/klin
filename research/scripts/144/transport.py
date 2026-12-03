from phase import *

def run(path,weight=100.,kmax=40,ridge=.1):
 a=np.load(path);V=a['c'].copy();sg=int(a['sign']);R=float(a['R']);shape=V.shape;n=int(np.sqrt(shape[1]/2))-1;ref=np.tile(((-1.)**(np.arange(n+1)[:,None]+np.arange(n+1))).ravel(),2)
 def state(V):
  p=[unpack(v,n,R) for v in V];S=[Step(a,3,sg*(-1)**i,n,R) for i,a in enumerate(p)]
  A=Step(S[0].out,3,-sg,n,R);B=Step(A.out,3,sg,n,R);M=Step(S[1].out,3,sg,n,R)
  f=np.array([vec(S[2].out)*ref-V[0],vec(S[0].out)-V[1],vec(S[1].out)-V[2]])
  h=np.array([f[0],(vec(B.out)-vec(M.out))*ref,(vec(M.out)-vec(S[2].out))*ref]);d=vec(B.out)*ref-V[0]
  assert np.linalg.norm(h.sum(axis=0)-d)<1e-12
  return p,S,A,B,M,f,h,d
 def phase_control(p,pts):return [evalpts(a,x) for a,x in zip(p,pts)]
 def feasible(p,pts):
  out=[];errs=[]
  for pair,grid in zip(p,pts):
   good=[];ee=[]
   for x,y in grid:
    try:err,_=both(pair,x,y);good.append((x,y));ee.extend(err)
    except ValueError:pass
   out.append(good);errs.extend(ee)
  return out,max(abs(np.array(errs)))
 def direct(z):return [z[0][0],z[1][0].out,z[2].out]
 z=state(V);p,S,A,B,M,f,h,d=z
 tr=[points(a,11,.75,.5) for a in p];hr=[points(a,13,.78,.23) for a in p];dh,dhmax=feasible(direct(z),hr)
 def metrics(z):
  data=phase_control(z[0],tr);hold=phase_control(z[0],hr);dd=phase_control(direct(z),dh)
  return np.concatenate([a for a,b in data]),max(abs(np.concatenate([a for a,b in hold]))),max(abs(np.concatenate([a for a,b in dd]))),[b for a,b in data]
 g,hold,dhold,ps=metrics(z)
 def report(label,z,g,hold,dhold):print(label,'block',np.linalg.norm(z[5]),'transport',np.linalg.norm(z[6],axis=1),'direct',np.linalg.norm(z[7]),'train',np.linalg.norm(g),'hold',hold,'directhold',dhold,flush=True)
 print('COUNTS',list(map(len,tr)),list(map(len,hr)),list(map(len,dh)),flush=True);report('BASE',z,g,hold,dhold)
 def deriv(u):
  x,y,z=u.reshape(shape);a=S[0].matvec(x);b=S[1].matvec(y);c=ref*S[2].matvec(z);bb=ref*B.matvec(A.matvec(a));mm=ref*M.matvec(b)
  return np.array([c,a,b]).ravel(),np.array([c-x,bb-mm,mm-c]).ravel(),bb-x
 # Verify all transported derivatives by central finite differences.
 rng=np.random.default_rng(144);u=np.zeros((3,2,n+1,n+1));u[:,:,:3,:3]=rng.normal(size=(3,2,3,3));u=np.array([[sym(a) for a in b] for b in u]).ravel();u/=np.linalg.norm(u);eps=1e-7
 zp=state(V+eps*u.reshape(shape));zm=state(V-eps*u.reshape(shape));_,hh,dd=deriv(u);print('FD',np.linalg.norm((zp[6]-zm[6]).ravel()/(2*eps)-hh)/np.linalg.norm(hh),np.linalg.norm((zp[7]-zm[7])/(2*eps)-dd)/np.linalg.norm(dd),flush=True)
 Q=[];F=[];H=[];D=[];G=[];u=f.ravel()/np.linalg.norm(f)
 for j in range(kmax):
  Q.append(u);l,t,dv=deriv(u);F.append(u-l);H.append(-t);D.append(-dv);G.append(np.concatenate([tangent(a,n,R,b) for a,b in zip(ps,u.reshape(shape))]));q=np.array(Q)
  for _ in range(2):l-=q.T@(q@l)
  norm=np.linalg.norm(l)
  if norm<1e-13:break
  u=l/norm
 Q,F,H,D,G=[np.array(a).T for a in (Q,F,H,D,G)];k=Q.shape[1];a=lstsq(np.vstack([F,H,D,weight*G,ridge*np.eye(k)]),np.r_[f.ravel(),h.ravel(),d,-weight*g,np.zeros(k)],cond=1e-12)[0];dv=(Q@a).reshape(shape)
 print('LINEAR',np.linalg.norm(f.ravel()-F@a),np.linalg.norm((h.ravel()-H@a).reshape(shape),axis=1),np.linalg.norm(d-D@a),np.linalg.norm(g+G@a),np.linalg.norm(dv),flush=True)
 def score(z,g):return np.linalg.norm(np.r_[z[5].ravel(),z[6].ravel(),z[7],weight*g])
 base=score(z,g)
 for fac in [1,.5,.25,.125,.0625,.03125]:
  try:
   W=V+fac*dv;zz=state(W);gg,hh,dd,_=metrics(zz);report('TRY '+str(fac),zz,gg,hh,dd)
   if score(zz,gg)<base and np.linalg.norm(zz[5])<np.linalg.norm(f) and np.linalg.norm(zz[6])<np.linalg.norm(h) and np.linalg.norm(zz[7])<np.linalg.norm(d) and hh<=hold and dd<=dhold:
    new,err=feasible(direct(zz),hr);print('ACCEPT',fac,'direct coverage',list(map(len,new)),'max',err,flush=True);np.savez('transport.npz',c=W,sign=sg,R=R);return
  except (ValueError,RuntimeError) as ex:print('REJECT',fac,repr(ex),flush=True)
 print('NO STEP',flush=True)
if __name__=='__main__':run(sys.argv[1],float(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]))
