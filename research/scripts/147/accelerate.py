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
 tr=[points(a,11,.75,.5) for a in p];hr=[points(a,13,.78,.23) for a in p];dh,dhmax=feasible(direct(z),hr);dt,_=feasible(direct(z),tr)
 def metrics(z):
  data=phase_control(z[0],tr);hold=phase_control(z[0],hr);dd=phase_control(direct(z),dh)
  return np.concatenate([a for a,b in data]),max(abs(np.concatenate([a for a,b in hold]))),max(abs(np.concatenate([a for a,b in dd]))),[b for a,b in data]
 g,hold,dhold,ps=metrics(z);ddata=phase_control(direct(z),dt);gd=np.concatenate([a for a,b in ddata]);dps=[b for a,b in ddata];print("DIRECT_TRAIN",list(map(len,dt)),np.linalg.norm(gd),flush=True)
 def report(label,z,g,hold,dhold):print(label,'block',np.linalg.norm(z[5]),'transport',np.linalg.norm(z[6],axis=1),'direct',np.linalg.norm(z[7]),'train',np.linalg.norm(g),'hold',hold,'directhold',dhold,flush=True)
 print('COUNTS',list(map(len,tr)),list(map(len,hr)),list(map(len,dh)),flush=True);report('BASE',z,g,hold,dhold)
 def deriv(u):
  x,y,z=u.reshape(shape);a=S[0].matvec(x);b=S[1].matvec(y);c=ref*S[2].matvec(z);aa=A.matvec(a);bb=ref*B.matvec(aa);mm=ref*M.matvec(b)
  return np.array([c,a,b]).ravel(),np.array([c-x,bb-mm,mm-c]).ravel(),bb-x,(x,a,aa)
 Q=[];F=[];H=[];D=[];G=[];DG=[];u=f.ravel()/np.linalg.norm(f)
 for j in range(kmax):
  Q.append(u);l,t,dv,du=deriv(u);DG.append(np.concatenate([tangent(a,n,R,b) for a,b in zip(dps,du)]));F.append(u-l);H.append(-t);D.append(-dv);G.append(np.concatenate([tangent(a,n,R,b) for a,b in zip(ps,u.reshape(shape))]));q=np.array(Q)
  for _ in range(2):l-=q.T@(q@l)
  norm=np.linalg.norm(l)
  if norm<1e-13:break
  u=l/norm
 Q,F,H,D,G,DG=[np.array(a).T for a in (Q,F,H,D,G,DG)];k=Q.shape[1];a=lstsq(np.vstack([F,H,D,weight*G,weight*DG,ridge*np.eye(k)]),np.r_[f.ravel(),h.ravel(),d,-weight*g,-weight*gd,np.zeros(k)],cond=1e-12)[0];dv=(Q@a).reshape(shape)
 print('LINEAR',np.linalg.norm(f.ravel()-F@a),np.linalg.norm((h.ravel()-H@a).reshape(shape),axis=1),np.linalg.norm(d-D@a),np.linalg.norm(g+G@a),np.linalg.norm(dv),"direct train",np.linalg.norm(gd+DG@a),flush=True)
 # Signed full residual and its second directional difference.
 def residual(W):
  zz=state(W);gg,_,_,_=metrics(zz);ggd=np.concatenate([a for a,b in phase_control(direct(zz),dt)])
  return np.r_[zz[5].ravel(),zz[6].ravel(),zz[7],weight*gg,weight*ggd]
 basevec=np.r_[f.ravel(),h.ravel(),d,weight*g,weight*gd];eps=.05
 rp=residual(V+eps*dv);rm=residual(V-eps*dv);q2=(rp+rm-2*basevec)/eps**2
 Jmat=np.vstack([-F,-H,-D,weight*G,weight*DG]);lin=Jmat@a
 print('CURV',np.linalg.norm(q2), 'FD',np.linalg.norm((rp-rm)/(2*eps)-lin)/np.linalg.norm(lin),flush=True)
 ac=lstsq(np.vstack([Jmat,ridge*np.eye(k)]),np.r_[-.5*q2,np.zeros(k)],cond=1e-12)[0];acc=(Q@ac).reshape(shape)
 print('ACC',np.linalg.norm(dv),np.linalg.norm(acc),np.linalg.norm(.5*q2+Jmat@ac),flush=True)
 np.savez('correction.npz',dv=dv,acc=acc,c=V,sign=sg,R=R)
 def score(z,g,gd):return np.linalg.norm(np.r_[z[5].ravel(),z[6].ravel(),z[7],weight*g,weight*gd])
 base=score(z,g,gd)
 for fac in [1,.5,.25,.125,.0625,.03125]:
  try:
   W=V+fac*dv+fac**2*acc;zz=state(W);gg,hh,dd,_=metrics(zz);ggd=np.concatenate([a for a,b in phase_control(direct(zz),dt)]);report('TRY '+str(fac),zz,gg,hh,dd);print('DIRECT_TRAIN_TRY',np.linalg.norm(ggd),flush=True)
   if score(zz,gg,ggd)<base and np.linalg.norm(ggd)<np.linalg.norm(gd) and np.linalg.norm(zz[5])<np.linalg.norm(f) and np.linalg.norm(zz[6])<np.linalg.norm(h) and np.linalg.norm(zz[7])<np.linalg.norm(d) and hh<=hold and dd<=dhold:
    new,err=feasible(direct(zz),hr);print('ACCEPT',fac,'direct coverage',list(map(len,new)),'max',err,flush=True);np.savez('transport.npz',c=W,sign=sg,R=R);return
  except (ValueError,RuntimeError) as ex:print('REJECT',fac,repr(ex),flush=True)
 print('NO STEP',flush=True)
if __name__=='__main__':run(sys.argv[1],float(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]))
