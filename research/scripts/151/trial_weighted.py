from phase import *
from scipy.optimize import minimize, LinearConstraint

def run(path,weight=100.,kmax=40,ridge=.1):
 dw=3*weight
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
 guard=phase_control(p,hr);dgdata=phase_control(direct(z),dh);cg=np.concatenate([a for a,b in guard]);cd=np.concatenate([a for a,b in dgdata]);gps=[b for a,b in guard];gdps=[b for a,b in dgdata]
 vr=[points(a,12,.77,.61) for a in p];vd,_=feasible(direct(z),vr)
 def guardvec(zz):return np.r_[np.concatenate([a for a,b in phase_control(zz[0],hr)]),np.concatenate([a for a,b in phase_control(direct(zz),dh)])]
 def validate(zz):return max(abs(np.concatenate([a for a,b in phase_control(zz[0],vr)]))),max(abs(np.concatenate([a for a,b in phase_control(direct(zz),vd)])))
 val0=validate(z);print('VALIDATION',list(map(len,vr)),list(map(len,vd)),val0,flush=True)
 cache=np.load(sys.argv[5]);assert np.array_equal(cache['c'],V) and int(cache['sign'])==sg and float(cache['R'])==R;dv=cache['dv'];acc=cache['acc']
 def score(z,g,gd):return np.linalg.norm(np.r_[z[5].ravel(),z[6].ravel(),z[7],weight*g,dw*gd])
 base=score(z,g,gd)
 for fac in [float(x) for x in sys.argv[6:]]:
  try:
   W=V+fac*dv+fac**2*acc;zz=state(W);gg,hh,dd,_=metrics(zz);ggd=np.concatenate([a for a,b in phase_control(direct(zz),dt)]);report('TRY '+str(fac),zz,gg,hh,dd);val=validate(zz);print('DIRECT_TRAIN_TRY',np.linalg.norm(ggd),'NEW_VALIDATION',val,flush=True)
   if score(zz,gg,ggd)<base and np.linalg.norm(ggd)<np.linalg.norm(gd) and np.linalg.norm(zz[5])<np.linalg.norm(f) and np.linalg.norm(zz[6])<np.linalg.norm(h) and np.linalg.norm(zz[7])<np.linalg.norm(d) and hh<=hold and dd<=dhold and all(a<=b for a,b in zip(val,val0)):
    new,err=feasible(direct(zz),hr);print('ACCEPT',fac,'direct coverage',list(map(len,new)),'max',err,flush=True);np.savez('transport.npz',c=W,sign=sg,R=R);return
  except (ValueError,RuntimeError) as ex:print('REJECT',fac,repr(ex),flush=True)
 print('NO STEP',flush=True)
if __name__=='__main__':run(sys.argv[1],float(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]))
