from phase import *
from scipy.optimize import minimize, LinearConstraint
from pathlib import Path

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
 cache=np.load(sys.argv[5]);co=np.load(sys.argv[6]);assert np.array_equal(cache['V'],V) and np.array_equal(co['c'],V)
 dv=co['dv'];a=cache['Q'].T@dv.ravel();assert np.linalg.norm(cache['Q']@a-dv.ravel())<1e-12
 J=np.vstack([-cache['F'],-cache['H'],-cache['D'],weight*cache['G'],dw*cache['DG']]);lin=J@a
 cb=np.r_[cg,cd];basevec=np.r_[f.ravel(),h.ravel(),d,weight*g,dw*gd]
 cuts=[0,f.size,f.size+h.size,f.size+h.size+d.size,f.size+h.size+d.size+g.size,len(basevec)]
 def norms(v):return [float(np.linalg.norm(v[a:b])) for a,b in zip(cuts[:-1],cuts[1:])]
 print('LIN',np.linalg.norm(lin),norms(lin),flush=True)
 for e in map(float,sys.argv[7:]):
  vals=[]
  for sign in (1,-1):
   name=Path(f'curv_{e}_{sign}.npz')
   if e==.05: name=Path(f'/tmp/klin152/curv{sign}.npz')
   if name.exists():
    aa=np.load(name);assert np.array_equal(aa['V'],V) and np.array_equal(aa['dv'],dv);vals.append((aa['g'],aa['f']))
   else:
    zz=state(V+sign*e*dv);gg,_,_,_=metrics(zz);ggd=np.concatenate([a for a,b in phase_control(direct(zz),dt)]);cv=guardvec(zz);rf=np.r_[zz[5].ravel(),zz[6].ravel(),zz[7],weight*gg,dw*ggd];np.savez(name,V=V,dv=dv,g=cv,f=rf);vals.append((cv,rf))
    print('SAMPLE',e,sign,flush=True)
  (cp,rp),(cm,rm)=vals;fd=(rp-rm)/(2*e);q=(rp+rm-2*basevec)/e**2
  print('AUDIT',e,'FD',np.linalg.norm(fd-lin)/np.linalg.norm(lin),'FD parts',norms(fd-lin),'CURV',np.linalg.norm(q),norms(q),'GUARD_CURV',np.linalg.norm((cp+cm-2*cb)/e**2),flush=True)
  np.savez(f'audit_{e}.npz',q=q,fd=fd,lin=lin,basevec=basevec,cq=(cp+cm-2*cb)/e**2)
if __name__=='__main__':run(sys.argv[1],float(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]))
