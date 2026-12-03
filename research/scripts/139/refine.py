from audit import *

def refine(m,n,path,weight,steps,kmax):
 p,sign,R=loadseed(path,n);c=2 if m%2==0 else 3;v=vec(p);C=Cycle(p,m,c,sign,n,R)
 train=[pts_at(a,13,.8) for a in C.pairs[:-1]];hold=[pts_at(a,12,.76) for a in C.pairs[:-1]];print('COUNTS',list(map(len,train)),list(map(len,hold)),flush=True)
 def metrics(C,v):
  ps=[joins(a,x) for a,x in zip(C.pairs,train)];hs=[joins(a,x) for a,x in zip(C.pairs,hold)];return C.output-v,ps,np.concatenate([cdef(a) for a in ps]),np.concatenate([cdef(a) for a in hs])
 f,ps,g,h=metrics(C,v)
 def report(i):print('STATE',i,np.linalg.norm(f),np.max(abs(g)),np.max(abs(h)),C.area,[res(a[0]) for a in C.pairs[:-1]],flush=True)
 report(0)
 for i in range(steps):
  Q=[];F=[];D=[];u=f/np.linalg.norm(f)
  for j in range(kmax):
   Q.append(u);z,us=C.tangent(u);F.append(u-z);D.append(np.concatenate([dcomm(a,n,R,b) for a,b in zip(ps,us)]));b=np.array(Q)
   for _ in range(2):z-=b.T@(b@z)
   t=np.linalg.norm(z)
   if t<1e-13:break
   u=z/t
  Q,F,D=np.array(Q).T,np.array(F).T,np.array(D).T;k=Q.shape[1];a=lstsq(np.vstack([F,weight*D,1e-3*np.eye(k)]),np.r_[f,-weight*g,np.zeros(k)],cond=1e-12)[0];dv=Q@a;score=np.linalg.norm(np.r_[f,weight*g]);accepted=False
  for fac in [1,.5,.25,.125,.0625,.03125]:
   try:
    vv=v+fac*dv;pp=unpack(vv,n,R);cc=Cycle(pp,m,c,sign,n,R);ff,pps,gg,hh=metrics(cc,vv);s=np.linalg.norm(np.r_[ff,weight*gg]);print('TRY',fac,s,np.linalg.norm(ff),np.max(abs(hh)),flush=True)
    if s<score and np.linalg.norm(ff)<np.linalg.norm(f) and np.max(abs(hh))<=np.max(abs(h)):accepted=True;break
   except Exception as e:print('REJECT',repr(e),flush=True)
  if not accepted:print('NO STEP',flush=True);break
  v,C,f,ps,g,h=vec(pp),cc,ff,pps,gg,hh;report(i+1);np.savez(f'root{m}_{n}_{weight}.npz',c=v,sign=sign,R=R)
if __name__=='__main__':refine(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],float(sys.argv[4]),int(sys.argv[5]),int(sys.argv[6]))
