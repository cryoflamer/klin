from audit import *

def forward(A,x,p):
 R=A.R;lo,hi=-.98*R,.98*R
 if abs(x)>=hi:raise ValueError('range x')
 vals=np.array([A.eval(x,z) for z in np.linspace(lo,hi,17)]);f=vals[:,1]+p
 if np.max(vals[:,4])>=-1e-7 or f[0]<=0 or f[-1]>=0:raise ValueError('range/twist')
 z=brentq(lambda z:A.eval(x,z)[1]+p,lo,hi,xtol=1e-14);v=A.eval(x,z)
 return z,v[2],(x,z,v)
def both(pair,x,p):
 A,B=pair;y,q,a=forward(A,x,p);z,r,b=forward(B,y,q);Y,Q,c=forward(B,x,p);Z,S,d=forward(A,Y,Q)
 return np.array([z-Z,r-S]),(a,b,c,d)
def points(pair,N,span,shift):
 out=[];A,B=pair;R=A.R
 for x in np.linspace(-span,span,N):
  p0=max(-A.eval(x,-.98*R)[1],-B.eval(x,-.98*R)[1]);p1=min(-A.eval(x,.98*R)[1],-B.eval(x,.98*R)[1]);
  for t in (np.arange(N)+shift)/N:
   if p1<=p0:continue
   p=p0+(p1-p0)*t
   try:both(pair,x,p);out.append((x,p))
   except ValueError:pass
 return out
def evalpts(pair,pts):
 out=[both(pair,x,p) for x,p in pts];return np.concatenate([a for a,b in out]),[b for a,b in out]
def dm(D,data,dx,dp):
 x,z,v=data;u=D.eval(x,z);dz=-(u[1]+v[3]*dx+dp)/v[4];return dz,u[2]+v[4]*dx+v[5]*dz
def tangent(data,n,R,u):
 A,B=unpack(u,n,R);out=[]
 for a,b,c,d in data:
  x,p=dm(A,a,0,0);z,q=dm(B,b,x,p);x,p=dm(B,c,0,0);Z,Q=dm(A,d,x,p);out.extend([z-Z,q-Q])
 return np.array(out)
def run(m,n,path,weight,steps,kmax):
 p,sign,R=loadseed(path,n);c=2 if m%2==0 else 3;v=vec(p);C=Cycle(p,m,c,sign,n,R)
 train=[points(a,11,.75,.5) for a in C.pairs[:-1]];hold=[points(a,12,.76,.37) for a in C.pairs[:-1]];print('COUNTS',list(map(len,train)),list(map(len,hold)),flush=True)
 def metrics(C,v):
  tr=[evalpts(a,x) for a,x in zip(C.pairs,train)];hr=[evalpts(a,x) for a,x in zip(C.pairs,hold)];return C.output-v,[b for a,b in tr],np.concatenate([a for a,b in tr]),np.concatenate([a for a,b in hr])
 f,ps,g,h=metrics(C,v)
 def report(i):print('STATE',i,np.linalg.norm(f),np.max(abs(g)),np.max(abs(h)),C.area,[res(a[0]) for a in C.pairs[:-1]],flush=True)
 report(0)
 rng=np.random.default_rng(139);u=np.zeros((2,n+1,n+1));u[:,:4,:4]=rng.normal(size=(2,4,4));u=np.array([sym(a) for a in u]).ravel();u/=np.linalg.norm(u);eps=1e-7;fd=(evalpts(unpack(v+eps*u,n,R),train[0])[0]-evalpts(unpack(v-eps*u,n,R),train[0])[0])/(2*eps);d=tangent(ps[0],n,R,u);print('FD',np.linalg.norm(fd-d)/np.linalg.norm(d),flush=True)
 for i in range(steps):
  Q=[];F=[];D=[];u=f/np.linalg.norm(f)
  for j in range(kmax):
   Q.append(u);z,us=C.tangent(u);F.append(u-z);D.append(np.concatenate([tangent(a,n,R,b) for a,b in zip(ps,us)]));b=np.array(Q)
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
  v,C,f,ps,g,h=vec(pp),cc,ff,pps,gg,hh;report(i+1);np.savez(f'phase{m}_{n}_{weight}.npz',c=v,sign=sign,R=R)
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],float(sys.argv[4]),int(sys.argv[5]),int(sys.argv[6]))
