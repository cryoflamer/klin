from iterate import *
from scipy.linalg import lstsq
from scipy.optimize import brentq
from scipy.sparse.linalg import LinearOperator,eigs

def sym(c):return (c+(-1.)**(np.arange(len(c))[:,None]+np.arange(len(c)))*c.T)/2
def fromc(c,R):
 p=Poly.__new__(Poly);p.R=R;c=sym(c);n=len(c);cs=[c,ch.chebder(c,axis=0)/R,ch.chebder(c,axis=1)/R,ch.chebder(c,2,axis=0)/R**2,ch.chebder(ch.chebder(c,axis=0),axis=1)/R**2,ch.chebder(c,2,axis=1)/R**2];p.cs=np.array([np.pad(a,((0,n-a.shape[0]),(0,n-a.shape[1]))) for a in cs]);return p
def vec(pair):return np.array([p.cs[0] for p in pair]).ravel()
def unpack(v,n,R):return [fromc(c,R) for c in v.reshape(2,n+1,n+1)]
def fullh(v):
 H=np.zeros((len(v)+1,len(v)+1))
 for i in range(len(v)):H[i,i]+=v[i,3];H[i+1,i+1]+=v[i,5];H[i,i+1]+=v[i,4];H[i+1,i]+=v[i,4]
 return H
class Step:
 def __init__(self,pair,m,sign,n,R):
  self.pair=pair;self.n=n;self.R=R;A,B=pair;C=Chain(A,B,m);self.ids=[0]*(m//2)+[1]+[0]*(m-m//2);self.m=m;self.Vinv=np.linalg.inv(ch.chebvander(nodes(n,1),n));k=n//2;self.x=x=nodes(n,R)
  seed=sign*np.r_[np.arange(1,m//2+1),np.arange(-(m-m//2),0)]/m
  v,z,err=C.run(0.,0.,seed);self.z=z;self.v=v;self.origin=C.obs(z)[0];self.H=fullh(self.origin);self.E=np.zeros((m+2,2));self.E[0,0]=self.E[-1,1]=1;self.E[1:-1]=-np.linalg.solve(self.H[1:-1,1:-1],self.H[1:-1][:,[0,m+1]])
  self.r=r=abs(z[1]);self.t=t=r*abs(v[4]);self.area=area=r*t;self.P=P=(v[2]-v[1])/2;W=v[0];base=A.eval(0,0)[0];w=np.empty((2,n+1,n+1));self.coords=np.empty((n+1,n+1,m+2));self.grad=np.empty((2,n+1,n+1,2));sol={(k,k):z[1:-1]}
  for i,j in sorted([(i,j) for i in range(n+1) for j in range(n+1)],key=lambda ij:abs(ij[0]-k)+abs(ij[1]-k)):
   X,Z=x[i],x[j];a,b=r*X,r*Z;near=(i-int(np.sign(i-k)),j) if i!=k else (i,j-int(np.sign(j-k)));v,z,err=C.run(a,b,sol.get(near,sol[k,k]));sol[i,j]=z[1:-1];self.coords[i,j]=z;self.grad[0,i,j]=v[1:3];u=A.eval(a,b);self.grad[1,i,j]=u[1:3];w[:,i,j]=[(v[0]-W-P*(b-a))/area,(u[0]-base-P*(b-a))/area]
  self.raw=w;self.out=[Poly(c,R) for c in self.gauge(w)];self.vals=[];z=self.coords.reshape(-1,m+2)
  for i in range(m+1):self.vals.append((ch.chebvander(z[:,i]/R,n),ch.chebvander(z[:,i+1]/R,n)))
  self.uv=(ch.chebvander(z[:,0]/R,n),ch.chebvander(z[:,-1]/R,n));self.X,self.Z=np.meshgrid(x,x,indexing='ij');self.third=[]
  for i,k in enumerate(self.ids):
   c=pair[k].cs[0];self.third.append(np.array([ch.chebval2d(self.z[i]/R,self.z[i+1]/R,ch.chebder(ch.chebder(c,a,axis=0),3-a,axis=1))/R**3 for a in [3,2,1,0]]))
 def gauge(self,w):
  k=self.n//2;w=(w+w[:,::-1,::-1].transpose(0,2,1))/2;f=(w[0,:,k]-w[0,k,:])/2;return w-(f[:,None]-f[None,:])[None,:,:]
 def matvec(self,delta):
  n=self.n;R=self.R;D=unpack(delta,n,R);v=np.array([D[k].eval(self.z[i],self.z[i+1]) for i,k in enumerate(self.ids)]);force=v[:-1,2]+v[1:,1];dz=np.r_[0.,-np.linalg.solve(self.H[1:-1,1:-1],force),0.];dr=np.sign(self.z[1])*dz[1];vv=v.copy()
  for i in range(self.m+1):
   a,b,c,d=self.third[i];x,z=dz[i:i+2];vv[i,3:6]+=[a*x+b*z,b*x+c*z,c*x+d*z]
  dC=(self.E.T@fullh(vv)@self.E)[0,1];dlog=2*dr/self.r+dC/self.v[4];dP=(v[-1,2]+self.origin[-1,4]*dz[-2]-v[0,1]-self.origin[0,4]*dz[1])/2
  def evalc(k,uv):
   a,b=uv;return np.sum((a@D[k].cs[0])*b,axis=1).reshape(n+1,n+1)
  w=np.array([sum(evalc(k,uv) for k,uv in zip(self.ids,self.vals))-v[:,0].sum(),evalc(0,self.uv)-D[0].eval(0,0)[0]])
  w+=(self.grad[:,:,:,0]*self.X+self.grad[:,:,:,1]*self.Z)*dr;w-=(dP*self.r+self.P*dr)*(self.Z-self.X);w=w/self.area-self.raw*dlog;w=self.gauge(w);return np.array([sym(self.Vinv@a@self.Vinv.T) for a in w]).ravel()

def join(A,B,x,z):
 ys=np.linspace(-A.R,A.R,41);f=lambda y:A.eval(x,y)[2]+B.eval(y,z)[1];fs=[f(y) for y in ys];roots=[]
 for a,b,fa,fb in zip(ys[:-1],ys[1:],fs[:-1],fs[1:]):
  if fa*fb<0:
   y=brentq(f,a,b,xtol=1e-14);v=A.eval(x,y);w=B.eval(y,z);D=v[5]+w[3]
   if D>0 and v[4]<0 and w[4]<0:roots.append((y,v,w,D))
 if len(roots)!=1:raise ValueError('join')
 return roots[0]
def pts_at(pair,N,span):
 out=[]
 for x in np.linspace(-span,span,N):
  for z in np.linspace(-span,span,N):
   try:join(*pair,x,z);join(*pair[::-1],x,z);out.append((x,z))
   except ValueError:pass
 return out
def joins(pair,pts):return [(x,z,*join(*pair,x,z),*join(*pair[::-1],x,z)) for x,z in pts]
def cdef(p):return np.array([[v[1]-V[1],w[2]-W[2]] for x,z,y,v,w,D,Y,V,W,E in p]).ravel()
def dcomm(p,n,R,u):
 a,b=unpack(u,n,R);d=[]
 for x,z,y,v,w,D,Y,V,W,E in p:
  g=a.eval(x,y);h=b.eval(y,z);hh=b.eval(x,Y);gg=a.eval(Y,z);dy=-(g[2]+h[1])/D;dY=-(hh[2]+gg[1])/E;d.append([g[1]+v[4]*dy-hh[1]-V[4]*dY,h[2]+w[4]*dy-gg[2]-W[4]*dY])
 return np.array(d).ravel()
class Cycle:
 def __init__(self,pair,m,c,sign,n,R):
  self.pairs=[pair];self.steps=[];self.n=n;self.R=R;self.c=c;self.reflect=np.tile(((-1.)**(np.arange(n+1)[:,None]+np.arange(n+1))).ravel(),2) if c%2 else 1.
  for j in range(c):
   s=Step(pair,m,sign*(-1)**j,n,R);self.steps.append(s);pair=s.out;self.pairs.append(pair)
  self.output=vec(pair)*self.reflect;self.area=np.prod([s.area for s in self.steps])**(-1/c)
 def tangent(self,u):
  us=[u]
  for s in self.steps:us.append(s.matvec(us[-1]))
  return us[-1]*self.reflect,us[:-1]
def run(m,n,R,q,steps,path,warm):
 pairs,meta=load(path,n,R);p=pairs[q];sign=(-1)**meta[q][0];c=2 if m%2==0 else 3
 for j in range(warm):p,_=step(p,m,n,R,sign);sign=-sign
 v=vec(p);C=Cycle(p,m,c,sign,n,R);train=[pts_at(p,11,.75) for p in C.pairs[:-1]];hold=[pts_at(p,10,.71) for p in C.pairs[:-1]];print('COUNTS',list(map(len,train)),list(map(len,hold)),flush=True)
 def metrics(C,v):
  ps=[joins(p,x) for p,x in zip(C.pairs,train)];hs=[joins(p,x) for p,x in zip(C.pairs,hold)];return C.output-v,ps,np.concatenate([cdef(p) for p in ps]),np.concatenate([cdef(h) for h in hs])
 f,ps,g,h=metrics(C,v)
 def report(i):print('STATE',i,np.linalg.norm(f),np.max(abs(g)),np.max(abs(h)),C.area,[res(p[0]) for p in C.pairs[:-1]],flush=True)
 report(0);rng=np.random.default_rng(138);u=np.zeros((2,n+1,n+1));u[:,:4,:4]=rng.normal(size=(2,4,4));u=np.array([sym(a) for a in u]).ravel();u/=np.linalg.norm(u);e=1e-7;fd=(Cycle(unpack(v+e*u,n,R),m,c,sign,n,R).output-Cycle(unpack(v-e*u,n,R),m,c,sign,n,R).output)/(2*e);d=C.tangent(u)[0];print('FD',np.linalg.norm(fd-d)/np.linalg.norm(d),flush=True)
 for i in range(steps):
  Q=[];F=[];D=[];u=f/np.linalg.norm(f)
  for j in range(30):
   Q.append(u);z,us=C.tangent(u);F.append(u-z);D.append(np.concatenate([dcomm(p,n,R,a) for p,a in zip(ps,us)]));b=np.array(Q)
   for _ in range(2):z-=b.T@(b@z)
   t=np.linalg.norm(z)
   if t<1e-13:break
   u=z/t
  Q,F,D=np.array(Q).T,np.array(F).T,np.array(D).T;k=Q.shape[1];weight=100.;a=lstsq(np.vstack([F,weight*D,1e-3*np.eye(k)]),np.r_[f,-weight*g,np.zeros(k)],cond=1e-12)[0];dv=Q@a;score=np.linalg.norm(np.r_[f,weight*g]);accepted=False
  for fac in [1,.5,.25,.125,.0625,.03125]:
   try:
    vv=v+fac*dv;pp=unpack(vv,n,R);cc=Cycle(pp,m,c,sign,n,R);ff,pps,gg,hh=metrics(cc,vv);s=np.linalg.norm(np.r_[ff,weight*gg]);print('TRY',fac,s,np.linalg.norm(ff),np.max(abs(hh)),flush=True)
    if s<score and np.linalg.norm(ff)<np.linalg.norm(f):accepted=True;break
   except Exception as e:print('REJECT',repr(e),flush=True)
  if not accepted:break
  v,C,f,ps,g,h=vec(pp),cc,ff,pps,gg,hh;report(i+1);np.savez(f'root{m}_{n}.npz',c=v,sign=sign,R=R)
 op=LinearOperator((len(v),len(v)),matvec=lambda u:C.tangent(u)[0],dtype=float);evs,vs=eigs(op,k=5,which='LM',tol=1e-8,maxiter=150,v0=rng.normal(size=len(v)))
 for e,u in zip(evs,vs.T):
  d=dcomm(ps[0],n,R,u.real)+1j*dcomm(ps[0],n,R,u.imag);print('EIG',e,np.linalg.norm(op@u.real+1j*(op@u.imag)-e*u),np.sqrt(np.mean(abs(d)**2)),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]),sys.argv[6],int(sys.argv[7]))
