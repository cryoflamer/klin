import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'125'))
sys.path.append('/tmp/klin125')
from check import *
from scipy.sparse.linalg import LinearOperator,gmres,eigs

def sym(c):
 n=len(c);return (c+(-1.)**(np.arange(n)[:,None]+np.arange(n))*c.T)/2

def fromc(c,R):
 p=Poly.__new__(Poly);p.R=R;c=sym(c);n=len(c)
 cs=[c,ch.chebder(c,axis=0)/R,ch.chebder(c,axis=1)/R,ch.chebder(c,2,axis=0)/R**2,ch.chebder(ch.chebder(c,axis=0),axis=1)/R**2,ch.chebder(c,2,axis=1)/R**2];p.cs=np.array([np.pad(a,((0,n-a.shape[0]),(0,n-a.shape[1]))) for a in cs]);return p

def vec(pair):return np.array([a.cs[0] for a in pair]).ravel()
def unpack(v,n,R):return [fromc(c,R) for c in v.reshape(2,n+1,n+1)]
def fullh(v):
 H=np.zeros((6,6))
 for i in range(5):H[i,i]+=v[i,3];H[i+1,i+1]+=v[i,5];H[i,i+1]+=v[i,4];H[i+1,i]+=v[i,4]
 return H
class Step:
 def __init__(self,pair,sign,n):
  self.pair=pair;self.n=n;self.R=R=pair[0].R;A,B=pair;self.chain=C=Chain(A,B,4,True);self.ids=[0,0,1,0,0];self.sign=sign
  self.Vinv=np.linalg.inv(ch.chebvander(nodes(n,1),n));k=n//2;self.x=nodes(n,R)
  v,z,er=C.run(0.,0.,sign*np.array([1,2,-2,-1])/4);self.z=z;self.v=v;self.origin=C.obs(z)[0];self.H=fullh(self.origin);self.E=np.zeros((6,2));self.E[0,0]=self.E[-1,1]=1;self.E[1:-1]=-np.linalg.solve(self.H[1:-1,1:-1],self.H[1:-1][:,[0,5]])
  self.r=r=abs(z[1]);self.t=t=r*abs(v[4]);self.area=area=r*t;self.P=P=(v[2]-v[1])/2;W=v[0];base=A.eval(0.,0.)[0];w=np.empty((2,n+1,n+1));self.coords=np.empty((n+1,n+1,6));self.grad=np.empty((2,n+1,n+1,2));sol={(k,k):z[1:-1]};self.ext=0.;self.err=0.
  for i,j in sorted([(i,j) for i in range(n+1) for j in range(n+1)],key=lambda ij:abs(ij[0]-k)+abs(ij[1]-k)):
   X,Z=self.x[i],self.x[j];x,y=r*X,r*Z;near=(i-int(np.sign(i-k)),j) if i!=k else (i,j-int(np.sign(j-k)));v,z,er=C.run(x,y,sol.get(near,sol[k,k]));sol[i,j]=z[1:-1];self.coords[i,j]=z;self.grad[0,i,j]=v[1:3];b=A.eval(x,y);self.grad[1,i,j]=b[1:3];w[:,i,j]=[(v[0]-W-P*(y-x))/area,(b[0]-base-P*(y-x))/area];self.ext=max(self.ext,max(abs(z)));self.err=max(self.err,er)
  self.raw=w;self.out=[Poly(c,R,True) for c in self.gauge(w)];self.vals=[]
  for i in range(5):
   z=self.coords.reshape(-1,6);self.vals.append((ch.chebvander(z[:,i]/R,n),ch.chebvander(z[:,i+1]/R,n)))
  self.uv=(ch.chebvander(self.coords[:,:,0].ravel()/R,n),ch.chebvander(self.coords[:,:,-1].ravel()/R,n));self.X,self.Z=np.meshgrid(self.x,self.x,indexing='ij')
  self.third=[]
  for i,k in enumerate(self.ids):
   c=pair[k].cs[0];self.third.append(np.array([ch.chebval2d(self.z[i]/R,self.z[i+1]/R,ch.chebder(ch.chebder(c,a,axis=0),3-a,axis=1))/R**3 for a in [3,2,1,0]]))
 def gauge(self,w):
  k=self.n//2;f=(w[0,:,k]-w[0,k,:])/2;return w-(f[:,None]-f[None,:])[None,:,:]
 def matvec(self,delta):
  n=self.n;R=self.R;D=unpack(delta,n,R);v=np.array([D[k].eval(self.z[i],self.z[i+1]) for i,k in enumerate(self.ids)])
  force=v[:-1,2]+v[1:,1];dz=np.r_[0.,-np.linalg.solve(self.H[1:-1,1:-1],force),0.];dr=np.sign(self.z[1])*dz[1];vv=v.copy()
  for i in range(5):
   a,b,c,d=self.third[i];x,z=dz[i:i+2];vv[i,3:6]+=[a*x+b*z,b*x+c*z,c*x+d*z]
  dC=(self.E.T@fullh(vv)@self.E)[0,1];dlog=2*dr/self.r+dC/self.v[4];dP=(v[-1,2]+self.origin[-1,4]*dz[-2]-v[0,1]-self.origin[0,4]*dz[1])/2
  def evalc(k,uv):
   a,b=uv;return np.sum((a@D[k].cs[0])*b,axis=1).reshape(n+1,n+1)
  w=np.array([sum(evalc(k,uv) for k,uv in zip(self.ids,self.vals))-v[:,0].sum(),evalc(0,self.uv)-D[0].eval(0.,0.)[0]])
  w+=(self.grad[:,:,:,0]*self.X+self.grad[:,:,:,1]*self.Z)*dr
  w-=(dP*self.r+self.P*dr)*(self.Z-self.X)
  w=w/self.area-self.raw*dlog;w=self.gauge(w)
  return np.array([sym(self.Vinv@a@self.Vinv.T) for a in w]).ravel()
def normdiff(a,b):
 x=np.linspace(-.9,.9,17);return np.max(abs(np.array([[p.eval(i,j)-q.eval(i,j) for i in x for j in x] for p,q in zip(a,b)])),axis=1)
def cycle(pair,sign,n):
 s=Step(pair,sign,n);t=Step(s.out,-sign,n);return s,t

def main():
 n=int(sys.argv[1]);R=.95;inp=sys.argv[2];A=load(inp,48,R,True);pair=[fromc(a.cs[0,:n+1,:n+1],R) for a in A];sign=1
 for j in range(int(sys.argv[3])):
  s=Step(pair,sign,n);new=s.out;print('STEP',j+1,s.r,s.t,s.area,s.ext,s.err,flush=True)
  if j>=1:print('CYCLE_DIFF',j+1,normdiff(old,new),flush=True)
  old=pair;pair=new;sign=-sign
 np.savez(f'pair{n}.npz',c=vec(pair),sign=sign)
 s,t=cycle(pair,sign,n);v=vec(pair);f=vec(t.out)-v;print('BASE',np.linalg.norm(f),normdiff(pair,t.out),flush=True)
 rng=np.random.default_rng(217);u=np.zeros((2,n+1,n+1));u[:,:4,:4]=rng.normal(size=(2,4,4));u=np.array([sym(c) for c in u]).ravel();u/=np.linalg.norm(u);J=lambda u:t.matvec(s.matvec(u));d=J(u)
 for eps in [1e-6,1e-7]:
  p,q=cycle(unpack(v+eps*u,n,R),sign,n);p0,q0=cycle(unpack(v-eps*u,n,R),sign,n);fd=(vec(q.out)-vec(q0.out))/(2*eps);print('FD',eps,np.linalg.norm(fd-d)/np.linalg.norm(d),np.max(abs(fd-d)),flush=True)
 op=LinearOperator((len(v),len(v)),matvec=J,dtype=float);evs=eigs(op,k=6,which='LM',tol=1e-7,maxiter=150,return_eigenvectors=False);print('EIGS',evs,flush=True)
 for it in range(3):
  J=lambda u:t.matvec(s.matvec(u));op=LinearOperator((len(v),len(v)),matvec=lambda u:u-J(u),dtype=float);count=[0]
  def cb(r):count[0]+=1
  dv,info=gmres(op,f,rtol=1e-7,atol=1e-12,restart=35,maxiter=3,callback=cb,callback_type='pr_norm');print('GMRES',it,info,count,np.linalg.norm(dv),np.linalg.norm(op@dv-f),flush=True)
  for fac in [1,.5,.25,.125]:
   try:
    new=unpack(v+fac*dv,n,R);ss,tt=cycle(new,sign,n);ff=vec(tt.out)-vec(new)
    print('TRY',fac,np.linalg.norm(ff),flush=True)
    if np.linalg.norm(ff)<np.linalg.norm(f):break
   except Exception as e:print('REJECT',repr(e),flush=True)
  else:break
  pair=new;v=vec(pair);s,t=ss,tt;f=ff;print('NEWTON',it+1,np.linalg.norm(f),normdiff(pair,t.out),s.area,t.area,flush=True);np.savez(f'root{n}.npz',c=v,sign=sign)
  if np.linalg.norm(f)<1e-9:break
 op=LinearOperator((len(v),len(v)),matvec=lambda u:t.matvec(s.matvec(u)),dtype=float);evs=eigs(op,k=6,which='LM',tol=1e-7,maxiter=150,return_eigenvectors=False);print('FINAL_EIGS',evs,flush=True)
if __name__=='__main__':main()
