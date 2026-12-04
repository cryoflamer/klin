import numpy as np
from finite import orbit,K,tw
from cycle import Poly,vec,nodes
from numba import njit
import sys
@njit
def thomas(d,f):
 d=d.copy();f=f.copy()
 for i in range(1,len(d)):
  a=1/d[i-1];d[i]-=a;f[i]+=a*f[i-1]
 f[-1]/=d[-1]
 for i in range(len(d)-2,-1,-1):f[i]=(f[i]+f[i+1])/d[i]
 return f,np.min(d)
@njit
def sample(p,q,U,g,S,y,xs):
 co=tw*((np.arange(q)*p%q)/q+U)
 d=2+K*np.cos(co[1:]);l=np.zeros(q-1);r=l.copy();l[0]=1;r[-1]=1;l,_=thomas(d,l);r,_=thomas(d,r)
 out=np.empty((len(xs),len(xs),6));mx=0.;pv=1e9
 for i,X in enumerate(xs):
  for j,Z in enumerate(xs):
   a=g*X;b=g*Z;v=np.empty(q+1);v[0]=a;v[-1]=b;v[1:-1]=a*l+b*r
   for k in range(50):
    f=2*v[1:-1]-v[:-2]-v[2:]+2*K/tw*np.cos(co[1:]+tw*v[1:-1]/2)*np.sin(tw*v[1:-1]/2)
    er=np.max(np.abs(f))
    if er<2e-17:break
    d=2+K*np.cos(co[1:]+tw*v[1:-1]);dv,_=thomas(d,-f);v[1:-1]+=dv
   else:raise ValueError('iterations')
   mx=max(mx,er);d=2+K*np.cos(co[1:]+tw*v[1:-1]);ll=np.zeros(q-1);rr=ll.copy();ll[0]=1;rr[-1]=1;ll,pp=thomas(d,ll);rr,_=thomas(d,rr);pv=min(pv,pp)
   dv=v[1:]-v[:-1];z=tw*v[:-1];W=np.sum(dv*dv/2+K/(tw*tw)*(2*np.sin(z/2)**2*np.cos(co)+np.sin(co)*(np.sin(z)-z)))
   shift=p/q+U[1]-y
   W+=shift*(b-a)+K/(tw*tw)*(np.sin(tw*b/2)**2-np.sin(tw*a/2)**2)
   ga=a-v[1]-shift+K/(2*tw)*np.sin(tw*a);gb=b-v[-2]+shift+K/(2*tw)*np.sin(tw*b)
   out[i,j,0]=W/(g*S);out[i,j,1]=ga/S;out[i,j,2]=gb/S;out[i,j,3]=(1+K/2*np.cos(tw*a)-ll[0])*g/S;out[i,j,4]=-rr[0]*g/S;out[i,j,5]=(1+K/2*np.cos(tw*b)-rr[-1])*g/S
 return out,mx,pv
if __name__=='__main__':
 n=int(sys.argv[1]); R=.95;p,q,pp,qq=1,4,0,1;old=None;arr=[]
 for _ in range(4):
  old,c=orbit(p,q,old);arr.append((old,c));p,q,pp,qq=4*p+pp,4*q+qq,p,q
 (p,q,U),(g,S,y)=arr[-1];(pp,qq,V),_=arr[-2];xs=nodes(n,R);w=[]
 for a,b,c in [(p,q,U),(pp,qq,V)]:
  u,err,pv=sample(a,b,c,g,S,y,xs);print('SAMPLE',b,err,pv,'twist',u[:,:,4].max(),flush=True);w.append(u)
 w=np.array(w);k=n//2;f=(w[0,:,k,0]-w[0,k,:,0])/2;fp=(w[0,:,k,1]-w[0,k,:,2])/2;fpp=(w[0,:,k,3]-w[0,k,:,5])/2;w[:,:,:,0]-=f[:,None]-f[None,:];w[:,:,:,1]-=fp[:,None];w[:,:,:,2]+=fp[None,:];w[:,:,:,3]-=fpp[:,None];w[:,:,:,5]+=fpp[None,:];w[:,:,:,0]-=w[:,k:k+1,k:k+1,0].copy();pair=[Poly(a[:,:,0],R) for a in w];errs=np.max(abs(np.array([[[a.eval(i,j) for j in xs] for i in xs] for a in pair])-w),axis=(1,2));print('INTERP',errs,flush=True);np.savez_compressed(f'seed{n}.npz',c=vec(pair),sign=1,R=R,raw=w,chart=[g,S,y],orbit_long=U,orbit_short=V)
