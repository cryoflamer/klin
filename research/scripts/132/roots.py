import sys
from curve import *
@njit
def initial(x,k,kind):
 if kind==2:return np.array([x,0.]),np.array([1.,0.])
 p=k*np.sin(x)/2;a=k*np.cos(x)/2
 return np.array([p,x-np.arcsin(p)]),np.array([a,1-a/np.sqrt(1-p*p)])
@njit
def shot(x,k,n,kind):
 z,v=initial(x,k,kind)
 for j in range(n//2):
  z,J=step(z,k);v=J@v
 p,y=z;a,b=v
 if n%2==0 and kind==2:return y,b
 if n%2==0 and kind==1:
  t=np.arcsin(p)+y;c=k*np.cos(t)/2;return p-k*np.sin(t)/2,(1-c/np.sqrt(1-p*p))*a-c*b
 t=np.arcsin(p)+y;c=k*np.cos(t)/2
 return p-k*np.sin(t)/2,(1-c/np.sqrt(1-p*p))*a-c*b
@njit
def winding(z,k,q,cen,C):
 v=C@(z-cen);th=np.arctan2(v[1],v[0]);s=0.
 for j in range(q):
  for i in range(5):
   if not physical(z,k):return np.nan
   z,_=step(z,k)
  v=C@(z-cen);a=np.arctan2(v[1],v[0]);s+=(a-th+np.pi)%(2*np.pi)-np.pi;th=a
 return s/(2*np.pi)
def seeds(k):
 Z=interp(np.load('fine%.8f.npy'%k),np.arange(16384)/16384);out={1:[],2:[]}
 for j in range(5):
  p,y=Z.T;t=np.arcsin(p)+y;g=p-k*np.sin(t)/2
  for kind,h,x in [(2,y,p),(1,g,t)]:
   for i in np.where(h*np.roll(h,-1)<0)[0]:
    a=h[i]/(h[i]-h[(i+1)%len(h)]);out[kind].append((j,x[i]+a*(x[(i+1)%len(h)]-x[i])))
  u=k*np.sin(t)-p;Z=np.stack([u,np.arcsin(u)-t],1)
 return out
if __name__=='__main__':
 from scipy.optimize import root_scalar
 k=float(sys.argv[1]);out=seeds(k);print('SEEDS',out,flush=True);cen,J,C=parent(k);centers=[it(cen,k,j)[0] for j in range(5)]
 for p,q in [(1,4),(4,17),(17,72),(72,305),(305,1292)]:
  n=5*q
  for kind in ([1,2] if n%2==0 else [2]):
   for j,x in out[kind]:
    try:
     sol=root_scalar(lambda x:shot(x,k,n,kind),x0=x,fprime=True,method='newton',xtol=1e-14,maxiter=40);x=sol.root;z,_=initial(x,k,kind);w,M=it(z,k,n);v=it(z,k,(5-j)%5)[0];W=winding(v,k,q,cen,C);R=(2-np.trace(M))/4
     if np.linalg.norm(w-z)<1e-8 and abs(W+p)<1e-6:print('ROOT',p,q,kind,j,repr(x),R,np.linalg.norm(w-z),W,flush=True)
    except Exception as e:print('FAIL',q,kind,j,str(e),flush=True)
