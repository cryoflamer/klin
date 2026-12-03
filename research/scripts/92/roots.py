from curve import *
from scipy.optimize import root_scalar
@njit
def shot(x,k,n,kind):
 if kind==2:z=np.array([x,0.]);v=np.array([1.,0.])
 else:
  p=k*np.sin(x)/2;a=k*np.cos(x)/2;z=np.array([p,x-np.arcsin(p)]);v=np.array([a,1-a/np.sqrt(1-p*p)])
 w,M=it(z,k,n//2);v=M@v;p,y=w;t=np.arcsin(p)+y;a=k*np.cos(t)/2
 if n%2==0 and kind==2:return y,v[1]
 return p-k*np.sin(t)/2,(1-a/np.sqrt(1-p*p))*v[0]-a*v[1]
def seeds(k):
 Z=interp(np.load('fine1.49920000.npy'),np.arange(16384)/16384);out={1:[],2:[]}
 for j in range(5):
  p,y=Z.T;t=np.arcsin(p)+y;g=p-k*np.sin(t)/2
  for kind,h,x in [(2,y,p),(1,g,t)]:
   for i in np.where(h*np.roll(h,-1)<0)[0]:
    a=h[i]/(h[i]-h[(i+1)%len(h)]);out[kind].append(x[i]+a*(x[(i+1)%len(h)]-x[i]))
  u=k*np.sin(t)-p;Z=np.stack([u,np.arcsin(u)-t],1)
 return out
if __name__=='__main__':
 k=1.4992;sd=seeds(k);print(sd,flush=True)
 for q in [29,70,169,408,985,2378]:
  n=5*q
  for kind in ([2,2] if n%2 else [1,2]):
   for x in sd[kind][:2]:
    try:
     sol=root_scalar(lambda x:shot(x,k,n,kind),x0=x,fprime=True,method='newton',xtol=1e-14,maxiter=25);x=sol.root
     z=np.array([x,0.]) if kind==2 else np.array([k*np.sin(x)/2,x-np.arcsin(k*np.sin(x)/2)])
     w,M=it(z,k,n);print(q,kind,repr(x),'R',(2-np.trace(M))/4,'err',np.linalg.norm(w-z),flush=True)
    except Exception as e:print('fail',q,kind,e,flush=True)
   if n%2:break
