from curve import *
from scipy.optimize import root_scalar
@njit
def initial(x,k,kind):
 if kind==2:return np.array([x,0.]),np.array([1.,0.])
 p=k*(x+x*x/2)/2;a=k*(1+x)/2;return np.array([p,x-(np.sqrt(1+2*p)-1)]),np.array([a,1-a/np.sqrt(1+2*p)])
@njit
def shot(x,k,q,kind):
 z,v=initial(x,k,kind)
 for j in range(q//2):
  z,J=step(z,k);v=J@v
 p,y=z;a,b=v
 if q%2==0 and kind==2:return y,b
 t=np.sqrt(1+2*p)-1+y;c=k*(1+t)/2
 return p-k*(t+t*t/2)/2,(1-c/np.sqrt(1+2*p))*a-c*b
@njit
def winding(z,k,q):
 th=np.arctan2(z[1],z[0]);s=0.
 for j in range(q):
  z,_=step(z,k);a=np.arctan2(z[1],z[0]);s+=(a-th+np.pi)%(2*np.pi)-np.pi;th=a
 return s/(2*np.pi)
def seeds(k):
 Z=interp(np.load('fine%.6f.npy'%k),np.arange(32768)/32768);p,y=Z.T;t=np.sqrt(1+2*p)-1+y;g=p-k*(t+t*t/2)/2;out={1:[],2:[]}
 for kind,h,x in [(2,y,p),(1,g,t)]:
  for i in np.where(h*np.roll(h,-1)<0)[0]:
   a=h[i]/(h[i]-h[(i+1)%len(h)]);out[kind].append(x[i]+a*(x[(i+1)%len(h)]-x[i]))
 return out
if __name__=='__main__':
 k=float(sys.argv[1]);out=seeds(k);print('seeds',out,flush=True)
 for p,q in [(1,4),(4,17),(17,72),(72,305),(305,1292),(1292,5473)]:
  for kind in ([1,2] if q%2==0 else [2]):
   for x in out[kind]:
    try:
     sol=root_scalar(lambda x:shot(x,k,q,kind),x0=x,fprime=True,method='newton',xtol=1e-14,maxiter=40);x=sol.root;z,_=initial(x,k,kind);w,J,h,f,v=it(z,k,q);W=winding(z,k,q);R=(2-np.trace(J))/4
     print('ROOT',p,q,kind,repr(x),R,np.linalg.norm(w-z),W,h,f,v,flush=True)
    except Exception as e:print('FAIL',q,kind,e,flush=True)
