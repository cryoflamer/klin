import numpy as np
from code013 import orbit,step,kl,k,f,phy
from scipy.optimize import brentq
import sys

def trace(ts,j,arr,v,R):
 x=ts*v[0];y=ts*v[1];u=np.full_like(ts,v[0]);w=np.full_like(ts,v[1]);margin=np.full_like(ts,np.inf)
 for i in range(j+1):
  q,p=arr[i%len(arr),0]+x,arr[i%len(arr),1]+y
  if R==1:rq,rp=q,kl*f(q)-p
  else:rq,rp=2*(np.sqrt(1+2*p)-1)-q,p
  margin=np.minimum(margin,np.minimum(phy(q,p,k),phy(rq,rp,k)))
  if i==j:break
  x,y=step(x,y,i,arr);P=arr[(i+1)%len(arr),1]+y;d=np.sqrt(1+2*P);a=kl*(1+q);u,w=(2*a/d-1)*u-2*w/d,a*u-w
 g=p-kl*f(q)/2 if R==1 else q-(np.sqrt(1+2*p)-1)
 Wq,Wp=(u,kl*(1+q)*u-w) if R==1 else (-u+2*w/np.sqrt(1+2*p),w)
 D=(u*Wp-w*Wq)/np.hypot(u,w)/np.hypot(Wq,Wp)
 return q,p,g,D,margin,u,w

def run(n,j,R,sign):
 arr,mu,v=orbit(n);a=np.load('/tmp/c013_%d_%d.npy'%(n,sign));rows=a[(a[:,0]==j)&(a[:,1]==R)]
 assert len(rows)==2
 def fun(t):return float(trace(np.array([t],dtype=np.longdouble),j,arr,v,R)[2][0])
 ts=sorted(brentq(fun,min(row[3:5]),max(row[3:5]),xtol=1e-29,rtol=1e-15) for row in rows)
 for t in ts:
  z=trace(np.array([t],dtype=np.longdouble),j,arr,v,R);print('ROOT',n,j,R,t,[float(a[0]) for a in z[:5]],flush=True)
 for N in [257,513,1025,2049]:
  t=np.linspace(*ts,N,dtype=np.longdouble);q,p,g,D,m,u,w=trace(t,j,arr,v,R)
  # signed loop integral p dq difference from mirror, R1; R2 using q dp instead
  integrand=2*g*(u if R==1 else w)
  h=(t[-1]-t[0])/(N-1);area=h/3*(integrand[0]+integrand[-1]+4*np.sum(integrand[1:-1:2])+2*np.sum(integrand[2:-1:2]));changes=np.sum(g[1:-2]*g[2:-1]<0)
  print('AREA',n,N,float(area),'margin',float(min(m)),'interior changes',changes,'range q',float(min(q)),float(max(q)),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
