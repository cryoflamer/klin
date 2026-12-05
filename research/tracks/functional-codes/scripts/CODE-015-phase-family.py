import numpy as np
from scipy.optimize import brentq
from code013 import orbit,step,kl,f
from c013area import trace
import sys
# Compare distinct pairs inside the same fundamental seed interval.
for n,h,J0 in [(17,4,471),(305,72,6934)]:
 if n!=int(sys.argv[1]):continue
 arr,mu,v=orbit(n)
 scan=np.load('/tmp/c013_%d_-1.npy'%n)
 for m in range(3):
  J=J0+m*n
  rows=scan[(scan[:,0]==J)&(scan[:,1]==1)]
  assert len(rows)==2
  def path(t):
   x,y=np.longdouble(t)*v;z=[]
   for i in range(J+1):
    z.append(arr[i%n]+[x,y])
    if i<J:x,y=step(x,y,i,arr)
   return np.array(z)
  def shot(t):
   x,y=np.longdouble(t)*v
   for i in range(J):x,y=step(x,y,i,arr)
   q,p=arr[J%n]+[x,y];return float(p-kl*f(q)/2)
  ts=sorted(brentq(shot,min(r[3:5]),max(r[3:5]),xtol=1e-29,rtol=1e-15) for r in rows)
  print('PAIR',n,m,J,'nu',h*(-1-2*J)%n,'seed',ts,flush=True)
  for t in ts:
   z=np.array(path(t),float); idx=np.arange(J+1);o=np.array(arr,float)
   for w in [0.5,1.,2.]:
    d=np.linalg.norm((z[:,None,:]-o[None,:,:])*[1.,w],axis=2);near=d.argmin(axis=1);off=((near-idx)*h+n//2)%n-n//2
    switches=np.flatnonzero(np.r_[True,off[1:]!=off[:-1]])
    print('ITIN',n,m,'weight',w,'labels',np.unique(off).tolist(),'changes',len(switches)-1,'firstlast',int(switches[1]),int(switches[-1]),'terminal',int(off[-1]),flush=True)
    assert np.all(off[:n]==0) and np.all(off[-n:]==1)
   del d
  for N in [129,257]:
   tt=np.linspace(*ts,N,dtype=np.longdouble);q,p,g,D,margin,u,w=trace(tt,J,arr,v,1);ds=(tt[-1]-tt[0])/(N-1);a=2*g*u;S=ds/3*(a[0]+a[-1]+4*np.sum(a[1:-1:2])+2*np.sum(a[2:-1:2]))
   assert min(margin)>0 and max(abs(g[[0,-1]]))<1e-14 and min(abs(D[[0,-1]]))>.01
   print('AREA',n,m,N,float(S),'margin',float(min(margin)),'det',float(D[0]),float(D[-1]),'interior g changes',int(np.sum(g[1:-2]*g[2:-1]<0)),'q monotone',bool(np.all(u>0) or np.all(u<0)),'g sign',int(np.sign(g[N//2])),'qends',float(q[0]),float(q[-1]),flush=True)
