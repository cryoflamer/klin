import numpy as np, mpmath as mp
import sys
from wedge010b import phy
mp.mp.dps=65
K=mp.mpf('1.1813714997082354'); k=float(K); kl=np.longdouble(str(K))
f=lambda x:x+x*x/2
roots={17:(2,'.5119663357275047309871819383472199'),72:(1,'.6691519893237438587434978172471127'),305:(2,'.513732083501324336486827845565959'),1292:(1,'.668760514965931038381086311312088')}
def mpF(q,p):
 P=K*f(q)-p;return 2*(mp.sqrt(1+2*P)-1)-q,P
def seed(t,kind):return (mp.sqrt(1+2*t)-1,t) if kind==2 else (t,K*f(t)/2)
def orbit(n):
 kind,rt=roots[n]
 def shot(t):
  q,p=seed(t,kind)
  for _ in range(n//2):q,p=mpF(q,p)
  return p-f(q) if (kind==2)==(n%2==0) else p-K*f(q)/2
 rt=mp.findroot(shot,(mp.mpf(rt),mp.mpf(rt)+mp.mpf('1e-12')),tol=mp.mpf('1e-55'))
 q,p=seed(rt,kind);z0=mp.matrix([q,p]);M=mp.eye(2);arr=[]
 for _ in range(n):
  arr.append((q,p));Q,P=mpF(q,p);d=mp.sqrt(1+2*P);a=K*(1+q);M=mp.matrix([[2*a/d-1,-2/d],[a,-1]])*M;q,p=Q,P
 assert mp.norm(mp.matrix([q,p])-z0)<mp.mpf('1e-45')
 tr=M[0,0]+M[1,1];mu=(tr+mp.sqrt(tr*tr-4))/2;v=mp.matrix([M[0,1],mu-M[0,0]]);v/=mp.norm(v);v=v if v[0]>0 else -v
 arr=np.array([[str(q),str(p)] for q,p in arr],dtype=np.longdouble);v=np.array([str(x) for x in v],dtype=np.longdouble)
 print('ORBIT',n,kind,mp.nstr(rt,25),'R',mp.nstr((2-tr)/4,15),'mu',mp.nstr(mu,15),'minphys',min(phy(*arr.T,k)),flush=True)
 return arr,np.longdouble(str(mu)),v

def step(x,y,j,arr):
 a,b=arr[j%len(arr)];P0=arr[(j+1)%len(arr),1];P=kl*x*(1+a+x/2)-y;d=np.sqrt(1+2*(P0+P));d0=np.sqrt(1+2*P0);return 4*P/(d+d0)-x,P

def scan(n,arr,mu,v,eps=1e-7):
 s=arr[0];gap=min(np.linalg.norm(arr[1:]-s,axis=1));print('gap',float(gap),flush=True)
 for sign in [-1,1]:
  ts=np.linspace(1,mu,513,dtype=np.longdouble)*gap*eps*sign;x=ts*v[0];y=ts*v[1];good=np.ones(len(ts),bool);candidates=[]
  for j in range(1,31*n+1):
   x,y=step(x,y,j-1,arr);q,p=arr[j%n,0]+x,arr[j%n,1]+y;good &= np.isfinite(q)&np.isfinite(p)&(phy(q,p,k)>0)
   for R in [1,2]:
    g=p-kl*f(q)/2 if R==1 else q-(np.sqrt(1+2*p)-1)
    ids=np.flatnonzero(good[:-1]&good[1:]&(g[:-1]*g[1:]<0))
    for i in ids:
     z=np.array([q[i],p[i]]);dist=min(np.linalg.norm(arr-z,axis=1))
     if dist<gap*1e-4:continue
     candidates.append((j,R,sign,float(ts[i]),float(ts[i+1]),float(dist/gap)))
   if not good.any():break
  print('SCAN',n,sign,'num',len(candidates),'first',candidates[:12],flush=True)
  np.save('/tmp/c013_%d_%d.npy'%(n,sign),np.array(candidates))
if __name__=='__main__':
 for n in map(int,sys.argv[1:]):
  arr,mu,v=orbit(n);scan(n,arr,mu,v)
