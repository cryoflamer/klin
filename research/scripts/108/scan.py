import sys, pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parent.parent/'94'))
from standard import *
from scipy.optimize import brentq
import json

def search(m):
 pq=[(p,q) for p,q in conv(m,15) if m*m+1<=q<=25000];print('class',m,pq,flush=True)
 cache={q:{0.: [None,None]} for p,q in pq}
 def R(p,q,K):
  c=cache[q]; prev=min(c,key=lambda v:abs(v-K));u=c[prev]
  while abs(prev-K)>1e-15:
   step=min(abs(K-prev),.005);sg=np.sign(K-prev)
   while True:
    kk=prev+sg*step if step<abs(K-prev) else K
    try: v=[solve(p,q,j,kk,u[j]) for j in range(2)];break
    except ValueError:
     step*=.5
     if step<1e-10:raise
   prev=kk;u=v;c[kk]=u
  return max(getR(p,q,j,K,u[j]) for j in range(2))
 p,q=pq[0];P,Q=pq[1];prev=None;root=None
 for K in np.arange(.005,1.005,.005):
  try:r=R(p,q,K);s=R(P,Q,K)
  except Exception as e:print('scan failure',K,str(e),flush=True);break
  if max(r,s)>.02 and prev and prev[1]<0 and s-r>0:
   root=brentq(lambda k:R(P,Q,k)-R(p,q,k),prev[0],K,xtol=2e-14);print('cross',m,q,Q,repr(root),R(P,Q,root),flush=True);break
  prev=(K,s-r)
 if root is None:return
 prevroot=root
 for (p,q),(P,Q) in zip(pq[1:],pq[2:]):
  try:
   r=R(p,q,prevroot);s=R(P,Q,prevroot); print('at prev',m,q,Q,repr(prevroot),r,s,flush=True)
   fn=lambda k:R(P,Q,k)-R(p,q,k)
   width=1e-8
   for _ in range(20):
    lo=prevroot-width;hi=prevroot+width
    a=fn(lo);b=fn(hi)
    if a<0<b:break
    width*=2
   else:raise ValueError('no bracket')
   root=brentq(fn,lo,hi,xtol=2e-14);print('cross',m,q,Q,repr(root),R(P,Q,root),flush=True);prevroot=root
  except Exception as e:print('cross failure',m,q,Q,str(e),flush=True);break
 print('reference',m,repr(prevroot),flush=True)
if __name__=='__main__':
 for m in map(int,sys.argv[1:]):search(m)
