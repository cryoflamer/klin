"""Exact rational comparison of three normal-form inverse recursions.
Run: python verify_universal_convergence.py 6
"""
from fractions import Fraction as R
from math import comb
import sys,time

def calc(N,h):
 I={(0,0):R(1)};P={(1,0):R(1)};Q={(0,1):R(1)}
 def add(*ts):
  o={}
  for t in ts:
   for k,v in t.items():o[k]=o.get(k,0)+v
  return {k:v for k,v in o.items() if v}
 def sc(t,c):return {k:v*c for k,v in t.items() if v*c}
 def mul(t,u):
  o={}
  for (i,j),v in t.items():
   for (k,l),w in u.items():
    if i+j+k+l<=N:
     z=i+k,j+l;o[z]=o.get(z,0)+v*w
  return {k:v for k,v in o.items() if v}
 def powers(t):
  ps=[I]
  for _ in range(N):ps.append(mul(ps[-1],t))
  return ps
 def comp(c,t):
  ps=powers(t);return add(*(sc(ps[i+1],v) for i,v in enumerate(c) if v))
 c=[R(1)]
 for i in range(1,N):c.append(-sum(h[j-1]*c[i-j] for j in range(1,i+1)))
 f=[v/(i+1) for i,v in enumerate(c)];inv=[R(1)]+[R(0)]*(N-1)
 for i in range(2,N+1):inv[i-1]=-comp(f,comp(inv,P)).get((i,0),0)
 assert comp(f,comp(inv,P))==P
 p,q=P,Q
 for _ in range(4):
  x=comp(inv,p);pp=add(comp(f,add(x,q)),sc(p,-1));q=add(comp(inv,pp),sc(x,-1),sc(q,-1));p=pp
 ps,qs=powers(p),powers(q);cache={}
 def delta(t):
  out=[]
  for k,v in t.items():
   if k not in cache:cache[k]=add(mul(ps[k[0]],qs[k[1]]),{k:-1})
   out.append(sc(cache[k],v))
  return add(*out)
 assert all(sum(k)>=3 for t in (P,Q) for k in delta(t))
 def log(t):
  o={};i=0
  while t:
   t=delta(t);i+=1;o=add(o,sc(t,R((-1)**(i+1),i)));assert i<=N
  return o
 V,W=log(P),log(Q);H={(i,j+1):v/(j+1) for (i,j),v in V.items()}
 assert W=={(i-1,j):-i*v for (i,j),v in H.items() if i}
 assert all(i>=2 and j>=2 for i,j in H)
 def pois(t,u):
  o={}
  for (i,j),v in t.items():
   for (k,l),w in u.items():
    c=i*l-j*k
    if c and i+j+k+l-2<=N+1:
     z=i+k-1,j+l-1;o[z]=o.get(z,0)+c*v*w
  return {k:v for k,v in o.items() if v}
 A=H[2,2]
 for deg in range(5,N+2):
  gen={(i-1,j-1):-v/(2*A*(j-i)) for (i,j),v in H.items() if i+j==deg and i!=j}
  term=H;i=0
  while term and gen:
   i+=1;term=sc(pois(term,gen),R(1,i));H=add(H,term);assert i<=N
  assert all(i==j for i,j in H if i+j==deg)
 return H
if __name__=='__main__':
 M=int(sys.argv[1]) if len(sys.argv)>1 else 6
 base=[R((-1)**i) for i in range(1,4*M-1)]
 families={name:base.copy() for name in ('even','odd','mixed')}
 for h in families.values():h[0]+=R(1,100)
 for m in range(2,M+1):
  d=4*m;N=d-1;t=time.time();target=calc(N,base[:N-1]);D=R(comb(d,d//2),m*(d-1));S=D*families['even'][0]*R((d-4)**2,4*(d-2))
  for name,h in families.items():
   H=calc(N,h[:N-1]);err=target[d//2,d//2]-H[d//2,d//2]
   if name=='even':a,b=R(0),err/D
   elif name=='odd':a,b=err/S,R(0)
   else:a,b=err*S/(S*S+D*D),err*D/(S*S+D*D)
   h[d-4]+=a;h[d-3]+=b
   assert calc(N,h[:N-1])==target
   print(m,name,'target',str(target[d//2,d//2]),'odd_delta',float(a),'even_delta',float(b),'seconds',time.time()-t,flush=True)
