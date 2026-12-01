from fractions import Fraction as R
from math import factorial
import sys,time
N=int(sys.argv[1]) if len(sys.argv)>1 else 11
P={(1,0):R(1)};Q={(0,1):R(1)};one={(0,0):R(1)}
def add(*ts):
 o={}
 for t in ts:
  for k,v in t.items():o[k]=o.get(k,0)+v
 return {k:v for k,v in o.items() if v}
def scale(t,v):return {k:w*v for k,w in t.items() if w*v}
def mul(t,u):
 o={}
 for (i,j),v in t.items():
  for (k,l),w in u.items():
   if i+j+k+l<=N:
    h=i+k,j+l;o[h]=o.get(h,0)+v*w
 return {k:v for k,v in o.items() if v}
def comp(co,t):
 o={};power=one
 for coef in co:
  power=mul(power,t)
  if coef:o=add(o,scale(power,coef))
 return o
def powers(t):
 ps=[one,t]
 for _ in range(2,N+1):ps.append(mul(ps[-1],t))
 return ps
def calc(f):
 inv=[R(1)]+[R(0)]*(N-1)
 for k in range(2,N+1):inv[k-1]=-comp(f,comp(inv,P)).get((k,0),R(0))
 assert comp(f,comp(inv,P))==P
 p,q=P,Q
 for _ in range(4):
  x=comp(inv,p);pp=add(comp(f,add(x,q)),scale(p,-1));qq=add(comp(inv,pp),scale(x,-1),scale(q,-1));p,q=pp,qq
 ps,qs=powers(p),powers(q)
 def delta(t):return add(*(scale(mul(ps[i],qs[j]),v) for (i,j),v in t.items()),scale(t,-1))
 def log(t):
  o={};k=0
  while t:
   t=delta(t);k+=1;o=add(o,scale(t,R((-1)**(k+1),k)))
   assert k<=N
  return o
 V,W=log(P),log(Q);H={(i,j+1):v/(j+1) for (i,j),v in V.items()}
 assert W=={(i-1,j):-i*v for (i,j),v in H.items() if i}
 assert all(i>=2 and j>=2 for i,j in H)
 def poisson(t,u):
  o={}
  for (i,j),v in t.items():
   for (k,l),w in u.items():
    coef=i*l-j*k
    if coef and i+j+k+l-2<=N+1:
     h=i+k-1,j+l-1;o[h]=o.get(h,0)+coef*v*w
  return {k:v for k,v in o.items() if v}
 A=H[2,2]
 for deg in range(5,N+2):
  gen={(i-1,j-1):-v/(2*A*(j-i)) for (i,j),v in H.items() if i+j==deg and i!=j}
  term=H;k=0
  while term and gen:
   k+=1;term=scale(poisson(term,gen),R(1,k));H=add(H,term)
   assert k<=N
  assert all(i==j for i,j in H if i+j==deg)
 print('NF:',H,flush=True)
 return H
for name,f in [('exp',[R(1,factorial(k)) for k in range(1,N+1)]),('sin',[R((-1)**((k-1)//2),factorial(k)) if k%2 else R(0) for k in range(1,N+1)]),('wedge',[R(1),R(1,2)]+[R(0)]*(N-2))]:
 t=time.time();print(name,flush=True);H=calc(f);print('seconds',time.time()-t,flush=True)
