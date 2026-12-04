import sympy as S
from fractions import Fraction as F
N=4
hs=S.symbols("h"); K=S.QQ.frac_field(hs); h=K.gens[0]
class P:
 def __init__(self,d=0): self.d=d if isinstance(d,dict) else ({(0,0):K(d)} if d else {})
 def __add__(self,b):
  b=b if isinstance(b,P) else P(b);d=self.d.copy()
  for k,v in b.d.items():d[k]=d.get(k,0)+v
  return P({k:v for k,v in d.items() if v})
 __radd__=__add__
 def __neg__(self):return P({k:-v for k,v in self.d.items()})
 def __sub__(self,b):return self+-P(b) if not isinstance(b,P) else self+-b
 def __rsub__(self,b):return -self+b
 def __mul__(self,b):
  b=b if isinstance(b,P) else P(b);d={}
  for (i,j),v in self.d.items():
   for (k,l),w in b.d.items():
    if i+j+k+l<=N:d[i+k,j+l]=d.get((i+k,j+l),0)+v*w
  return P(d)
 __rmul__=__mul__
 def __pow__(self,n):
  z=P(1)
  for _ in range(n):z=z*self
  return z
 def power(self,r):
  c=self.d[0,0];v=(self-c)*(1/c);k=F(1);z=P(1)
  for i in range(1,N+1):k*=F(r-i+1,i);z+=k*v**i
  if r==F(1,2):
   return z*(K(1)/2 if c==K(1)/4 else h)
  return z*c**r
 def __truediv__(self,b):return self*b.power(-1) if isinstance(b,P) else self*(K.one/b)
 def coeff(self,i,j):return self.d.get((i,j),0)
x=P({(1,0):F(1)});t=P({(0,1):F(1)})
for _ in [0]:
 rho2=h*h+F(1,4);p=h+x;co=1-t*t/2+t**4/24;si=t-t**3/6;B=p/co;A=1-(rho2-B*B).power(F(1,2));X=A*co+B*si;H=p-A*si;Z=1-X;s=Z*Z+H*H;Am=(1+s-rho2)/2;Bm=(s-Am*Am).power(F(1,2));q=(p+Bm*(Am*Z+Bm*H)/s)/2
 z=S.symbols('z');cs=[sum(K.to_sympy(K(q.coeff(i,j)))*z**i for i in range(5-j)) for j in range(5)];m,a,b,c,d=cs;L=-2*b/a**2;L0=L.subs(z,0);L1=(S.diff(L,z)/S.diff(m,z)).subs(z,0);L2=(S.diff(S.diff(L,z)/S.diff(m,z),z)/S.diff(m,z)).subs(z,0);a,b,c,d=[v.subs(z,0) for v in [a,b,c,d]];res=S.simplify(d+L0*(a*c+b*b/2)+(L1+L0**2)*a*a*b/2+(L2+3*L0*L1+L0**3)*a**4/24);print("cs",[S.factor(v) for v in cs]);print("L",*[S.factor(v) for v in [L0,L1,L2]]);print("res",S.factor(res))
