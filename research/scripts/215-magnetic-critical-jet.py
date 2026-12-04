import sympy as S
from fractions import Fraction as Q
N=5
class P:
 def __init__(self,d=0): self.d=d if isinstance(d,dict) else ({(0,0):Q(d)} if d else {})
 def __add__(self,b):
  b=b if isinstance(b,P) else P(b); d=self.d.copy()
  for k,v in b.d.items(): d[k]=d.get(k,0)+v
  return P({k:v for k,v in d.items() if v})
 __radd__=__add__
 def __neg__(self):return P({k:-v for k,v in self.d.items()})
 def __sub__(self,b):return self+-P(b) if not isinstance(b,P) else self+-b
 def __rsub__(self,b):return -self+b
 def __mul__(self,b):
  b=b if isinstance(b,P) else P(b); d={}
  for (i,j),v in self.d.items():
   for (k,l),w in b.d.items():
    if i+j+k+l<=N: d[i+k,j+l]=d.get((i+k,j+l),0)+v*w
  return P({k:v for k,v in d.items() if v})
 __rmul__=__mul__
 def __pow__(self,n):
  p=P(1)
  for _ in range(n):p=p*self
  return p
 def eval(self,x,y):return sum((v*x**i*y**j for (i,j),v in self.d.items()),P())
 def expr(self,x,y):return sum(S.Rational(v.numerator,v.denominator)*x**i*y**j for (i,j),v in self.d.items())
X=P({(1,0):Q(1)});Y=P({(0,1):Q(1)}); z=S.symbols('z');a,b=S.symbols('X Y')
s=(Q(1,2)-X)**2+Q(1,2)*(1-Y)**2; ds=s-Q(3,4)
u=z+S.Rational(3,4)
cs=(u+S.Rational(1,4))**2/(2*u)-1
ks=(u+S.Rational(1,4))*S.sqrt((4*u-(u+S.Rational(1,4))**2)/2)/u
def lift(e):
 p=S.Poly(S.series(e,z,0,N+1).removeO(),z);return sum((Q(int(c.p),int(c.q))*ds**i for (i,),c in p.terms()),P())
c,k=lift(cs),lift(ks)
F=(c*(Q(1,2)-X)+Q(1,2)*k*(1-Y)-Q(1,2),-k*(Q(1,2)-X)+c*(1-Y)+1)
U,V=X,Y
for _ in range(4):U,V=(f.eval(U,V) for f in F)
print('F4 center:',S.factor((U-X).expr(a,b)),S.factor((V-Y).expr(a,b)))
xi,eta=S.symbols('xi eta');h=1/S.sqrt(2)
dx=(U-X).expr(a,b).subs({a:h*(-xi+eta),b:h*(xi+eta)},simultaneous=True);dy=(V-Y).expr(a,b).subs({a:h*(-xi+eta),b:h*(xi+eta)},simultaneous=True)
print('F4 angles:',S.factor((dy-dx)/(2*h)),S.factor((dy+dx)/(2*h)))
L=-Q(1,40)*((X+Y)**5-X**5-Y**5)
G=(Y+L,-X+L)
U,V=X,Y
for _ in range(4): U,V=(g.eval(U,V) for g in G)
print('CHM F4:',S.factor((U-X).expr(a,b)),S.factor((V-Y).expr(a,b)))
print('F linear:',*[S.Add(*(c*a**i*b**j for (i,j),c in S.Poly(g.expr(a,b),a,b).terms() if i+j==1)) for g in F])
import mpmath as m
m.mp.dps=80
rho=m.sqrt(3)/2; h=1/m.sqrt(2); alpha=m.asin(1/(2*rho))
def exact(x,y):
 t=m.sin(alpha+x); u=(1-rho*t-1j*rho*m.cos(alpha+x))*m.exp(1j*y);w=1-u
 tn=(1+rho*rho-abs(w)**2)/(2*rho);delta=m.atan2(rho*m.sqrt(1-tn*tn),1-rho*tn)
 return m.asin(tn)-alpha,m.arg(w)-delta
for i,j in [(1,1),(1,2),(2,-1),(-1,3)]:
 for e in map(m.mpf,['1e-4','1e-6','1e-8']):
  x,y=i*e,j*e; u,v=x,y
  for _ in range(4):u,v=exact(u,v)
  a5=m.mpf(i*i*j*(i*i+2*j*j))/2;b5=-m.mpf(i*j*j*(2*i*i+j*j))/2
  print('audit',i,j,m.nstr(e),m.nstr(max(abs((u-x)/e**5-a5),abs((v-y)/e**5-b5)),8))
print('versions',S.__version__,m.__version__)
