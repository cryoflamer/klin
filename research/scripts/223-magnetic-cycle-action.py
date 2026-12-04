import sympy as s
from fractions import Fraction as Q
from math import factorial
N=8
class P:
 def __init__(self,d=0): self.d=d if isinstance(d,dict) else ({(0,0):Q(d)} if d else {})
 def __add__(self,b):
  b=b if isinstance(b,P) else P(b); d=self.d.copy()
  for k,v in b.d.items(): d[k]=d.get(k,0)+v
  return P({k:v for k,v in d.items() if v})
 __radd__=__add__
 def __neg__(self):return P({k:-v for k,v in self.d.items()})
 def __sub__(self,b):return self+-b if isinstance(b,P) else self+P(-b)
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
 def diff(self,k):return P({(i-(k==0),j-(k==1)):v*(i if k==0 else j) for (i,j),v in self.d.items() if (i if k==0 else j)})
 def deg(self,n):return P({k:v for k,v in self.d.items() if sum(k)==n})
 def cut(self,n):return P({k:v for k,v in self.d.items() if sum(k)<=n})
 def expr(self):return sum(s.Rational(v.numerator,v.denominator)*X**i*Y**j for (i,j),v in self.d.items())
X,Y=s.symbols('X Y');x=P({(1,0):Q(1)});y=P({(0,1):Q(1)})
# angular coordinates physical = h times x,y, h=1/sqrt(2); normalize action by c*h^2
# cos(h*z), sin(h*z)/h
co=lambda z:sum((Q((-1)**i,2**i*factorial(2*i))*z**(2*i) for i in range(5)),P())
si=lambda z:sum((Q((-1)**i,2**i*factorial(2*i+1))*z**(2*i+1) for i in range(4)),P())
L2=3+2*co(x-y)-2*co(x)-2*co(y)
# W'(L)=sqrt(1-L²/3); d W/d L² / c = sqrt((3-L²)/2)/(2 sqrt(L²)); c=sqrt(2/3)
z=s.symbols('z'); v=s.series(s.sqrt(1-z/2)/(2*s.sqrt(1+z)),z,0,4).removeO();inte=s.integrate(v,z)
rad=2*sum((Q(int(a.p),int(a.q))*(L2-1)**i for (i,),a in s.Poly(inte,z).terms()),P())
# b/c=h; sin physical = h*si, divide by h² -> si
flux=si(y-x)-si(y)+si(x)
A=rad+flux
# four angles x+u,y+v,-x+u,-y+v
Ax=A.diff(0);Ay=A.diff(1)
def terms(u,v):
 Z=[x+u,y+v,-x+u,-y+v]
 return [(Z[i],Z[(i+1)%4]) for i in range(4)]
def grads(u,v):
 du=dv=P()
 for i,(a,b) in enumerate(terms(u,v)):
  d1=Ax.eval(a,b);d2=Ay.eval(a,b)
  if i%2==0:du+=d1;dv+=d2
  else:dv+=d1;du+=d2
 return du,dv
u=v=P()
# leading du=4v,dv=4u
for n in range(2,7):
 du,dv=grads(u,v);u-=Q(1,4)*dv.deg(n);v-=Q(1,4)*du.deg(n)
print('u',s.factor(u.expr()),'v',s.factor(v.expr()))
for name,act in [('rad',rad),('flux',flux),('total',A)]:
 R=sum((act.eval(a,b) for a,b in terms(u,v)),P())
 for n in [4,6,8]:print(name,n,s.factor(R.deg(n).expr()))
print('gradient residual <=6',[g.cut(6).expr() for g in grads(u,v)])
# Recover the canonical eighth-degree term and compare Research 222.
A6=X**2*Y**2*(X**2+Y**2)/16
A8=-X**2*Y**2*(8*X**4+77*X**2*Y**2+8*Y**4)/384
corr=s.expand(s.diff(A6,X)*X*Y**2/2+s.diff(A6,Y)*X**2*Y/2)
H8=s.factor(A8+corr)
G8=X**2*Y**2*(16*X**4+40*X**2*Y**2+16*Y**4)/384
print('canonical correction',s.factor(corr),'H8',H8,'difference',s.factor(H8-G8))
# Independent evaluation of the exact cyclic action at constrained stationary offsets.
import mpmath as m
m.mp.dps=70
h=1/m.sqrt(2);rho=m.sqrt(3)/2;c=m.sqrt(m.mpf(2)/3);b=1/(2*rho)
def W(L):
 g=m.asin(L/(2*rho));return rho*g+L*m.cos(g)/2
W0=W(1)
def action(x,y,u,v,part):
 Z=[h*(x+u),h*(y+v),h*(-x+u),h*(-y+v)];R=B=0
 for a,d in zip(Z,Z[1:]+Z[:1]):
  L=abs(m.exp(1j*a)+m.exp(1j*d)-1)
  R+=W(L)-W0; B+=b*(m.sin(d-a)-m.sin(d)+m.sin(a))
 return (R if part=='rad' else B if part=='flux' else R+B)/(c*h*h)
for e in map(m.mpf,['.01','.003','.001']):
 x=e;y=2*e
 def fun(u,v):return action(x,y,u,v,'total')
 u,v=m.findroot(lambda u,v:(m.diff(lambda a:fun(a,v),u),m.diff(lambda a:fun(u,a),v)),(-x*y/2,x*y/2))
 R=action(x,y,u,v,'rad');B=action(x,y,u,v,'flux')
 for name,val,c4,c6 in [('rad',R,-8,m.mpf(95)/12),('flux',B,8,-m.mpf(20)/3),('total',R+B,0,m.mpf(5)/4)]:
  print('numeric',m.nstr(e),name,m.nstr((val-c4*e**4-c6*e**6)/e**8,12))
print('versions',s.__version__,m.__version__)
