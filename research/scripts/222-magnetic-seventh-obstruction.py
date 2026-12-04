import sympy as S
from fractions import Fraction as Q
N=7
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
 def diff(self,k):return P({(i-(k==0),j-(k==1)):v*(i if k==0 else j) for (i,j),v in self.d.items() if (i if k==0 else j)})
 def cut(self,n):return P({k:v for k,v in self.d.items() if sum(k)<=n})
 def deg(self,n):return P({k:v for k,v in self.d.items() if sum(k)==n})
X=P({(1,0):Q(1)});Y=P({(0,1):Q(1)}); z=S.symbols('z');a,b=S.symbols('p y')
def lift(e,ds,n=N):
 p=S.Poly(S.series(e,z,0,n+1).removeO(),z);return sum((Q(int(c.p),int(c.q))*ds**i for (i,),c in p.terms()),P())
s=(Q(1,2)-X)**2+Q(1,2)*(1-Y)**2; ds=s-Q(3,4);u=z+S.Rational(3,4)
c=lift((u+S.Rational(1,4))**2/(2*u)-1,ds);k=lift((u+S.Rational(1,4))*S.sqrt((4*u-(u+S.Rational(1,4))**2)/2)/u,ds)
F=(c*(Q(1,2)-X)+Q(1,2)*k*(1-Y)-Q(1,2),-k*(Q(1,2)-X)+c*(1-Y)+1)
U,V=X,Y
for _ in range(4):U,V=(f.eval(U,V) for f in F)
# physical inverse chart for scaled flat (p,Y)=h*(X,Y), h=1/sqrt(2)
angle=(X*(1-Y*Q(1,2)+Y**2*Q(1,2))).cut(3) # phi/h
w=Y+Q(1,4)*Y**2-Q(1,12)*Y**3 # p0/h
rt=Q(1,2)*(1-w); A=1-rt; B=lift(S.sqrt(2*(S.Rational(3,4)-(1-z)**2/4)),w,3) # physical B/h
cs=1-angle**2*Q(1,4); sn=angle-angle**3*Q(1,12) # sin(phi)/h
T=((A*cs+Q(1,2)*B*sn-Q(1,2)).cut(3),(1+A*sn-B*cs).cut(3))
print('T',*[t.expr(a,b) for t in T])
D=[[(t.diff(i)).cut(2) for i in [0,1]] for t in T];det=(D[0][0]*D[1][1]-D[0][1]*D[1][0]).cut(2);d0=det.d[0,0];ds=(det-d0)* (1/d0);di=(1-ds+ds**2)*(1/d0)
U,V=(U-X).eval(*T),(V-Y).eval(*T)
M=(di*(D[1][1]*U-D[0][1]*V),di*(-D[1][0]*U+D[0][0]*V))
print('F4 scaled',*[S.factor(t.expr(a,b)) for t in M]);print('F4 degree6',*[t.deg(6).expr(a,b) for t in M])
fp=(3*S.cos(z)**2-1)/(2*S.cos(z)*(2*S.cos(z)-1));f7=S.integrate(S.series(fp,z,0,7).removeO(),z);print('f7',f7)
coeff=[Q(f7.coeff(z,j))*Q(1,2)**((j-1)//2) for j in [5,7]];print('scaled coeff',coeff)
def f(v):return v+coeff[0]*v**5+coeff[1]*v**7
def fi(v):return v-coeff[0]*v**5-coeff[1]*v**7
q=fi(X)+Y;Pnew=f(q)-X;G=(Pnew,fi(Pnew)-q)
U,V=X,Y
for _ in range(4):U,V=(g.eval(U,V) for g in G)
GG=(U-X,V-Y);print('G4 scaled',*[S.factor(t.expr(a,b)) for t in GG])
D7=[S.factor((u-v).deg(7).expr(a,b)) for u,v in zip(M,GG)];print('D7',D7)
print('lower delta',*[S.expand((u-v).cut(6).expr(a,b)) for u,v in zip(M,GG)])
H8=S.integrate(D7[0],b);H8+=S.integrate(-D7[1]-S.diff(H8,a),a);print('H8',S.factor(H8),'check',S.simplify(S.diff(H8,b)-D7[0]),S.simplify(-S.diff(H8,a)-D7[1]));H6=a*a*b*b*(a*a+b*b)/16;H4=a*a*b*b;print('bracket',S.factor(S.diff(H6,a)*S.diff(H4,b)-S.diff(H6,b)*S.diff(H4,a)))
