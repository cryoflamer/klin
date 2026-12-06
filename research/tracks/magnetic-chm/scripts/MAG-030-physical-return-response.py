"""Exact physical Darboux return logarithm and centered response. SymPy QQ."""
import sympy as s
from sympy.polys.rings import ring
from sympy import QQ
R,x,y=ring('x,y',QQ); N=7

def tr(p,n=N):return R.from_dict({ij:c for ij,c in R(p).items() if sum(ij)<=n})
def hom(p,n):return tr(p,n)-tr(p,n-1)
def mul(a,b):return tr(a*b)
def uni(cs,z):
 p=R.zero
 for c in reversed(cs):p=mul(p,z)+c
 return p

def comp(p,a,b):
 aa=[R.one];bb=[R.one]
 for _ in range(N):aa.append(mul(aa[-1],a));bb.append(mul(bb[-1],b))
 return sum((c*mul(aa[i],bb[j]) for (i,j),c in p.items()),R.zero)
def compose(f,g):return tuple(comp(p,*g) for p in f)
def root(a):return uni([QQ.convert(s.binomial(s.Rational(1,2),i)) for i in range(N+1)],a-1)
B=root(1-QQ(2,3)*x-x*x/3)
C=uni([QQ((-1)**(i//2),3**(i//2)*int(s.factorial(i))) if i%2==0 else QQ(0) for i in range(N+1)],y)
S=uni([QQ((-1)**((i-1)//2),3**((i-1)//2)*int(s.factorial(i))) if i%2 else QQ(0) for i in range(N+1)],y)
V=tr((1-x)*(C-1)+B*S)
Xi=y
for _ in range(N):Xi=tr(y-(comp(V,x,Xi)-Xi))
assert comp(V,x,Xi)==y
F=(V,-comp(Xi,V,x))
print('F2',tuple(hom(p,2) for p in F))
assert tr(F[0].diff(x)*F[1].diff(y)-F[0].diff(y)*F[1].diff(x),N-1)==1

# Exact axis-normalized Darboux chart: U=A(u)=int du/B(u), W=B(u)*x.
ib=uni([QQ((-1)**i) for i in range(N+1)],B-1)
A=R.from_dict({(i+1,0):c/(i+1) for (i,j),c in ib.items() if i<N})
Ai=x
for _ in range(N):Ai=tr(x-(comp(A,Ai,y)-Ai))
assert comp(A,Ai,y)==x
chart=(A,mul(B,y))
chartinv=(Ai,mul(comp(ib,Ai,y),y))
assert compose(chart,chartinv)==(x,y)
F=compose(chart,compose(F,chartinv))
assert tuple(tr(p,2) for p in F)==(y,-x)
print('axis chart',tr(A,3),tr(B,2))
T=(x,y)
for _ in range(4):T=compose(F,T)
print('T3',tuple(hom(p,3) for p in T),'T4',tuple(hom(p,4) for p in T))
# log pullback on coordinate functions
L=[]
for z in (x,y):
 p=z; a=R.zero
 for i in range(1,4):p=comp(p,*T)-p;a+=(-1)**(i+1)*p/i
 L.append(tr(a))
for d in range(4,9):
 a,b=hom(L[0],d-1),hom(L[1],d-1)
 H=tr((y*a-x*b)/d,d) if d<=N else (y*a-x*b)/d
 assert H.diff(y)==a and -H.diff(x)==b,(d,H,a,b)
 print('H',d,H)
# Direct centred discrete response to high-degree G in physical chart.
# Only T through degree 5 is needed for output through n+4.
T5=tuple(tr(p,5) for p in T)
Ti=(x,y)
for _ in range(5):
    tmp=compose(T5,Ti);Ti=(tr(x-(tmp[0]-Ti[0]),5),tr(y-(tmp[1]-Ti[1]),5))
assert tuple(tr(p,5) for p in compose(T5,Ti))==(x,y)
H4=-x*x*y*y/9;H6=-(x**4*y*y+x*x*y**4)/108
def power(p,a,d):
 out=R.one
 for _ in range(a):out=tr(out*p,d)
 return out
def substitute_g(n,T):
 a=n//2;d=n+4
 return tr(power(T[0],a-1,d)*power(T[1],a+1,d)-power(T[0],a+1,d)*power(T[1],a-1,d),d)
for n in (8,12,16,24,32,64):
 a=n//2;g=x**(a-1)*y**(a+1)-x**(a+1)*y**(a-1);D=n+4;C=D//2
 def bracket(A,B):return A.diff(x)*B.diff(y)-A.diff(y)*B.diff(x)
 direct=(substitute_g(n,Ti)-substitute_g(n,T5))/2
 assert direct==bracket(H4,g)+bracket(H6,g),(n,direct-bracket(H4,g)-bracket(H6,g))
 beta=QQ((C-4)*C*C*(C-1),(C-2)**2*(C+1)*(C+2))
 H=bracket(H6,g);coef=(H.get((C-2,C+2),0)-beta*H.get((C,C),0))/(4*QQ(-2,9))
 assert coef==QQ(1,96)*(6-n-2*(n+6)*beta)
 print('DIRECT',n,'coefficient',coef,'per n',float(coef/n))
