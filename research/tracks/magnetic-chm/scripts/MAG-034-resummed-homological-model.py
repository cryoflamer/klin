"""MAG-034: exact checks of the resummed continuous homological model."""
import sympy as s
from sympy.polys.rings import ring
from sympy import QQ
R,x,y=ring('x,y',QQ)
def tr(p,d):return R.from_dict({ij:c for ij,c in R(p).items() if sum(ij)<=d})
def mul(a,b,d):return tr(a*b,d)
def power(p,k,d):
 q=R.one
 for _ in range(k):q=mul(q,p,d)
 return q
def series(p,e,d):
 return sum(QQ.convert(s.binomial(e,k))*power(p-1,k,d) for k in range(d+1))
def comp(p,a,b,d):
 aa=[R.one];bb=[R.one]
 for _ in range(max((i for i,j in p),default=0)):aa.append(mul(aa[-1],a,d))
 for _ in range(max((j for i,j in p),default=0)):bb.append(mul(bb[-1],b,d))
 return sum((c*mul(aa[i],bb[j],d) for (i,j),c in p.items()),R.zero)
def pb(a,b):return a.diff(x)*b.diff(y)-a.diff(y)*b.diff(x)
def swap(p):return R.from_dict({(j,i):c for (i,j),c in p.items()})
def diag(p):return R.from_dict({(i,j):c for (i,j),c in p.items() if i==j})
A=1+(x*x+y*y)/12;B=1+x*x/12;C=1+y*y/12
# exact symbolic Jacobian from logarithmic derivatives, with radical multiplier sqrt(A)
xx,yy=s.symbols('x y');a,b,c=[p.as_expr() for p in (A,B,C)]
p=[s.diff(s.log(a*c/b),z)/4 for z in (xx,yy)];q=[s.diff(s.log(a*b/c),z)/4 for z in (xx,yy)]
jfac=s.factor((1+xx*p[0])*(1+yy*q[1])-xx*yy*p[1]*q[0])
want=1-xx**2*yy**2*(xx**2+yy**2+24)/((xx**2+12)*(yy**2+12)*(xx**2+yy**2+12))
assert s.cancel(jfac-want)==0
print('exact Jacobian factor PASS',jfac,flush=True)
d=7
u=tr(x*mul(mul(series(A,s.Rational(1,4),d),series(C,s.Rational(1,4),d),d),series(B,-s.Rational(1,4),d),d),d)
v=swap(u)
assert tr(u*u*v*v,10)==tr(x*x*y*y*A,10)
a,b=x,y
for k in range(4):a,b=tr(a+x-comp(u,a,b,d),d),tr(b+y-comp(v,a,b,d),d)
assert comp(u,a,b,d)==x and comp(v,a,b,d)==y
rho=tr(pb(a,b),6);assert swap(rho)==rho
H4=-x*x*y*y/9;H6=H4*(x*x+y*y)/12;H=H4+H6
kappa=QQ(-2,9)
for n in (8,12,16,24,32):
 N=n+8;m=n//2;G=x**(m-1)*y**(m+1)-x**(m+1)*y**(m-1)
 S=pb(H4,G)
 T=mul(comp(S,a,b,N),rho,N)
 D=diag(T)
 P=sum(c/(kappa*(j-i))*x**(i-1)*y**(j-1) for (i,j),c in T.items() if i!=j)
 assert swap(P)==-P and all(i%2==j%2==1 and min(i,j)>=3 for i,j in P)
 J=tr(pb(u,v),6)
 P0=comp(P,u,v,N-2);S0=mul(J,comp(D,u,v,N),N)
 assert tr(pb(H,P0)+S0-S,N)==0
 assert tr(P0,n)==G
 print('PASS',n,'through forcing degree',N,'diagonal first',D.get((m+2,m+2),0),'P terms',len(P0),flush=True)
