"""Exact formal second-order phase coefficients in the universal family.
No spectral discretization. hbar=1, cubic coefficient a=1;
restore a and hbar by homogeneity. t=tan(theta/2)>0, t!=1.
"""
import sympy as s
from functools import lru_cache
I=s.I;t=s.symbols('t',positive=True);b=s.symbols('b',real=True)
n=s.symbols('n',integer=True,nonnegative=True);j=s.symbols('j',real=True)
z=(1-I*t)/(1+I*t);k=2/(1+t*t)
@lru_cache(None)
def power(start,d,c):
    # Unnormalized Bargmann basis: a|n>=n|n-1>, adagger|n>=|n+1>.
    v={start:s.S.One}
    for _ in range(d):
        w={}
        for q,a in v.items():
            w[q-1]=w.get(q-1,0)+(n+q)*c*a
            w[q+1]=w.get(q+1,0)+s.conjugate(c)*a
        v={q:s.expand(a) for q,a in w.items()}
    return v

def el(m,q,d,c):return power(q,d,c).get(m,0)/(2*t)**(d//2)
def L(m,q):return -el(m,q,4,s.S.One)/2
def R(m,q):return k*el(m,q,4,1-I*t)/4
T1=s.cancel(L(0,0)+R(0,0))
T2=I*((1-b/3)*el(0,0,6,s.S.One)+k*b*el(0,0,6,1-I*t)/6)-el(0,0,8,s.S.One)/8-k*k*el(0,0,8,1-I*t)/32
T2=s.cancel(T2)
for m in range(-4,5,2):
    r=z**m;T2-=s.cancel(L(0,m)*r*R(m,0))
    if m:T2-=s.cancel((L(0,m)*r+R(0,m))*(L(m,0)+r*R(m,0))/(1-r))
T1=s.cancel(T1.subs(n,j-s.Rational(1,2)))
assert s.cancel(T1-s.Rational(3,4)*(j*j+s.Rational(1,4)))==0
T2=s.cancel((T2+(L(0,0)+R(0,0))**2/2)/I)
T2=s.Poly(s.expand(T2.subs(n,j-s.Rational(1,2))),j)
c3=(80*b*t**4+80*b*t**2-160*b-51*t**4-78*t**2+237)/(96*t*(t*t-1))
c1=(400*b*t**4+400*b*t**2-800*b-201*t**4-138*t**2+1527)/(384*t*(t*t-1))
assert s.cancel(T2.as_expr()-c3*j**3-c1*j)==0
B=s.factor(s.solve(T2.coeff_monomial(j**3),b)[0])
res=s.factor(T2.coeff_monomial(j).subs(b,B))
assert s.cancel(B-3*(17*t**4+26*t**2-79)/(80*(t*t-1)*(t*t+2)))==0
assert s.cancel(res-3*(3*t**4+14*t*t+19)/(64*t*(t*t-1)))==0
assert B.subs(t,s.Rational(1,2))==s.Rational(127,80)
assert res.subs(t,s.Rational(1,2))==-s.Rational(363,128)
print('SymPy',s.__version__,'T1=',T1,'T2=',s.factor(T2.as_expr()))
print('b/a^2=',B,'residual linear/a^2=',res)
print('t=1/2:',B.subs(t,s.Rational(1,2)),res.subs(t,s.Rational(1,2)))
