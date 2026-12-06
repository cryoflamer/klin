import sympy as s
from math import factorial, log
X,Y,z,k=s.symbols('X Y z k', nonzero=True)
I=X*Y
A0=X**3*Y**3*(X**2/(1-X**2)-Y**2/(1-Y**2))
L=lambda A: k*I*(X*s.diff(A,X)-Y*s.diff(A,Y))
G=2*k*X**4*Y**4*(X**2/(1-X**2)**2+Y**2/(1-Y**2)**2)
assert s.cancel(L(A0)-G)==0
assert s.cancel(G-G.xreplace({X:Y,Y:X}))==0
assert s.cancel(G-G.subs(X,-X))==0
# inverse centered multiplier verified exactly in series
N=24
M=sum(s.bernoulli(2*j,s.Rational(1,2))*z**(2*j)/s.factorial(2*j) for j in range(N//2+1))
D=sum(z**(2*j)/(2**(2*j)*s.factorial(2*j+1)) for j in range(N//2+1))
assert s.Poly(s.expand(M*D-1),z).terms()[-1][0][0]>N
print('centered inverse and forcing: PASS, degree',N)
x=s.symbols('x'); C=s.cos(x)
shear=4*(C-1)*((2-k)*C-(k+2))/((k+6)*C**2-(k+2))
beta=(3*k*k+14*k+6)/12
assert s.simplify(shear.series(x,0,6).removeO()-k*x*x-beta*x**4)==0
# check integrating factor on an arbitrary analytic test polynomial
for n in range(2,9):
    a=x*x*(1+x+x*x+x**3+x**4+x**5+x**6)
    sig=k+beta*x*x
    g=x*x*sig*s.diff(a,x)-n*s.diff(x*x*sig,x)*a/2
    # normalized sigma/k to avoid symbolic fractional powers
    factor=(1+beta*x*x/k)**(-s.Rational(n,2)-1)
    assert s.simplify(s.series(g*factor,x,0,n+2).removeO().expand().coeff(x,n+1))==0
print('physical shear and transverse residue: PASS, k=2..8')
# large-mode coefficients (kappa=1), d even approx j/log j
for j in (8,32,128,512):
    d=2*max(1,int(j/(2*log(j))))
    n=d+6+4*j
    c=abs(s.bernoulli(2*j,s.Rational(1,2))*d**(2*j)/s.factorial(2*j))
    root=float(s.exp(s.log(c)/n))
    print('j,d,total degree,coefficient root:',j,d,n,root)
