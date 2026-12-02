import sympy as s
import numpy as np
import scipy
from scipy.integrate import quad
from scipy.optimize import brentq
# classical recurrence in positive variables
u,v=s.symbols('u v',positive=True)
x,y=u,v
for _ in range(5): x,y=y,s.factor((1+y)/x)
assert s.cancel(x-u)==s.cancel(y-v)==0
# exact quartic reflection anomaly and corrected square
p,q,h=s.symbols('p q h',real=True)
B=s.Function('B')(p); a4,a2,a0=[s.Function(a)(p) for a in ('a4','a2','a0')]
r=q-B/2
I=a4*r**4+a2*r**2+a0
assert s.expand(I.subs(q,B-q)-I)==0
assert s.expand(h*h*s.diff(B,p,2)*s.diff(I,q,3)/24-h*h*s.diff(B,p,2)*a4*r)==0
alpha,beta,gamma,delta,eta,zeta=s.symbols('alpha beta gamma delta eta zeta')
J=alpha*p*p*q*q+beta*p*p*q+gamma*p*q*q+delta*p*p+eta*p*q+zeta*q*q
star=0
from math import comb,factorial
for n in range(5):
    star+= (s.I*h/2)**n/factorial(n)*sum((-1)**j*comb(n,j)*s.diff(J,p,n-j,q,j)*s.diff(J,p,j,q,n-j) for j in range(n+1))
expected=J**2-h*h/4*(s.diff(J,p,2)*s.diff(J,q,2)-s.diff(J,p,q)**2)+h**4*alpha**2/4
assert s.expand(star-expected)==0
print('classical 5-cycle, quartic anomaly and Weyl square verified')
# real derivative g_h of phase of gamma(-x/sqrt(2pi h)); contour Im u=1/2
# integral from -infty to +infty; finite cutoff ±20; tails negligible on tested h

def g(x,h,order=0,cutoff=20):
    def f(v):
        u=v+.5j
        return (-h/4*(-1j*u)**order*np.exp(-1j*x*u)/(np.sinh(np.pi*u)*np.sinh(h*u/2))).real
    return quad(f,-cutoff,cutoff,epsabs=2e-11,epsrel=2e-11)[0]
for hval in (1.,.5,.2,.1,.05):
    c=brentq(lambda x:g(x,hval)-2*x,0,1,xtol=1e-13)
    C=g(c,hval,1)/2
    c0=np.log((1+np.sqrt(5))/2)
    err=max(abs(g(x,hval)-np.logaddexp(0,x)) for x in (-1.,0.,1.))
    assert abs(g(c,hval)-g(c,hval,cutoff=25))<1e-10
    print(hval,'center',c,'halftrace',C,'angle',np.arccos(C),'error softplus',err,'center shift',c-c0)
print('versions',s.__version__,np.__version__,scipy.__version__)
