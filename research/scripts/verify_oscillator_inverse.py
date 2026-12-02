"""Check analytic identities and local stationary phase of logarithmic f."""
import sympy as s
import numpy as np
import scipy
from scipy.integrate import quad

x,l,p,t,u,v,k=s.symbols('x l p t u v k', real=True)
f=s.log(1+l*x)/l
I=lambda z:(s.exp(l*z)-1-l*z)/l**2
X=lambda z:(s.exp(l*z)-1)/l
assert s.simplify(I(p)+I(t)-I(p+t)+X(p)*X(t))==0
c=s.simplify(5*s.diff(f,x,2)**2/(24*s.diff(f,x)**3)-s.diff(f,x,3)/(8*s.diff(f,x)**2))
assert s.simplify(c+l*l/(24*(1+l*x)))==0
a=lambda u,v:-l*l/(24*(1+l*u)*(1+l*v))
av=s.factor(a(u,v)+a(v,-u)+a(-u,-v)+a(-v,u))
assert s.simplify(av+l*l/(6*(1-l*l*u*u)*(1-l*l*v*v)))==0
M=s.Matrix([[k-1,k],[k-2,k-1]])
J=s.Matrix([[0,1],[-1,0]])
G=s.diag(2-k,k)
assert M==(k-1)*s.eye(2)+J*G
assert s.simplify((J*G)**2+k*(2-k)*s.eye(2))==s.zeros(2)
print('versions',s.__version__,np.__version__,scipy.__version__)
print('stationary phase coefficient:',c)
print('four-step coefficient:',av)
# Local oscillatory integral, lambda=1. Smooth cutoff in |x-x0|<.6,
# equal to one in |x-x0|<=.3. Subtract stationary action analytically.
def bump(z):
    a=abs(z)
    if a<=.3:return 1.
    if a>=.6:return 0.
    t=(a-.3)/.3
    A=np.exp(-1/t);B=np.exp(-1/(1-t))
    return B/(A+B)
for x0 in (0.,.2):
    target=-1/(24*(1+x0))
    for hbar in (.001,.0005,.00025):
        def S(z):
            # (1+x0+z) log[(1+x0+z)/(1+x0)] - z
            return ((1+x0+z)*np.log1p(z/(1+x0))-z)/hbar
        opts=dict(epsabs=1e-11,epsrel=1e-11,limit=3000,points=[-.3,0,.3])
        a0=quad(lambda z:bump(z)*np.cos(S(z)),-.6,.6,**opts)[0]
        b0=quad(lambda z:bump(z)*np.sin(S(z)),-.6,.6,**opts)[0]
        ratio=(a0+1j*b0)/(np.sqrt(2*np.pi*hbar*(1+x0))*np.exp(1j*np.pi/4))
        estimate=(ratio-1)/(1j*hbar)
        print('x0',x0,'hbar',hbar,'estimate',estimate,'target',target,'error',abs(estimate-target))
