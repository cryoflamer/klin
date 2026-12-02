"""Reproduce symbolic and numerical checks in research/39."""
import sympy as s
import numpy as np
import scipy
from scipy.linalg import eigh_tridiagonal
from scipy.interpolate import CubicSpline
x,y,h,m,l=s.symbols('x y h m l',real=True)
a=1+l*x*x
D=m/l*s.log(a)
assert s.simplify(s.diff(D,x)-2*m*x/a)==0
def Lratio(x,y):
    a=1+l*x*x
    phase=m*x/a-y
    return s.expand(a*phase**2-s.I*h*(s.diff(a,x)*phase+a*s.diff(phase,x))+x*x-m*m*x*x/a)
assert s.simplify(Lratio(x,y)-Lratio(y,x))==0
print(s.factor(Lratio(x,y)),'kernel identity verified')
z,c,X,Y=s.symbols('z c X Y')
a,b=z*X,z*Y
for _ in range(4):
    a,b=b,s.series(-a+c*b*b,z,0,4).removeO().expand()
assert s.expand(a-z*X+2*c*c*z**3*X*X*Y)==0
assert s.expand(b-z*Y-2*c*c*z**3*X*Y*Y)==0
print('classical return:',a,b)
def check(N,lam=.3,mu=.6,h=.5):
    u=np.linspace(-5,5,N);du=u[1]-u[0]
    x=np.sinh(np.sqrt(lam)*u)/np.sqrt(lam)
    a=1+lam*x*x
    V=x*x-mu*mu*x*x/a+h*h*lam/4*(1+1/a)
    d=2*h*h/du**2+V[1:-1];off=np.full(N-3,-h*h/du**2)
    E,v=eigh_tridiagonal(d,off,select='i',select_range=(0,5))
    xx=np.linspace(-12,12,2401)
    uu=np.arcsinh(np.sqrt(lam)*xx)/np.sqrt(lam)
    aa=1+lam*xx**2
    psi=CubicSpline(u,np.pad(v,((1,1),(0,0)))/np.sqrt(du))(uu)/aa[:,None]**.25
    W=np.exp(1j*mu*np.log1p(lam*xx**2)/(2*lam*h))
    out=W[:,None]*(np.exp(-1j*np.outer(xx,xx)/h)@(W[:,None]*psi))*(xx[1]-xx[0])/np.sqrt(2*np.pi*h)
    eig=np.sum(psi.conj()*out,axis=0)*(xx[1]-xx[0])
    err=np.sqrt(np.sum(abs(out-psi*eig)**2,axis=0)*(xx[1]-xx[0]))
    print(N,'E',E,'phase',np.angle(eig),'abs error',np.max(abs(abs(eig)-1)),'residual',err)
    return E,eig,err
check(8001)
check(16001)
print('versions',s.__version__,np.__version__,scipy.__version__)
