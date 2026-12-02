import numpy as np
from math import sqrt, expm1, log1p, sin, asin, pi
from scipy.integrate import quad
from scipy.optimize import brentq
import scipy
L=3**(-.25); frac=.8; E=3*frac**2-2*frac**3
r=lambda t:brentq(lambda r:3*r*r+2*r**3*np.cos(3*t)-E,0,1)
area=quad(lambda t:r(t)**2/2,0,2*pi,epsabs=1e-12)[0]
print('reference interior scaled area',area,'fraction sep',area/(3*sqrt(3)/4))
for name,a,f,inv in [('quadratic .25',.25,lambda x:x+.25*x*x,lambda p:2*p/(1+sqrt(1+p))),('wedge',.5,lambda x:x+.5*x*x,lambda p:2*p/(1+sqrt(1+2*p))),('quadratic 1',1,lambda x:x+x*x,lambda p:2*p/(1+sqrt(1+4*p))),('exponential',.5,expm1,log1p)]:
    for e in [.01,.005,.0025,.00125]:
        k=.5-e;lam=3**.25*a/2;rr=2*sqrt(3)*e/(3*lam);q=-frac*rr;p=0.;P=L*q;Y=p/L;N=40000;pts=np.empty((N,2))
        for i in range(N):
            for j in range(3):
                X=inv(P);U=k*f(X+Y)-P;Y=inv(U)-X-Y;P=U
            pts[i]=P/L/rr,Y*L/rr
        def poly(pts):
            theta=np.arctan2(pts[:,1],pts[:,0]);ix=np.argsort(theta);xy=pts[ix];A=abs(np.sum(xy[:,0]*np.roll(xy[:,1],-1)-xy[:,1]*np.roll(xy[:,0],-1)))/2;gap=np.max(np.diff(np.r_[theta[ix],theta[ix][0]+2*pi]));return A,gap
        A,gap=poly(pts);Ah,_=poly(pts[:N//2]);print(name,e,'area/e²',A*rr**2/e**2,'ratio',A/area,'maxgap',gap,'half diff',abs(A-Ah)/A,flush=True)
print(np.__version__,scipy.__version__)
