import numpy as np
from scipy.optimize import root
from math import expm1,sqrt
from scipy import __version__ as sv
# cycle q_i=X_i+Y_i, two equal coordinates by reversibility
for name,a,f,phi in [('wedge',.5,lambda x:x+x*x/2,lambda x:x*x/2+x**3/6),('exponential',.5,expm1,lambda x:expm1(x)-x)]:
    for e in [.01,.005,.0025,.00125]:
        k=.5-e;lam=3**.25*a/2;d=sqrt(3)*e;Hs=4*d**3/(27*lam**2)
        def eq(w):
            A,B=e*w;mid=(A+B)/2
            return np.array([2*f(mid)-k*f(A),f(mid)+(1-k)*f(B)])/e
        sol=root(eq,[8/(3*a),-4/(3*a)],tol=1e-10); A,B=e*sol.x; assert np.linalg.norm(sol.x)>.1 and np.linalg.norm(eq(sol.x))<1e-10,(sol.x,sol.message)
        Q=np.array([A,B,B]);action=sum(2*phi((x+y)/2)-k*phi(x) for x,y in zip(Q,np.roll(Q,-1)))
        print(name,e,'A/e,B/e',sol.x,'action/e^3',action/e**3,'ratio abs',abs(action)/Hs,'res',np.linalg.norm(eq(sol.x)))
print(np.__version__,sv)
