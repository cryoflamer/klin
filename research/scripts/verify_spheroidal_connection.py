"""Check McMillan spheroidal parameters and connection phase numerically.
Also check the exact cylinder spectral interpolation at integer momenta.
"""
import numpy as np
import sympy as s
import scipy
from scipy.integrate import solve_ivp
from scipy.special import gamma
from scipy.linalg import eigh_tridiagonal
from scipy.interpolate import CubicSpline
x,z,l,h,m,E=s.symbols('x z l h m E', real=True)
nu=m/(h*l); C=1/(h*l); L=-(1+m*m+l*E)/(h*l)**2
assert s.simplify(L+C*C*(1-z*z)+nu*nu/(1-z*z)-(-z*z+m*m*z*z/(1-z*z)-l*E)/(h*l)**2)==0
# sample arbitrary phases, cardinal values exact mathematically
ns=np.arange(-20,21); cs=np.sin(ns*ns+0.3)*np.pi; cs[20]=0
V=np.sinc(ns[:,None]-ns[None,:])**2@cs
assert np.max(abs(np.exp(1j*V)-np.exp(1j*cs)))<1e-14
print('spheroidal identity and cardinal test passed')
l=.3;h=.5;m=.6;nu=m/(h*l);kap=1/(h*np.sqrt(l));a=1/np.sqrt(l)
# E and reference phases by independent Liouville finite differences/quadrature
u=np.linspace(-5,5,32001);du=u[1]-u[0];xx=np.sinh(np.sqrt(l)*u)/np.sqrt(l);aa=1+l*xx*xx
V=xx*xx-m*m*xx*xx/aa+h*h*l/4*(1+1/aa)
Es,v=eigh_tridiagonal(2*h*h/du**2+V[1:-1],np.full(len(u)-3,-h*h/du**2),select='i',select_range=(0,1))
xx=np.linspace(-12,12,2401);uu=np.arcsinh(np.sqrt(l)*xx)/np.sqrt(l);aa=1+l*xx*xx
psi=CubicSpline(u,np.pad(v,((1,1),(0,0)))/np.sqrt(du))(uu)/aa[:,None]**.25
W=np.exp(1j*m*np.log1p(l*xx*xx)/(2*l*h))
out=W[:,None]*(np.exp(-1j*np.outer(xx,xx)/h)@(W[:,None]*psi))*(xx[1]-xx[0])/np.sqrt(2*np.pi*h)
ref=np.sum(psi.conj()*out,axis=0)*(xx[1]-xx[0])
for n,energy in enumerate(Es):
    # asymptotic psi(x)=C exp(-kap*x)/x * sum g_j/x^j, g0=1
    g=[1.]
    def at(j): return g[j] if 0<=j<len(g) else 0.
    for j in range(1,13):
        v=(energy*l+m*m+1+h*h*l*l*j*(j-1))*at(j-1)
        v+=(4*j-6)*h*h*kap*l*at(j-2)
        v+=(energy+1/l+2*h*h*l*(j-2)**2)*at(j-3)
        v+=2*h*h*kap*(j-3)*at(j-4)+h*h*(j-3)*(j-4)*at(j-5)
        g.append(-v/(2*kap*h*h*l*l*j))
    for X in (20.,30.):
        v=sum(c*X**(-i-1) for i,c in enumerate(g))
        der=-kap*v-sum((i+1)*c*X**(-i-2) for i,c in enumerate(g))
        def rhs(x,v):
            A=1+l*x*x
            return [v[1],-2*l*x/A*v[1]+(x*x-m*m*x*x/A-energy)/(h*h*A)*v[0]]
        sol=solve_ivp(rhs,(X,0),[v,der],rtol=2e-12,atol=1e-14)
        assert sol.success
        init=sol.y[:,-1]*np.exp(-kap*X)
        if n==0:init[1]=0
        else:init[0]=0
        # z=i*u, u=a(1-exp(-r)), eta=du/dr=a exp(-r)
        def rhsi(r,v):
            t=np.exp(-r);u=a*(1-t);eta=a*t;A=t*(2-t)
            return [v[1],-t/(2-t)*v[1]+(eta*eta/(h*h*A)*(energy+u*u)-m*m*eta*eta*u*u/(h*h*A*A))*v[0]]
        si=solve_ivp(rhsi,(0,24),[complex(init[0]),1j*a*init[1]],rtol=2e-12,atol=1e-14,dense_output=True)
        assert si.success
        for r in (12.,18.,24.):
            t=np.exp(-r);u=a*(1-t);eta=a*t;A=t*(2-t);psi,dp=si.sol(r)
            C2=A**(1+1j*nu/2)*(dp+1j*nu*l*u*eta/A*psi)/(2j*nu*l*u*eta)
            phase=gamma(1j*nu)*(2*h*l)**(1j*nu)/(np.sqrt(2*np.pi*h)*C2)
            print('n',n,'X',X,'r',r,'abs',abs(phase),'arg',np.angle(phase),'ref',np.angle(ref[n]),'error',abs(phase-ref[n]))
        assert abs(phase-ref[n])<2e-6
print('versions',s.__version__,np.__version__,scipy.__version__)
