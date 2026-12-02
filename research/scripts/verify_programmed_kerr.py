"""Three-quadrature Kerr decomposition; finite Hermite numerical diagnostic."""
import sympy as s
import numpy as np
import scipy
from scipy.linalg import eigh
from math import factorial
from collections import defaultdict
n=s.symbols('n', integer=True, nonnegative=True)
# Formal ladder paths, non-normalized Bargmann basis; h=1 by homogeneity.
def power(c,deg):
    v={0:s.Integer(1)}
    for _ in range(deg):
        w=defaultdict(lambda:0)
        for j,x in v.items():
            w[j-1]+=x*c*(n+j)
            w[j+1]+=x*s.conjugate(c)
        v=w
    return v
for deg in (2,4):
    terms=defaultdict(lambda:0)
    for j in range(3):
        c=(s.cos(s.pi*j/3)-s.I*s.sin(s.pi*j/3))/s.sqrt(2)
        for offset,x in power(c,deg).items():terms[offset]+=x
    target=3*(n+s.Rational(1,2)) if deg==2 else s.Rational(9,2)*(n+s.Rational(1,2))**2+s.Rational(9,8)
    for offset,x in terms.items():assert s.simplify(x-(target if offset==0 else 0))==0
print('Exact ladder identities pass; SymPy',s.__version__,flush=True)
# Numerical calculation in two finite Hermite bases; not a spectral proof.
h=.4;omega=np.arccos(.6);beta=.3;T=1.;states=6
for dim in (96,192):
    p=np.diag(np.sqrt(h*np.arange(1,dim)/2),1);p=p+p.T
    vals,V=eigh(p)
    energies=omega*h*(np.arange(states)+.5)+beta*h*h*(np.arange(states)+.5)**2+beta*h*h/4
    init=np.eye(dim,dtype=complex)[:,:states]
    exact=init*np.exp(-1j*T*energies/h)
    frames=[np.exp(-1j*np.pi*j/3*(np.arange(dim)+.5)) for j in range(3)]
    def run(N,symmetric):
        dt=T/N
        full=np.exp(-1j*dt*(omega/3*vals**2+2*beta/9*vals**4)/h)
        half=np.exp(-.5j*dt*(omega/3*vals**2+2*beta/9*vals**4)/h)
        def kick(v,j,phase):
            r=frames[j][:,None]
            return r.conj()*(V@(phase[:,None]*(V.T@(r*v))))
        v=init.copy()
        seq=[(0,half),(1,half),(2,full),(1,half),(0,half)] if symmetric else [(0,full),(1,full),(2,full)]
        for _ in range(N):
            for j,phase in seq:v=kick(v,j,phase)
        return np.linalg.norm(v-exact,axis=0)
    for N in (8,16,32,64,128):
        a,b=run(N,False),run(N,True)
        print(dim,N,'Lie max',max(a),'Strang max',max(b),'Strang n0',b[0],flush=True)
print('NumPy',np.__version__,'SciPy',scipy.__version__)
