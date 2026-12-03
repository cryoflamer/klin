"""Independent 80-digit test, no research-152 coefficients required."""
import numpy as np
import mpmath as mp
from phase_jet import cheb_partials, commutator_jet
from numpy.polynomial import chebyshev as ch
mp.mp.dps=80
R=1.05
rng=np.random.default_rng(154)
# Reversible polynomials, strong negative mixed derivative, small perturbations.
def sym(c):
    return (c+(-1.)**(np.arange(len(c))[:,None]+np.arange(len(c)))*c.T)/2

def make():
    c=sym(rng.normal(size=(7,7))*.00004);c[1,1]=-1.3;c[2,0]=c[0,2]=.12
    return [c,sym(rng.normal(size=(7,7))*.002),sym(rng.normal(size=(7,7))*.0004)]
A,B=make(),make()
J=[tuple(cheb_partials(c,R) for c in P) for P in (A,B)]
# Independent monomial conversion, exact float inputs converted to mp.
def to_mp(c):
    # Convert coefficient floats exactly; evaluate independent monomial derivatives.
    return [(i,j,mp.mpf(float(c[i,j]))) for i,j in np.ndindex(c.shape) if c[i,j]]
M=[[to_mp(c) for c in P] for P in (A,B)]
# Precompute exact Chebyshev monomials to make mp evaluations cheap.
T=[[mp.mpf(1)],[mp.mpf(0),mp.mpf(1)]]
for k in range(2,7):
    t=[mp.mpf(0)]*(k+1)
    for i,v in enumerate(T[-1]):t[i+1]+=2*v
    for i,v in enumerate(T[-2]):t[i]-=v
    T.append(t)
RR=mp.mpf(R)
def poly(k,x,d):
    return sum(T[k][i]*mp.factorial(i)/mp.factorial(i-d)*(x/RR)**(i-d)/RR**d for i in range(d,k+1))
def value(P,e,x,z,i,j):
    u=[poly(k,x,i) for k in range(7)];v=[poly(k,z,j) for k in range(7)]
    return sum(w*sum(c*u[a]*v[b] for a,b,c in Q) for w,Q in zip((1,e,e**2/2),P))
def forward(P,e,x,p):
    z=mp.findroot(lambda z:value(P,e,x,z,1,0)+p, (mp.mpf('-.5'),mp.mpf('.5')))
    return z,value(P,e,x,z,0,1),(float(x),float(z))
def both(e,x,p):
    y,q,a=forward(M[0],e,x,p);z,r,b=forward(M[1],e,y,q)
    Y,Q,c=forward(M[1],e,x,p);Z,S,d=forward(M[0],e,Y,Q)
    return mp.matrix([z-Z,r-S]),(a,b,c,d)
err1=[];err2=[];norm1=[];norm2=[]
for x,p in [(-.3,-.2),(-.1,.2),(.15,-.1),(.3,.25),(0.,0.)]:
    x,p=mp.mpf(x),mp.mpf(p);g,data=both(mp.mpf(0),x,p)
    jet=commutator_jet(*J,data);h=mp.mpf('1e-20');gp,_=both(h,x,p);gm,_=both(-h,x,p)
    d1=np.array(list((gp-gm)/(2*h)),float);d2=np.array(list((gp+gm-2*g)/h**2),float)
    err1.extend(jet[:2]-d1);err2.extend(jet[2:]-d2);norm1.extend(d1);norm2.extend(d2)
for i,(err,ref) in enumerate(((err1,norm1),(err2,norm2)),1):
    rel=np.linalg.norm(err)/np.linalg.norm(ref);print('order',i,'abs',np.linalg.norm(err),'relative',rel,'reference',np.linalg.norm(ref));assert rel<1e-10
# Exact cancellation for equal generating functions and equal jets.
a,b,c,d=data
# For identical maps, both orders share the same base branch data.
assert np.array_equal(commutator_jet(J[0],J[0],(a,b,a,b)),np.zeros(4))
print('PASS')
