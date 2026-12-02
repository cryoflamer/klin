"""Smooth change of a classical jet invisible to a fixed finite quantum grid."""
from fractions import Fraction as R
import numpy as np
from scipy.special import expit
from scipy.linalg import schur
import sys, scipy

N = 95
j = np.arange(-(N//2),N//2+1)
p, q = .6*j/N, .9*j/N
hb = .54/(2*np.pi*N)
x = np.sqrt(1+2*p)-1
r = .5*min(np.min(abs(q[q!=0])),np.min(abs(x[x!=0])))
# Exact low jet: h1=-.99; same H4,H8 as wedge.
h=[R(1),R(-99,100),R(1),R(-1),R(1),R(-1),R(1)]
D,S,E=R(5),R(-33,10),R(333,10000)
h[5]+=E*S/(S*S+D*D);h[6]+=E*D/(S*S+D*D)
a,b,c,d,e,g=h[1:]
assert b==1
assert (2*a*a*b*d-4*a*b*b*c+20*a*b*e+2*b**4-12*b*b*d-33*b*c*c+30*b*g-30*d*d)/(6*b)==R(-25,6)
v=[R(1)]
for i in range(1,7):v.append(-sum(h[j]*v[i-j] for j in range(1,i+1)))
coef=[R(0),R(0)]+[v[i]/((i+1)*(i+2)) for i in range(7)]
coef[2]-=R(1,2);coef[3]-=R(1,6)
coef=np.array([float(z) for z in coef]);assert not np.any(coef[:3])

def perturb(t):
    t=np.asarray(t);s=2*np.abs(t)/r-1
    C=np.where(s<=0,1.,0.);Cp=np.zeros_like(t);Cpp=np.zeros_like(t)
    mask=(s>0)&(s<1);z=s[mask]
    ell=1/(1-z)-1/z;L1=1/(1-z)**2+1/z**2;L2=2/(1-z)**3-2/z**3
    c=expit(-ell);c1=-c*(1-c)*L1;c2=c*(1-c)*((1-2*c)*L1**2-L2)
    C[mask]=c;Cp[mask]=c1*2*np.sign(t[mask])/r;Cpp[mask]=c2*4/r**2
    P=np.polynomial.polynomial.polyval(t,coef)
    P1=np.polynomial.polynomial.polyval(t,np.polynomial.polynomial.polyder(coef))
    P2=np.polynomial.polynomial.polyval(t,np.polynomial.polynomial.polyder(coef,2))
    return C*P,Cp*P+C*P1,Cpp*P+2*Cp*P1+C*P2

Phi=lambda t:t*t/2+t**3/6
assert np.all(perturb(q)[0]==0)
assert np.all(perturb(x)[0]==0) and np.all(perturb(x)[1]==0)
F=np.exp(2j*np.pi*np.outer(j,j)/N)/np.sqrt(N)
def U(a,b):return np.exp(2j*b/hb)[:,None]*((F*np.exp(1j*a/hb))@F.conj().T)[::-1,:]
U0=U(Phi(q),p*x-Phi(x));U1=U(Phi(q)+perturb(q)[0],p*x-Phi(x)-perturb(x)[0]);assert np.array_equal(U0,U1)
grid=np.linspace(-r,r,10001);margin=np.min(1+grid+perturb(grid)[2]);assert margin>0
print(sys.version, np.__version__,scipy.__version__)
print('r',r,'min sampled f prime',margin,'max matrix difference',np.max(abs(U1-U0)), 'h1',h[1], 'h5',h[5], 'h6',h[6])
