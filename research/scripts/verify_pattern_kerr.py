import numpy as np
import scipy
from scipy.special import roots_laguerre, roots_hermite, eval_laguerre, eval_hermite, gammaln
from math import factorial

# h=1 by scaling x/sqrt(h), t=2u
for N in (64,128,192):
    u,w=roots_laguerre(N)
    x,wx=roots_hermite(N)
    # f_m(x) = 2 int exp(-u) L_m(2u) cos(2 sqrt(u) x) du
    F=2*np.cos(2*x[:,None]*np.sqrt(u)[None,:]) @ (w[:,None]*np.stack([eval_laguerre(m,2*u) for m in range(9)],axis=1))
    H=np.stack([eval_hermite(n,x)/np.sqrt(np.sqrt(np.pi)*2**n*factorial(n)) for n in range(13)],axis=1)
    M=(wx[:,None]*H**2).T@F
    target=np.eye(13,9)
    err=np.max(abs(M-target))
    print('quadrature',N,'max biorthogonality error',err,flush=True)
    if N==192: assert err<1e-10
# independent Fock sum for moments of Kerr state
h=.4;theta=np.arccos(.6)
for b in (.12,np.pi/3,np.pi/np.sqrt(2)):
    for r in (1.,4.,8.,12.):
        n=np.arange(600)
        coeff=np.exp(-r*r/2+n*np.log(r)-gammaln(n+1)/2-1j*(theta*(n+.5)+b*(n+.5)**2))
        assert abs(np.vdot(coeff,coeff).real-1)<1e-11
        a=np.vdot(coeff[:-1],np.sqrt(n[1:])*coeff[1:])
        var=h*(2*np.sum(n*abs(coeff)**2)+1-2*abs(a)**2)
        expected=h*(1+2*r*r*(-np.expm1(-4*r*r*np.sin(b)**2)))
        assert abs(var-expected)<1e-9
        for k in (1,2,3,6):
            num=np.vdot(coeff[:-k],np.exp((gammaln(n[k:]+1)-gammaln(n[k:]-k+1))/2)*coeff[k:])/r**k
            ref=np.exp(-1j*k*theta-1j*b*k*(k+1)+r*r*(np.exp(-2j*b*k)-1))
            assert abs(num-ref)<1e-10
        print('b',b,'r',r,'variance',var, 'scaled |a|',abs(a)/r,flush=True)
print('versions',np.__version__,scipy.__version__)
