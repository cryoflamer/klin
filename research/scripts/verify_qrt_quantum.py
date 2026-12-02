import sympy as s
import numpy as np
import scipy
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import cumulative_trapezoid
from scipy.fft import fft,ifft,fftfreq
p,q,al,be,ga,de,et,ze,h=s.symbols('p q alpha beta gamma delta eta zeta h',real=True)
I=al*p*p*q*q+be*p*p*q+ga*p*q*q+de*p*p+et*p*q+ze*q*q
A=-(ga*q*q+et*q)/(al*q*q+be*q+de)
B=-(be*p*p+et*p)/(al*p*p+ga*p+ze)
assert s.cancel(I.subs(p,A-p)-I)==0
assert s.cancel(I.subs(q,B-q)-I)==0
# Weyl differential expression in p representation; completing square after gauge
ap=al*p*p+ga*p+ze; lp=be*p*p+et*p
assert s.cancel(2*ap*B/2+lp)==0
assert s.cancel(ap*(B/2)**2+lp*B/2+lp**2/(4*ap))==0
print('Classical and gauge identities verified')
# p coordinate: H_g=-h^2 d(a d)+v. Grid discretization with midpoint fluxes.
# A,B rational derivatives integrated analytically; constants set to zero.
alpha=1.;beta=.5;gamma=-1/3;delta=1.25;eta=-2.;zeta=1.;hb=.4

def potential(x,den1,den0,num2,num1):
    # derivative -(num2*x*x+num1*x)/(x*x+den1*x+den0)
    u=-(num1-num2*den1);v=num2*den0
    w=np.sqrt(den0-den1**2/4)
    return -num2*x+u/2*np.log((x*x+den1*x+den0)/den0)+(v-u*den1/2)/w*(np.arctan((x+den1/2)/w)-np.arctan(den1/(2*w)))

def run(N):
    L=24.;dp=2*L/N;p=(np.arange(N)-N//2)*dp
    a=lambda x:x*x+gamma*x+zeta
    l=beta*p*p+eta*p
    v=delta*p*p-l*l/(4*a(p))-hb*hb/2
    # Dirichlet at endpoints of interval; work on internal grid points
    ap=a(p[1:-1]+dp/2);am=a(p[1:-1]-dp/2)
    E,psi=eigh_tridiagonal(hb*hb*(ap+am)/dp**2+v[1:-1],-hb*hb*ap[:-1]/dp**2,select='i',select_range=(0,5))
    psi=np.pad(psi,((1,1),(0,0)))/np.sqrt(dp)
    q=hb*2*np.pi*fftfreq(N,dp)
    VA=potential(q,beta,delta,gamma,eta);VB=potential(p,gamma,zeta,beta,eta)
    W=np.exp(1j*VB/(2*hb))[:,None]
    chi=W*psi
    # q=-i h d_p, Fourier multiplier; parity (periodic grid)
    out=np.exp(1j*VB/hb)[:,None]*ifft(np.exp(1j*VA/hb)[:,None]*fft(chi,axis=0),axis=0)[(-np.arange(N))%N]
    ev=np.sum(chi.conj()*out,axis=0)*dp
    err=np.sqrt(np.sum(abs(out-chi*ev)**2,axis=0)*dp)
    print(N,'E',E,'phases',np.angle(ev),'max residual',max(err),'max modulus error',max(abs(abs(ev)-1)),flush=True)
    return E,ev,err
if __name__=='__main__':
    run(4096);run(8192);print(s.__version__,np.__version__,scipy.__version__)
