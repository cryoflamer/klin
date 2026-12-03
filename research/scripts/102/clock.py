import numpy as np
import scipy
from scipy.integrate import quad
c=1.; mu=2.; alpha=.8; Om=c*np.sqrt(mu**2-alpha**2)

def test(m,S,v):
    A2=S*c*c*alpha/Om
    gamma=1/np.sqrt(1-v*v/c**2)
    omega=gamma*Om; k=gamma*Om*v/c**2
    me=m-alpha*A2/c**2
    assert me>0
    def integrals(y):
        rho=A2*np.exp(-2*alpha*gamma*abs(y))
        b=-alpha*gamma*np.sign(y)
        ds=b+1j*k; dt=-v*b-1j*omega
        return np.array([rho*(abs(dt)**2/c**2+abs(ds)**2+mu**2)/2,
                         -rho*np.real(np.conj(dt)*ds)/c**2,
                         -rho*np.imag(dt)/c**2,
                         rho*(abs(dt)**2/c**2+abs(ds)**2-mu**2)/2])
    obs=np.array([sum(quad(lambda y:integrals(y)[i],a,b,epsabs=2e-12,epsrel=2e-12)[0] for a,b in [(-np.inf,0),(0,np.inf)]) for i in range(4)])
    E=obs[0]+gamma*me*c*c; P=obs[1]+gamma*me*v
    E0=m*c*c+Om*S; hp=P/k; he=E/omega
    jump=-2*alpha*gamma
    # Distributional coefficient from c^-2 phi_tt-phi_ss.
    delta=(v*v/c**2-1)*jump
    # Check smooth equation at y>0 and y<0 using exact derivatives.
    residual=max(abs(((-v*b-1j*omega)**2/c**2-(b+1j*k)**2+mu**2)) for b in [-alpha*gamma,alpha*gamma])
    err=max(abs(E-gamma*E0),abs(P-gamma*E0*v/c**2),abs(obs[2]-S),abs(delta-2*alpha/gamma),residual)
    print(f'{m:5.2f} {S:4.2f} {v:5.2f} {hp:.12f} {he:.12f} {(P-gamma*m*v)/k:.12f} {me:.9f} {err:.3e}')
    return err
print(np.__version__,scipy.__version__,'Omega',Om)
print('m S v P/k E/w cloud ratio effective particle mass max error')
err=[]
for m in [.5,1.,2.,5.,10.]:
 for S in [.1,.3,.8]:
  for v in [.15,.6,-.8]:err.append(test(m,S,v))
print('max',max(err),'cases',len(err))
