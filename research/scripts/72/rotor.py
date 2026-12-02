import numpy as np
from scipy.linalg import eigh
import scipy
# dimensionless rotor: eta(-i d/dtheta-flux)^2+cos6theta-4rho sin3theta
# Fourier matrix convention exp(i m theta). flux=0 control, not fixed by wedge.
def eig(rho,eta=.04,M=90,flux=0):
    m=np.arange(-M,M+1);H=np.diag(eta*(m-flux)**2).astype(complex)
    for j,coef in [(6,.5),(3,2j*rho)]:
        H+=np.diag(np.full(len(m)-j,coef),-j)+np.diag(np.full(len(m)-j,np.conj(coef)),j)
    return eigh(H,subset_by_index=(0,11),eigvals_only=True)
for eta in [.04,.01]:
 for rho in [0,.025,.1,.25,.5,.9,1.,1.2,1.5]:
    a=eig(rho,eta);b=eig(rho,eta,180);print(eta,rho,np.round(b[:9],9),'split3',np.ptp(b[:3]),'gap3',b[3]-b[2],'width6',np.ptp(b[:6]),'gap6',b[6]-b[5],'err',max(abs(a-b)))
print(np.__version__,scipy.__version__)
