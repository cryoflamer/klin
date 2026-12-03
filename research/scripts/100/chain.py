import numpy as np
from scipy.linalg import eigh
import scipy
A=.4; C=3.; O=2.; h0=C*A*A/O

def omega(k,mb):
    return np.sqrt(O*O+4*C/mb*np.sin(k*A/2)**2)

def delta(k,mb):
    return (4*C/mb*np.sin(k*A/2)**2)/(omega(k,mb)+O)

def vg(k,mb):
    return C*A*np.sin(k*A)/(mb*omega(k,mb))

print('versions',np.__version__,scipy.__version__,'h0',h0)
N=256
L=2*np.eye(N)-np.roll(np.eye(N),1,axis=1)-np.roll(np.eye(N),-1,axis=1)
for mb in [.5,1.,2.,5.,10.]:
    vals=eigh(O*O*np.eye(N)+C/mb*L,eigvals_only=True)
    kvals=2*np.pi*np.fft.fftfreq(N,A)
    err=np.max(abs(np.sqrt(vals)-np.sort(omega(kvals,mb))))
    k1=2*np.pi/(N*A); D=(vals[1]-vals[0])/(np.sqrt(vals[1])+np.sqrt(vals[0]))/k1**2
    print('eigen',mb,'Dfit',D,'2mD',2*mb*D,'err',err)
    for k in [.05,.2,.8,1.6]:
        p=mb*vg(k,mb); e=p*p/(2*mb)
        print('ratios',mb,k,p/k,e/delta(k,mb))
# Exact time evolution of positive-frequency component of real harmonic chain.
# The initial real displacement and velocity are Re(w0), Re(-i Omega w0).
# Complex signal w is their positive-frequency representation (not quantum state).
N=4096; s=(np.arange(N)-N//2)*A; k=2*np.pi*np.fft.fftfreq(N,A); T=40.
for mb in [.5,2.,10.]:
    for k0 in [.2,.8]:
        weights=np.exp(-.5*((k-k0)/.025)**2); wh=np.sqrt(weights)*np.exp(-1j*k*N*A/2)
        w=np.fft.ifft(wh); wt=np.fft.ifft(wh*np.exp(-1j*omega(k,mb)*T))
        centroid=lambda w: np.sum(s*abs(w)**2)/np.sum(abs(w)**2)
        measured=(centroid(wt)-centroid(w))/T
        predicted=np.dot(weights,vg(k,mb))/weights.sum()
        meanK=np.dot(weights,k)/weights.sum()
        print('packet',mb,k0,'v',measured,'prediction',predicted,'err',abs(measured-predicted),'m v/k',mb*measured/meanK,'normerr',abs(np.sum(abs(wt)**2)/np.sum(abs(w)**2)-1))
# Same boundary, different test-particle masses, no adjustment of boundary.
for m in [.5,1.,2.,5.,10.]:
    print('fixed boundary',m,'limit',m*C*A*A/(2.*O))
