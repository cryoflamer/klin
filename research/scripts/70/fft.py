import numpy as np
from scipy.special import eval_hermite,factorial
import scipy
c=(1-np.sqrt(7))/2; alpha=np.arccos(c)/2
A=1/np.tan(alpha); B=1/np.tan(2*alpha); C=1/(8*np.sin(alpha)**3*np.cos(alpha));u=np.sqrt(A/(4*C+B));L=np.sqrt(1/(4*C*u*np.sqrt(3)/2));b=9*np.sqrt(3)/128*(L/u)**2
print('alpha, b',np.rad2deg(alpha),b,'prediction',-4*b*np.arange(4)*(np.arange(4)+1),flush=True)
def calc(h,N,box=4.,extension=0):
    dx=2*box/N; x=np.arange(N)*dx-box; p=2*np.pi*h*np.fft.fftfreq(N,dx)
    K=np.exp(1j*(A*x-B*x**3/3)/h)[:,None]
    T=-2/3*p*np.sqrt(abs(p/C))+extension*np.where(p<0,abs(p)**1.5,0)
    D=np.exp(-1j*T/h)[:,None]
    v=(x-u)/(L*np.sqrt(h)); ga=np.exp(-v*v/2)*np.sqrt(dx)/(np.pi*h)**.25/np.sqrt(L)
    psi=np.column_stack([ga*eval_hermite(n,v)/np.sqrt(2**n*factorial(n)) for n in range(8)])
    assert np.max(abs(psi.conj().T@psi-np.eye(8)))<1e-10
    w=psi[:,:4].copy()
    for j in range(6):
        w=(K.conj()*np.fft.ifft(D*np.fft.fft(K*w,axis=0),axis=0))[(-np.arange(N))%N,:]
    M=psi.conj().T@w; d=np.sum(abs(w-psi[:,:4]*np.diag(M[:4]))**2,axis=0); M*=np.exp(-1j*np.angle(M[0,0]));return M,d
for h,N in [(1e-3,16384),(2.5e-4,32768),(6.25e-5,65536),(1.5625e-5,262144)]:
    M,d=calc(h,N); diag=np.diag(M[:4]); defect=np.sum(abs(M-np.eye(8,4)*diag)**2,axis=0) # projected offdiag only
    print(h,'phase/h',np.angle(diag)/h,'def/h^3', d/h**3,'offdiag/h^1.5',np.max(abs(M-np.eye(8,4)*diag))/h**1.5,flush=True)
    if h==6.25e-5:
        for n,box,ext in [(131072,4,0),(131072,5,0),(65536,4,1)]:
            M2,_=calc(h,n,box,ext);print('control',n,box,ext,np.max(abs(M-M2)),flush=True)
print(np.__version__,scipy.__version__)
