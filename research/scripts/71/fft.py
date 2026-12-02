import numpy as np
from asym import jet,pars
from scipy.special import eval_hermite, factorial

def calc(delta,h,N,box=4.,extension=0):
    a,b,u,P,S,c,e=jet(delta);l,m=S[0,0],S[1,0];dx=2*box/N;x=np.arange(N)*dx-box;p=2*np.pi*h*np.fft.fftfreq(N,dx)
    v=(x-u)/(l*np.sqrt(h));ga=np.exp(-v*v/2+1j*(P*(x-u)+m/l*(x-u)**2/2)/h)*np.sqrt(dx)/(np.pi*h)**.25/np.sqrt(l)
    psi=np.column_stack([ga*eval_hermite(n,v)/np.sqrt(2**n*factorial(n)) for n in range(7)])
    assert np.max(abs(psi.conj().T@psi-np.eye(7)))<1e-10
    w=psi[:,:2].copy()
    for _ in range(3):
        for j,ang in enumerate([a,b]):
            A,B,C=pars(ang);K=np.exp(1j*(A*x-B*x**3/3)/h)[:,None];T=2*(2*j-1)/3*p*np.sqrt(abs(p/C))+extension*np.where(p/C<0,abs(p)**1.5,0);D=np.exp(-1j*T/h)[:,None]
            w=K.conj()*np.fft.ifft(D*np.fft.fft(K*w,axis=0),axis=0)
    M=psi.conj().T@w;d=np.sum(abs(w-psi[:,:2]*np.diag(M[:2]))**2,axis=0); M*=np.exp(-1j*np.angle(M[0,0]));return M,d
if __name__=='__main__':
    for delta in [0,.01,.02]:
        *_,a,b=jet(delta);print('delta',delta,'prediction',12*(a*a+b*b),48*(a*a+b*b),'coupling',np.sqrt(12)*(a+1j*b))
        for h,N in [(1e-3,16384),(2.5e-4,32768),(6.25e-5,65536),(1.5625e-5,262144)]:
            M,d=calc(delta,h,N);print(h,'def/h',d/h,'def/h^3',d/h**3,'iM30/sqrt(h)',1j*M[3,0]/np.sqrt(h),'iM10/sqrt(h)',1j*M[1,0]/np.sqrt(h))
        if delta==.01:
            h=6.25e-5;M,d=calc(delta,h,65536)
            for n,box,ext in [(131072,4,0),(131072,5,0),(65536,4,1)]:
                mm,dd=calc(delta,h,n,box,ext);print('control',n,box,ext,np.max(abs(M-mm)),np.max(abs(d-dd)))
