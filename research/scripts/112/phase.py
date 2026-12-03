import numpy as np
import scipy
from scipy.linalg import solve, null_space, eigvalsh
import sys
KS=[.804725446277794,.721016128065553,.647356321036747,.584791177298598,.532152919285599,.487794620108218,.450173079046931]
TW=2*np.pi

def profile(q,K,N=128):
    base=np.arange(q)/q; one=np.ones(q); Z=null_space(one[None,:]); H0=2*np.eye(q)-np.roll(np.eye(q),1,axis=0)-np.roll(np.eye(q),-1,axis=0)
    v=np.zeros(q-1)
    def calc(t,k,v):
        x=base+t/q+Z@v
        du=np.roll(Z@v,-1)-Z@v
        g=H0@(Z@v)+k/TW*np.sin(TW*x)
        W=np.sum((1/q+du)**2/2+k/TW**2*(1-np.cos(TW*x)))
        H=H0+np.diag(k*np.cos(TW*x))
        return W,g,H
    def root(t,k,v):
        for i in range(60):
            W,g,H=calc(t,k,v); f=Z.T@g; err=np.max(abs(f))
            if err<3e-15:return v
            step=solve(Z.T@H@Z,-f,assume_a='sym')
            for j in range(25):
                w=v+step*2.**(-j)
                if np.max(abs(Z.T@calc(t,k,w)[1]))<err:break
            else:raise RuntimeError(('damping',q,k,t,err))
            v=w
        raise RuntimeError(('iterations',q,k,t))
    for k in np.linspace(0,K,101):v=root(0,k,v)
    W=[]; F=[]; E=[]; R=[]
    for t in np.arange(N)/N:
        v=root(t,K,v);w,g,H=calc(t,K,v);W.append(w);F.append(np.mean(g));E.append(eigvalsh(Z.T@H@Z)[0]);R.append(max(abs(Z.T@g)))
    W=np.array(W);F=np.array(F);c=np.fft.rfft(W-W.mean())/N*2;cf=np.fft.rfft(F)/N*2
    err=np.max(abs(cf[1:9]-1j*TW*np.arange(1,9)*c[1:9]))
    return W.mean(),c[1:9],W[0]-W[N//2],min(E),max(R),err
if __name__=='__main__':
 print(np.__version__,scipy.__version__)
 for m,K in enumerate(KS,4):
    for q in [m-1,m,m+1,m+2,m+3,m+4,m+5,m+6,32]:
        try:
            A,c,gap,e,r,err=profile(q,K,int(sys.argv[1]) if len(sys.argv)>1 else 128)
            print(m,q,format(A,'.17g'),*[format(x.real,'.17g') for x in c[:4]],gap,e,r,err,max(abs(c.imag)),flush=True)
        except Exception as e:print('FAIL',m,q,repr(e),flush=True)
