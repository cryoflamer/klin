"""Test b^3 compensated basis in identical DVR dimensions."""
import numpy as np
import quartic as q
import scipy
w=(8+np.sqrt(201))/16
C=7081/3456-275*np.sqrt(201)/9216

def model(N,w,c):
    W,F,v,rot,D=q.grid(N)
    x2=np.sqrt(np.maximum(0,(q.B/2-v)/(2*q.B/3)))
    L=w*v+(275/384)*q.B*q.B*x2+q.B**3*(503/6048*x2**4+C*x2**2)+F@c[:q.M]
    R=(1-w)*v+F@c[q.M:]
    return (W*np.exp(1j*L))@W.T @ ((D*rot.conj())[:,None]*((W*np.exp(1j*R))@W.T)*rot)
q.model=model
if __name__=='__main__':
    import sys
    for M in map(int,sys.argv[1:] or ['32','48']):
        q.M=M;q.grid.cache_clear()
        c,V,ev,J,initial,it=q.fit(256,w)
        print('M',M,'N256',initial,it,'norm',np.linalg.norm(c),flush=True)
        ref=np.pad(V,((0,512-len(V)),(0,0))); old=c.copy()
        c,V,ev,J,initial,it=q.fit(512,w,c,ref)
        print('M',M,'N512',initial,it,'norm',np.linalg.norm(c),'cond',np.linalg.cond(J),'delta',np.linalg.norm(c-old),flush=True)
        print('M',M,'N768',q.validate(768,w,c,V,ev),flush=True)
        np.savez(f'third{M}.npz',c=c,V=V,ev=ev,J=J)
    print('versions',np.__version__,scipy.__version__)
