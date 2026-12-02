"""Increasing the training dimension, with a fixed 16-level target and 32 controls."""
import numpy as np
from quartic import fit,calc,validate,M

w=1.
a=np.load('w1.0.npz'); c,V,ev=(a[k] for k in ('c','V','ev'))
for N in (192,256,384,512):
    ref=np.pad(V,((0,N-len(V)),(0,0)))
    old=c.copy(); c,V,ev,J,initial,it=fit(N,w,c,ref)
    overlap=np.min(abs(np.sum(ref.conj()*V,axis=0))**2)
    print('Nfit',N,'initial',initial,'final',max(abs(calc(N,w,c,V)[0])),'iterations',it,'coeff norm',np.linalg.norm(c),'coeff change',np.linalg.norm(c-old),'overlap',overlap,'N768',validate(768,w,c,V,ev),flush=True)
    np.savez(f'adaptive{N}.npz',c=c,V=V,ev=ev,J=J)
