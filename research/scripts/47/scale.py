"""Grow number of prescribed phases; check independent N=768 basis."""
import numpy as np
import quartic as q
for M in (24,32,48):
    q.M=M; q.grid.cache_clear()
    c=np.zeros(2*M); ref=None
    try:
        c,V,ev,J,initial,it=q.fit(256,1.,c,ref)
        print('M',M,'N256 initial',initial,'it',it,'cond',np.linalg.cond(J),'norm',np.linalg.norm(c),'N768',q.validate(768,1.,c,V,ev),flush=True)
        ref=np.pad(V,((0,512-len(V)),(0,0))); old=c.copy()
        c,V,ev,J,initial,it=q.fit(512,1.,c,ref)
        print('M',M,'N512 initial',initial,'it',it,'cond',np.linalg.cond(J),'norm',np.linalg.norm(c),'coeff change',np.linalg.norm(c-old),'N768',q.validate(768,1.,c,V,ev),flush=True)
        np.savez(f'scale{M}.npz',c=c,V=V,ev=ev,J=J)
    except RuntimeError as e:
        print('M',M,'FAILED',e,flush=True)
