"""Complete the interrupted M=48 corrected quartic diagnostic."""
import numpy as np
import quartic as q
q.M=48; w=(8+np.sqrt(201))/16

def corrected_model(N,w,c):
    W,F,v,rot,D=q.grid(N)
    x2=np.sqrt(np.maximum(0,(q.B/2-v)/(2*q.B/3)))
    L=w*v+(275/384)*q.B*q.B*x2+F@c[:q.M]
    R=(1-w)*v+F@c[q.M:]
    return (W*np.exp(1j*L))@W.T @ ((D*rot.conj())[:,None]*((W*np.exp(1j*R))@W.T)*rot)
q.model=corrected_model
c,V,ev,J,initial,it=q.fit(256,w)
print('N256',initial,it,np.linalg.norm(c),q.validate(768,w,c,V,ev),flush=True)
ref=np.pad(V,((0,512-len(V)),(0,0))); old=c.copy()
c,V,ev,J,initial,it=q.fit(512,w,c,ref)
print('N512',initial,it,'norm',np.linalg.norm(c),'cond',np.linalg.cond(J),'delta',np.linalg.norm(c-old),'N768',q.validate(768,w,c,V,ev),flush=True)
np.savez('cancel48.npz',c=c,V=V,ev=ev,J=J)
