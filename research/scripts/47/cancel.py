"""Exact second-order phase cancellation and numerical tests."""
import sympy as s
import numpy as np
import quartic as q
n,j,r=s.symbols('n j r')
D2=((2*n+3)**2*(n+1)*(n+2)-(2*n-1)**2*n*(n-1))/9
D4=((n+1)*(n+2)*(n+3)*(n+4)-n*(n-1)*(n-2)*(n-3))/36
Q=s.expand(((s.Rational(3,8)+r/2)*D2+(-s.Rational(7,48)+4*r/3)*D4).subs(n,j-s.Rational(1,2)))
assert s.expand(Q-(s.Rational(137,108)+64*r/27)*j**3-(s.Rational(427,432)+86*r/27)*j)==0
assert s.expand(Q.subs(r,-s.Rational(137,256))+s.Rational(275,384)*j)==0
print('Q2',Q,'r=-137/256',flush=True)
w=(8+np.sqrt(201))/16
assert abs(w*(1-w)+137/256)<1e-14

def corrected_model(N,w,c):
    W,F,v,rot,D=q.grid(N)
    x2=np.sqrt(np.maximum(0,(q.B/2-v)/(2*q.B/3)))
    L=w*v+(275/384)*q.B*q.B*x2+F@c[:q.M]
    R=(1-w)*v+F@c[q.M:]
    return (W*np.exp(1j*L))@W.T @ ((D*rot.conj())[:,None]*((W*np.exp(1j*R))@W.T)*rot)

# Check coefficient at b -> 0 independently using the uncorrected model.
for b in (1e-5,3e-6,1e-6):
    q.B=b;q.M=16;q.grid.cache_clear()
    n0=np.arange(q.M); j0=n0+.5
    for share in (1.,.5,w):
        ph,*_=q.calc(128,share,np.zeros(2*q.M))
        rr=share*(1-share)
        ref=(137/108+64*rr/27)*j0**3+(427/432+86*rr/27)*j0
        print('b',b,'w',share,'second-order max discrepancy',max(abs(ph/b**2-ref)),flush=True)
q.B=1e-4;q.model=corrected_model
for M in (16,24,32,48):
    q.M=M;q.grid.cache_clear()
    try:
        c,V,ev,J,initial,it=q.fit(256,w)
        print('corrected M',M,'N256 initial',initial,'it',it,'norm',np.linalg.norm(c),'cond',np.linalg.cond(J),'N768',q.validate(768,w,c,V,ev),flush=True)
        ref=np.pad(V,((0,512-len(V)),(0,0))); old=c.copy()
        c,V,ev,J,initial,it=q.fit(512,w,c,ref)
        print('corrected M',M,'N512 initial',initial,'it',it,'norm',np.linalg.norm(c),'cond',np.linalg.cond(J),'delta',np.linalg.norm(c-old),'N768',q.validate(768,w,c,V,ev),flush=True)
    except RuntimeError as exc:
        print('corrected M',M,'FAILED',exc,flush=True)
