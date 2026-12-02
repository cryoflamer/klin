import sympy as s
import numpy as np
import scipy
from scipy.special import eval_hermite, factorial

q,p,u,L=s.symbols('q p u L', real=True, nonzero=True)
r=s.sqrt(3)/2; a=s.Rational(1,2)
C=1/(4*u*r*L**2); B=-C
x=L*q; y=p/L
v1=-a*x+r*L**2*y
v2=x*x/(4*u)-(v1+x)**2/(4*u)
w2=-B*(2*u*v2+v1*v1-x*x)
R=s.Matrix([[-a,r],[-r,-a]])
z=s.Matrix([q,p]); V=s.Matrix([s.expand(v2/L),s.expand(w2*L)])
W=s.zeros(2,1)
for j in range(3):
    z1=R**j*z
    W+=R**(2-j)*V.subs({q:z1[0],p:z1[1]}, simultaneous=True)
W=W.applyfunc(s.simplify)
H=s.integrate(W[0],p); H+=s.integrate(-W[1]-s.diff(H,q),q); H=s.factor(H)
assert s.expand(s.diff(H,p)-W[0])==0 and s.expand(-s.diff(H,q)-W[1])==0
assert s.simplify(H-s.sqrt(3)*L*q*(3*p*p-q*q)/(8*u))==0
print('W',W,'H',H)
c=(1-s.sqrt(3))/2; alpha=s.acos(c)/2
C0=1/(8*s.sin(alpha)**3*s.cos(alpha)); B0=1/s.tan(2*alpha)
u0=s.sqrt((1/s.tan(alpha))/(4*C0+B0)); L0=s.sqrt(1/(4*C0*u0*r))
print('alpha,u,L',*[s.N(v,16) for v in [alpha*180/s.pi,u0,L0]])
x,y=s.symbols('x y')
assert s.expand(3*(x*x+y*y)-2*(x**3-3*x*y*y)-1-(2*x+1)*(3*y*y-(x-1)**2))==0
alpha=float(alpha); C=float(C0); B=float(B0); u=float(u0); L=float(L0)
lam=np.sqrt(3)*L/(8*u)
print('lambda',lam,'variance',[2*lam**2*((n+1)*(n+2)*(n+3)+n*(n-1)*(n-2)) for n in range(4)])
def calc(h,N,box=4.,extension=0):
    dx=2*box/N; x=np.arange(N)*dx-box; p=2*np.pi*h*np.fft.fftfreq(N,dx); A=1/np.tan(alpha)
    K=np.exp(1j*(A*x-B*x**3/3)/h)[:,None]
    T=-2/3*p*np.sqrt(abs(p/C))+extension*np.where(p<0,abs(p)**1.5,0)
    D=np.exp(-1j*T/h)[:,None]
    v=(x-u)/(L*np.sqrt(h))
    ga=np.exp(-v*v/2)*np.sqrt(dx)/(np.pi*h*L**4)**.25*np.sqrt(L)
    psi=np.column_stack([ga*eval_hermite(n,v)/np.sqrt(2**n*factorial(n)) for n in range(7)])
    assert np.max(abs(psi.conj().T@psi-np.eye(7)))<1e-10
    w=psi[:,:4].copy()
    for j in range(6):
        w=(K.conj()*np.fft.ifft(D*np.fft.fft(K*w,axis=0),axis=0))[(-np.arange(N))%N,:]
        if j==2: M=psi.conj().T@w
    return M,psi.conj().T@w
for h,N in [(1e-3,16384),(2.5e-4,32768),(6.25e-5,65536),(1.5625e-5,262144)]:
    M,M6=calc(h,N)
    M*=np.exp(-1j*np.angle(M[0,0])); M6*=np.exp(-1j*np.angle(M6[0,0]))
    print(h,'def',(1-abs(np.diag(M[:4]))**2)/h,'6def',(1-abs(np.diag(M6[:4]))**2)/(4*h),
          'coupling',1j*M[3,0]/np.sqrt(h),'forbidden',abs(M[1,0])/np.sqrt(h))
    if h==6.25e-5:
        for n,b,e in [(131072,4,0),(131072,5,0),(65536,4,1)]:
            M2,_=calc(h,n,b,e); M2*=np.exp(-1j*np.angle(M2[0,0]))
            print('control',n,b,e,np.max(abs(M2-M)))
print(np.__version__,scipy.__version__,s.__version__)
