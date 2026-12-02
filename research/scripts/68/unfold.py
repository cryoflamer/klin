import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import eval_hermite, factorial
from itertools import permutations
import sympy as s
import scipy

t=np.sqrt((np.sqrt(5)-1)/2); ag=np.arccos(-t*t)/2
g=1/(2*t**4); k=4*np.sqrt(5)*np.sin(2*ag); l=1/t**3-3*t**3
print('constants',t,ag,k,l,g,'slope',2*l/k)
def params(a): return 1/np.tan(a),1/np.tan(2*a),1/(8*np.sin(a)**3*np.cos(a))
def orbit(a,b):
    A,B,C=params(a); D,E,F=params(b); u=np.sqrt((A-D)/(4*C+B-4*F-E)); return np.array([u,(4*C+B)*u*u-A])
def mat(a,b):
    u,p=orbit(a,b); m=[]
    for j,eta in enumerate([a,b]):
        _,B,C=params(eta); d=(-1 if j==0 else 1)/(4*C*u); z=1+B/(2*C); m.append(np.array([[z,d],[(z*z-1)/d,z]]))
    return m[1]@m[0]
S=np.array([[1/(2*t),-1/(2*t)],[t,t]])
for e,d in [(-.1,0),(0,.1),(-.1,.2),(-.1,-.2)]:
    A=-k*e+2*l*d; B=-k*e-2*l*d
    for h in [1e-3,1e-4,1e-5]:
        J=mat(ag+h*(e+d),np.pi-ag+h*(-e+d)); F=np.linalg.solve(S,(J@J-np.eye(2))@S)/h
        print('linear',e,d,h,np.max(abs(F-np.array([[0,2*B],[-2*A,0]]))))
Nf=16; aa=np.diag(np.sqrt(np.arange(1,Nf)),1); x=(aa+aa.T)/np.sqrt(2); y=(aa-aa.T)/(1j*np.sqrt(2))
W=np.zeros_like(y)
for word in sorted(set(permutations('xxyy'))):
    prod=np.eye(Nf,dtype=complex)
    for c in word: prod=prod@(x if c=='x' else y)
    W+=prod/6
H4=x@x@x@x/2-W/(4*t**4)+y@y@y@y/(32*t**8)
def calc(e,d,h,N,L):
    a=ag+h*(e+d);b=np.pi-ag+h*(-e+d); z=orbit(a,b)
    dx=2*L/N; xx=np.arange(N)*dx-L; pp=2*np.pi*h*np.fft.fftfreq(N,dx)
    v=(xx-z[0])/np.sqrt(h); ga=np.exp(-v*v/2+1j*z[1]*(xx-z[0])/h)*np.sqrt(dx)/(np.pi*h)**.25
    psi=np.column_stack([ga*eval_hermite(n,v)/np.sqrt(2**n*factorial(n)) for n in range(4)])
    w=psi.copy()
    for _ in range(2):
        for j,eta in enumerate([a,b]):
            A,B,C=params(eta); K=np.exp(1j*(A*xx-B*xx**3/3)/h)[:,None]; T=2*(-1 if j==0 else 1)/3*pp*np.sqrt(abs(pp/C)); D=np.exp(-1j*T/h)[:,None]
            w=K.conj()*np.fft.ifft(D*np.fft.fft(K*w,axis=0),axis=0)
    return psi.conj().T@w
for e,d in [(-.1,0),(0,.1),(-.1,.2),(-.1,-.2),(.1,0)]:
    H=H4-k*e*(2*t*t*(x@x)+(y@y)/(2*t*t))+2*l*d*(x@y+y@x)
    pred=H[:4,:4]-H[0,0]*np.eye(4); var=np.sum(abs(H[:,:4])**2,axis=0)-np.diag(H).real[:4]**2
    print('config',e,d,'A,B',-k*e+2*l*d,-k*e-2*l*d,'pred phase',-np.diag(pred).real,'var',var)
    for h in [.001,.00025,.0000625]:
        M=calc(e,d,h,65536,4); rel=M*np.exp(-1j*np.angle(M[0,0])); err=np.max(abs(1j*(rel-np.eye(4))/h-pred)); print('h',h,'error',err,'var',(1-abs(np.diag(M))**2)/h**2)
    M2=calc(e,d,h,131072,5); print('grid diff',np.max(abs(M-M2)))

# Exact algebra and Liouville transform
r=(s.sqrt(5)-1)/2;t=s.sqrt(r); sn=s.sqrt(1-r*r)
k=4*s.sqrt(5)*sn; l=1/t**3-3*t**3; g=1/(2*t**4)
print('slope',s.simplify(2*l/k), 'g',s.simplify(g))
e,d=s.symbols('e d', real=True)
a=-k*e; ratio=2*l*d; d0=-1/(2*t*t)
DJ=s.Matrix([[-ratio,d0*a],[-a/d0,ratio]])
S=s.Matrix([[1/(2*t),-1/(2*t)],[t,t]])
A=a+2*l*d;B=a-2*l*d
assert all(s.simplify(x)==0 for x in S.inv()*(-2*DJ)*S-s.Matrix([[0,2*B],[-2*A,0]]))
q,p=s.symbols('q p'); x,y=S*s.Matrix([q,p]); assert s.simplify((4*t**4*x*x-y*y)**2/(32*t**8)-g*q*q*p*p)==0
z=s.symbols('z',real=True); psi=s.Function('psi')(z); f=s.cosh(z)
expr=s.expand(-s.sqrt(f)/f*s.diff(f*s.diff(psi/s.sqrt(f),z),z)-psi/2)
assert s.simplify(expr-(-s.diff(psi,z,2)+(-s.Rational(1,4)+1/(4*f*f))*psi))==0
print('symbolic PASS')
g=float(g)
for A,B in [(1,1),(.2,.2),(.05,.05),(.01,.01),(.002,.002),(2,.5),(1,.05),(1,.002)]:
    L=np.arcsinh(np.sqrt(1000*g/(A*B)))
    out=[]
    for h in [.004,.002,.001]:
        N=int(np.ceil(2*L/h))-1; dx=2*L/(N+1); z=-L+dx*np.arange(1,N+1); V=A*B/g*np.sinh(z)**2+g*(-.25+.25/np.cosh(z)**2)
        val=eigh_tridiagonal(2*g/dx**2+V,np.full(N-1,-g/dx**2),select='i',select_range=(0,5),tol=1e-10)[0]
        out.append(val)
    extra=1.2*L;N=int(np.ceil(2*extra/.001))-1;dx=2*extra/(N+1);z=-extra+dx*np.arange(1,N+1);V=A*B/g*np.sinh(z)**2+g*(-.25+.25/np.cosh(z)**2);val=eigh_tridiagonal(2*g/dx**2+V,np.full(N-1,-g/dx**2),select='i',select_range=(0,5),tol=1e-10)[0]
    print(A,B,'L',L,'levels',out[-1], 'step diff',max(abs(out[-1]-out[-2])),'box diff',max(abs(val-out[-1])))
print('versions',np.__version__,s.__version__,scipy.__version__)
