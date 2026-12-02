import numpy as np
import scipy, sympy as s
from scipy.special import airy, ai_zeros
u,w,E,c,t,h=s.symbols('u w E c t h',real=True)
F=w**3/6+(u*u/2-E)*w
expr=(-t*u+c*w)**2/2+t*c*s.diff(F,u)-c*c*s.diff(F,w)
assert s.rem(s.expand(expr-(c*c*E-(c*c-t*t)*u*u/2)), c*c+t*t-1,c)==0
print('normal energy conjugation PASS')
# g_n sign determines incoming branch. R uses free Ai-normalized incoming/outgoing modes.
for eta,side in [(30,1),(72.6868513233,1),(107.3131486767,-1),(140,-1),(110,1)]:
    a=np.deg2rad(eta); g=side*np.cos(a); C=1/(8*np.sin(a)**3*np.cos(a)); sig=-side
    en=.23; b=en/(np.sin(a)*np.cos(a));T=2*sig/3*b*np.sqrt(b/C); S=4*np.sqrt(2)*en**1.5/(3*abs(g)); assert abs(-T-np.sign(g)*S)<1e-13
    print('angle',eta,'side',side,'g',g,'S',S)
    for h in [.01,.005,.0025,.00125]:
        x=en/(abs(g)**(2/3)*(h*h/2)**(1/3));ai,ap,bi,bp=airy(-x)
        R=(bi+1j*np.sign(g)*ai)/(bi-1j*np.sign(g)*ai)
        err=np.angle(R*np.exp(-1j*(np.sign(g)*np.pi/2-T/h)))
        scaled=err/h; pred=-np.sign(g)*5/(18*S)
        assert abs(abs(R)-1)<1e-14
        print(h,err,scaled,pred)
# right angle wedge: two independent quantum bouncers g=1/sqrt(2)
# E=1 not fixed for this control; choose physical h=.02 and vary energy.
h=.02;g=1/np.sqrt(2);ell=(h*h/(2*g))**(1/3); unit=g*ell
z=-ai_zeros(8)[0];n=np.arange(1,9);ebk=(3*np.pi/2*(n-.25))**(2/3)
print('right angle unit',unit)
for j in [0,1,2,4,7]:
    ai,_,bi,_=airy(-z[j]); R=(bi+1j*ai)/(bi-1j*ai); S=4*np.sqrt(2)*(unit*z[j])**1.5/(3*g)
    print(j+1,'exact normal',unit*z[j],'EBK',unit*ebk[j],'R-1',abs(R-1),'uncorrected phase',np.angle(1j*np.exp(1j*S/h)))
print('versions',np.__version__,scipy.__version__,s.__version__)
