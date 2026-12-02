import sys
import numpy as np
import mpmath as mp
from klin_wall_hom import compute
from math import comb
mp.mp.dps=50
cs,s,res=compute(39)
a=[mp.mpf(str(v)) for v in cs[::2]]
print('pade tests')
for m in (2,3,4,5,6,7,8,9):
    p,q=mp.pade(a[:2*m+1],m,m)
    pred=[]
    for i in range(len(a)):
        pred.append(((p[i] if i<len(p) else 0)-sum(q[j]*pred[i-j] for j in range(1,min(i,m)+1)))/q[0])
    print(m,'next true/pred',mp.nstr(a[2*m+1],10),mp.nstr(pred[2*m+1],10),'max err',mp.nstr(max(abs(x-y) for x,y in zip(a[2*m+1:],pred[2*m+1:])),8),'poles',np.roots([float(v) for v in q[::-1]]))
    if m==9:
        print('P', [mp.nstr(v,18) for v in p]);print('Q',[mp.nstr(v,18) for v in q]);P=np.array([float(v) for v in p]);Q=np.array([float(v) for v in q]);
# finite amplitude checks of EL on parametrization determined by recurrence
from numpy.polynomial.polynomial import polyval,polyder
C=.6;theta=np.arccos(C);ii,jj=np.indices(s.shape); coeff=np.array(s,dtype=complex)
def pos(r,phi):
    z=r/2*np.exp(1j*phi);w=z.conj();return np.real(sum(coeff[i,j]*z**i*w**j for i,j in zip(*np.nonzero(coeff))))
def poly(y):return polyval(y,cs),polyval(y,polyder(cs))
def rat(y):
    x=y*y;u=polyval(x,P);v=polyval(x,Q);return u/v,2*y*(polyval(x,polyder(P))*v-u*polyval(x,polyder(Q)))/v**2
def circ(y):
    R=2.5;return .5-R+np.sqrt(R*R-y*y),-y/np.sqrt(R*R-y*y)
def quart(y):return polyval(y,cs[:5]),polyval(y,polyder(cs[:5]))
def residual(w,a,b,c):
    x,dx=w(b);l=w(a)[0];r=w(c)[0];return ((x+l)*dx+b-a)/np.hypot(x+l,b-a)+((x+r)*dx+b-c)/np.hypot(x+r,b-c)
for r in (.1,.2,.4,.6,.8):
    tr=[(pos(r,phi-theta),pos(r,phi),pos(r,phi+theta)) for phi in np.linspace(0,2*np.pi,257)]
    print('radius',r,'max height',max(abs(t[1]) for t in tr),'EL',[(w.__name__,float(max(abs(residual(w,*t)) for t in tr))) for w in (circ,quart,poly,rat)])
from scipy.optimize import brentq
from numpy.polynomial.polynomial import polyroots
root=brentq(lambda y:rat(y)[0],1,2)
print('root',root,'slope',rat(root)[1], 'real positive poles', [float(x.real) for x in polyroots(Q) if abs(x.imag)<1e-8 and x.real>0])
ys=np.linspace(-root,root,2001)
# second derivative via rational derivative formula
x=ys**2;pp=polyval(x,P);qq=polyval(x,Q);pp1=polyval(x,polyder(P));qq1=polyval(x,polyder(Q));pp2=polyval(x,polyder(P,2));qq2=polyval(x,polyder(Q,2));r1=(pp1*qq-pp*qq1)/qq**2;r2=(pp2*qq-pp*qq2)/qq**2-2*r1*qq1/qq
print('shape check',float(np.min(qq)),float(np.max(2*r1+4*x*r2)))
def next_point(w,a,b):
    # stationary action of preceding and next chord, solve on opposite arc
    return brentq(lambda c:residual(w,a,b,c),-1.05,1.05,xtol=1e-14)
for r in (.4,.6,.8):
    for w in (rat,poly):
        a=pos(r,-theta);b=pos(r,0.);err=0.
        for j in range(1,1001):
            c=next_point(w,a,b);err=max(err,abs(c-pos(r,j*theta)));a,b=b,c
        print('1000 hits',r,w.__name__,err)
