import json,sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
import mpmath as mp

def saddle(b):
    # positive root of 12 u_s^2 - 2 b u_s - 6 = 0
    h=np.hypot(b,np.sqrt(72.))
    return (b+h)/12 if b>=0 else 6/(h-b)

def roots(v,B):
    # use positive 4-k = 2 sin^2(v/2) to avoid cancellation
    A=2*np.sin(v/2)**2
    def f(x):return (x-1)**2*(4*x+8-B)-A*x**3
    lo=brentq(f,0,1,xtol=5e-15)
    hi=brentq(f,1,4,xtol=5e-15)
    return lo,hi

def areas(B):
    C=quad(lambda v: roots(v,B)[0],0,np.pi,epsabs=2e-12,epsrel=2e-12)[0]
    L=quad(lambda v: roots(v,B)[1]-roots(v,B)[0],0,np.pi,epsabs=2e-12,epsrel=2e-12)[0]/6
    return C,L

def radial(B):
    lo,hi=roots(np.pi,B)
    def frac(x):
        z=(x-1)**2*(4*x+8-B)/x**3
        return 1-np.arccos(np.clip(1-z,-1,1))/np.pi # v with 1-cos v > z
    C=np.pi*(lo+quad(lambda x:1-frac(x),lo,1,epsabs=2e-12)[0])
    L=np.pi/6*quad(frac,lo,hi,points=[1],epsabs=2e-12)[0]
    return C,L

rows=[]
for b in [-1000,-100,-30,-10,-5,-2,-1,-.5,0,.5,1,2,5,10,30,100,1000]:
    us=saddle(b);B=b/us;C,L=areas(B);Cr,Lr=radial(B)
    assert max(abs(C-Cr),abs(L-Lr))<2e-8
    rows.append(dict(b=b,B=B,us=us,central=C*us,lobe=L*us,ratio=L/C,independent_ratio=Lr/Cr,quadrature_difference=max(abs(C-Cr),abs(L-Lr))))
C,L=areas(6.);Cr,Lr=radial(6.);assert max(abs(C-Cr),abs(L-Lr))<2e-8
assert all(a['ratio']<b['ratio'] for a,b in zip(rows,rows[1:]))
# direct map check in fixed canonical chart (may introduce order lambda^2 corrections only)
mp.mp.dps=65;c=3*mp.sqrt(3)/128

def direct(q,p,lam,b):
    eta=1+32*c*b*lam**2/3;D=(eta-1+mp.sqrt((eta-1)**2+3*eta))/2+c*lam**4
    x=2*lam*q;y=lam*(q+p/2)
    for i in range(6):
        z=y-D*mp.sin(x)/2
        x=x+(-2 if i%2==0 else 2)*mp.asin(z/(1 if i%2==0 else eta))
        y=z-D*mp.sin(x)/2
    return x/(2*lam),(2*y-x)/lam

def h(q,p,b):
    u=q*q+p*p
    return 6*u+b*u*u+6*q**5*p-20*q**3*p**3+6*q*p**5-3*u**3
fmt=lambda x:mp.nstr(x,55)
checks=[]
for b in [-2,0,2]:
    for lam in map(mp.mpf,['.01','.003','.001']):
        samples=[]
        for q,p in [(mp.mpf('.25'),mp.mpf('.4')),(mp.mpf('.8'),mp.mpf('-.7'))]:
            q1,p1=direct(q,p,lam,b);a=[(q1-q)/(c*lam**4),(p1-p)/(c*lam**4)];z=[mp.diff(lambda P:h(q,P,b),p),-mp.diff(lambda Q:h(Q,p,b),q)]
            samples.append(dict(q=fmt(q),p=fmt(p),actual=list(map(fmt,a)),target=list(map(fmt,z)),error=fmt(max(abs(x-y) for x,y in zip(a,z)))))
        checks.append(dict(b=b,lam=fmt(lam),samples=samples))
        print('map',b,lam,max(float(s['error']) for s in samples))
result=dict(rows=rows,positive_limit=dict(C=C,L=L,ratio=L/C,independent_ratio=Lr/Cr),negative_limit=2*np.sqrt(6)/(3*np.pi),checks=checks)
print('b,ratio,central,lobe')
for r in rows:print(r['b'],r['ratio'],r['central'],r['lobe'])
print('positive limit',result['positive_limit'],'negative |b|*ratio',result['negative_limit']);print(sys.version,np.__version__,mp.__version__)
with open('results.json','w') as f:json.dump(result,f,indent=2);f.write('\n')
