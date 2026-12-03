import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq
from math import sqrt, exp
from check import Ks,Lc,mp

def solve(p,q,j,h,rho,L,u):
    half=q//2
    if j==0 or q%2:
        ph=j/2;idx=np.arange(1,half+1 if q%2 else half);l=0;r=-1 if q%2 else 0
    else:
        ph=p/(2*q);idx=np.arange(half);l=r=-1
    x=idx*p%q/q+ph;s=exp(h*(p/q-rho));n=len(x);u=np.zeros(n) if u is None else u.copy()
    for k in range(50):
        dm=u-np.r_[l*u[0],u[:-1]];dp=np.r_[u[1:],r*u[-1]]-u;a=np.exp(-h*dm);b=np.exp(-h*dp);g=(np.expm1(-h*dm)-np.expm1(-h*dp))/h+L*s/(2*np.pi)*np.sin(2*np.pi*(x+u))
        if max(abs(g))<2e-14:break
        ab=np.zeros((3,n));ab[0,1:]=b[:-1];ab[2,:-1]=a[1:];ab[1]=-a-b+L*s*np.cos(2*np.pi*(x+u));ab[1,0]+=l*a[0];ab[1,-1]+=r*b[-1];u+=solve_banded((1,1),ab,-g)
    else:raise ValueError((p,q,j,L))
    if q%2:U=np.r_[0.,u,-u[::-1]]
    elif j==0:U=np.r_[0.,u,0.,-u[::-1]]
    else:U=np.r_[u,-u[::-1]]
    X=np.arange(q)*p%q/q+ph+U;du=np.roll(U,-1)-U;v=-L*s*np.cos(2*np.pi*X);z=np.exp(h*du);a=d=1.;b=c=0.
    for vi,zi in zip(v,z):a,b,c,d=(1+zi*vi)*a+zi*c,(1+zi*vi)*b+zi*d,vi*a+c,vi*b+d
    return u,(2-a-d)/4

def logverify():
 for m in [4,10]:
    h=np.arccosh(1+float(Ks[m-4])/2);rho=2/(m+sqrt(m*m+4));p,q=m,m*m+1;P,Q=q,m*q+p;L=Lc[m-4] if m==10 else .773122039684218
    us={}
    def f(l):
        Rs=[]
        for pp,qq in [(p,q),(P,Q)]:
            rr=[]
            for j in range(2):
                key=pp,qq,j;u,R=solve(pp,qq,j,h,rho,l,us.get(key));us[key]=u;rr.append(R)
            Rs.append(max(rr))
        return Rs
    for l in np.linspace(0,L,200):f(l)
    print('reference',m,L,f(L),flush=True)
    try:
        root=brentq(lambda l:np.diff(f(l))[0],L-.002,L+.002,xtol=1e-13)
        print('root',m,root,f(root),flush=True)
    except ValueError as e:
        print('FAILED root',m,e,flush=True)

def polecheck():
 for m,kk in zip(range(4,11),Ks):
    K=mp.mpf(kk);h=mp.acosh(1+K/2);rho=2/(m+mp.sqrt(m*m+4));s=h*(m+rho)
    e=mp.exp(mp.findroot(lambda le:2*mp.sqrt(2/(2+mp.exp(le)))*mp.ellipk(2/(2+mp.exp(le)))-s,(mp.log(32)-s-.2,mp.log(32)-s+.2)));k2=2/(2+e);a=2*mp.pi*mp.sqrt(k2)*mp.ellipk(1-k2)/h
    print(m,float(mp.sinh(mp.pi**2/h)/mp.sinh(a)),float(mp.exp(4*mp.pi**2/h*mp.exp(-s))))
if __name__=='__main__':
    logverify()
    polecheck()
