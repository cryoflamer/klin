"""Reproduce the high-precision coefficient growth experiment (research 50)."""
import mpmath as m
from math import factorial
import time

def growth(N=10,dps=80):
 m.mp.dps=dps
 z=(3-4*m.j)/5; w=(8+m.sqrt(201))/16
 Z={k:z**k for k in range(-4*N-20,4*N+21)}
 def plus(a,b,c=1):
    for k,v in b.items(): a[k]=a.get(k,0)+c*v
    return a
 def mul(a,b):
    c={}
    for k,v in a.items():
        for l,u in b.items(): c[k+l]=c.get(k+l,0)+v*u
    return c
 def x2(v,n):
    out={}
    for k,a in v.items():
        q=n+2*k
        out[k+1]=out.get(k+1,0)+a/2
        out[k]=out.get(k,0)+a*(2*q+1)/2
        if q>=2:out[k-1]=out.get(k-1,0)+a*q*(q-1)/2
    return out
 def apply(p,v,n):
    if not p or not v:return {}
    out={}
    for d in range(max(p)+1):
        if d in p:plus(out,v,p[d])
        if d<max(p):v=x2(v,n)
    return out
 def rot(v,sign):return {k:a*Z[sign*k] for k,a in v.items()}
 def right(p,v,n):return rot(apply(p,rot(v,-1),n),1)
 def moment(n,d):return sum(m.mpf(factorial(2*d))*factorial(n)/(factorial(n-k)*factorial(d-k)*factorial(k)**2*4**(d-k)*2**k) for k in range(min(n,d)+1))
 L=[{}, {2:-2*w/3,0:w/2}]
 B={2:-2*(1-w)/3,0:(1-w)/2}
 R=[{0:m.mpf(1)}]
 for r in range(1,N+1):R.append({d:a*m.j/r for d,a in mul(R[-1],B).items()})
 E=[{0:m.mpf(1)}]
 ns=list(range((N+1)//2+4)); V={n:[{0:m.mpf(1)}] for n in ns}; W={n:[{0:m.mpf(1)}] for n in ns}
 start=time.monotonic(); results=[]
 for r in range(1,N+1):
    if r>1:L.append({})
    er={}
    for a in range(1,r+1):plus(er,mul(L[a],E[r-a]),m.j*a/r)
    E.append(er)
    ts={}; wrs={}; errs={}
    for n in ns:
        wr={}
        for k in range(1,r+1):plus(wr,right(R[k],rot(V[n][r-k],2),n))
        t=wr.copy()
        for k in range(1,r+1):plus(t,apply(E[k],W[n][r-k],n))
        for k in range(1,r+1):plus(t,V[n][r-k],-(-m.j*n*(n+1))**k/factorial(k))
        wrs[n]=wr;ts[n]=t;errs[n]=t.get(0,0)/m.j
    if r>1:
        ds=list(range(r+1,-1,-2)); k=len(ds)
        A=m.matrix([[moment(n,d) for d in ds] for n in ns[:k]])
        c=m.lu_solve(A,m.matrix([-m.re(errs[n]) for n in ns[:k]]))
        L[r]={d:a for d,a in zip(ds,c)}
        plus(E[r],L[r],m.j)
        for n in ns:plus(ts[n],apply(L[r],{0:m.j},n))
    residual=max(abs(ts[n].get(0,0)) for n in ns)
    results.append((r,L[r],residual))
    print(r,[(2*d,m.nstr(a,18)) for d,a in sorted(L[r].items(),reverse=True)],m.nstr(residual,5),round(time.monotonic()-start,2),flush=True)
    for n in ns:
        v={k:a/(1-Z[2*k]) for k,a in ts[n].items() if k}
        V[n].append(v); W[n].append(plus(wrs[n],rot(v,2)))
 return results

def diagnostics(res20):
 import numpy as np
 for start in [6,10,14]:
    rr=np.array([r for r,p,e in res20 if r>=start],float)
    y=np.array([float(m.log(max(abs(a) for a in p.values()))) for r,p,e in res20 if r>=start])
    X=np.stack([np.ones(len(rr)),rr,np.array([float(m.loggamma(r+1)) for r in rr])],axis=1)
    print("log-factorial fit",start,np.linalg.lstsq(X,y,rcond=None)[0])
 for x in [m.mpf('.5'),m.mpf(1),m.mpf(2)]:
    p=[m.mpf(0)]+[sum(a*x**(2*d) for d,a in P.items()) for r,P,e in res20]
    print("x",x)
    for k in [6,8,10]:
        c=[a/m.factorial(r)*m.mpf('.2')**r for r,a in enumerate(p)]
        pp,qq=m.pade(c,k,k)
        poles=np.roots([float(a) for a in qq[::-1]])*.2
        zeros=np.roots([float(a) for a in pp[::-1]])*.2
        print("Borel Pade",k,[(complex(a),float(min(abs(a-z) for z in zeros))) for a in sorted(poles,key=abs)])
 for k in [6,8,10]:
    c=[m.mpf(0)]+[p.get(r+1,0)*m.mpf('.1')**r for r,p,e in res20]
    pp,qq=m.pade(c,k,k)
    poles=np.roots([float(a) for a in qq[::-1]])*.1
    print("classical Pade",k,sorted(poles,key=abs))

if __name__=='__main__':
 res20=growth(20,110)
 res12=growth(12,80)
 m.mp.dps=110
 print("max scaled difference",max(abs(a-res20[r-1][1][d])/max(1,abs(a)) for r,p,e in res12 for d,a in p.items()))
 diagnostics(res20)
