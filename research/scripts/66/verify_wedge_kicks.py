import numpy as np
import sympy as sp

# Algebra with c=cos(2a), s=sin(2a), cot(a)=(1+c)/s.
u,v,c,s=sp.symbols('u v c s', real=True)
w=(v-c*u)/s
w1=(u-c*v)/s
y=1-(u*u+w*w)/2
C=(1+c)/(2*s**3)
F=lambda z:(1+c)/s-c*z*z/s
for expr in [(1+c)/s*y+u*w-F(u)+C*(u-v)**2,
             (1+c)/s*y+v*w1-F(v)+C*(u-v)**2]:
    n=sp.together(expr).as_numer_denom()[0]
    assert sp.rem(n,s*s+c*c-1,s)==0
# Independent geometric tracing: r is current position, v outgoing velocity.
# Select first strictly positive intersection of ballistic arc with either ray.
def trace(r,v,angles):
    candidates=[]
    for j,a in enumerate(angles):
        e=np.array([np.cos(a),np.sin(a)])
        n=np.array([-e[1],e[0]])*(1 if j==0 else -1)
        for t in np.roots([-n[1]/2,n@v,n@r]):
            if abs(t.imag)>1e-10 or t.real<=1e-9: continue
            t=t.real
            rr=r+v*t+np.array([0,-t*t/2])
            vv=v+np.array([0,-t])
            if rr@e<=1e-9 or vv@n>=-1e-9: continue
            candidates.append((t,j,rr,vv-2*(vv@n)*n))
    return min(candidates,key=lambda c:c[0]) if candidates else None

def apex(r,v):
    return np.array([v[0],-r[0]-v[0]*v[1]])

def kick(z,a,j):
    u,P=z; c=np.cos(2*a); s=np.sin(2*a)
    C=(1+c)/(2*s**3)
    f=lambda u:(1+c)/s-c*u*u/s
    b=P+f(u)
    assert b/C>0
    u1=u+(-1 if j==0 else 1)*np.sqrt(b/C)
    return np.array([u1,b-f(u1)])

# Start on either wall with inward outgoing velocity and energy 1.
rng=np.random.default_rng(12345)
maxerr=0.; counts={}; pairs=[(30,150),(50,130),(70,124),(35,75),(105,145),(40,110)]
for aa,bb in pairs:
    angles=np.deg2rad([aa,bb]); local=0
    for i in range(2000):
        j=i%2; a=angles[j]; e=np.array([np.cos(a),np.sin(a)]); n=np.array([-e[1],e[0]])*(1 if j==0 else -1)
        r=e*rng.uniform(.02,.9)/e[1]
        t=rng.uniform(-.95,.95)
        v=np.sqrt(2*(1-r[1]))*(t*e+np.sqrt(1-t*t)*n)
        hit=trace(r,v,angles)
        if hit is None: continue
        _,k,rr,vv=hit
        err=np.max(np.abs(kick(apex(r,v),angles[k],k)-apex(rr,vv)))
        maxerr=max(maxerr,err);local=max(local,err)
        counts[(aa,bb,j,k)]=counts.get((aa,bb,j,k),0)+1
    print((aa,bb),'max error',local)
print('total',sum(counts.values()),'same wall',sum(n for (*_,i,j),n in counts.items() if i==j),'cross wall',sum(n for (*_,i,j),n in counts.items() if i!=j),'max',maxerr)
print('numpy',np.__version__,'sympy',sp.__version__)
assert sum(counts.values())==12000 and maxerr<1e-9
