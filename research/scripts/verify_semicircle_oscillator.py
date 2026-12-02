"""Independent vector ray tracing of a shifted semicircle, R=1."""
import numpy as np


def cross(p, v):
    return v[0]*p[1] - v[1]*p[0]


def rotate(v, angle):
    c,s=np.cos(angle),np.sin(angle)
    return np.array([c*v[0]-s*v[1],s*v[0]+c*v[1]])


def state(p,q):
    v=np.array([-np.cos(q),-np.sin(q)])
    n=rotate(v,np.pi/2)
    return p*n-np.sqrt(1-p*p)*v,v


def identity(x):
    return x

def step(r,v,k,f=identity,inv=identity):
    # first flight to diameter; compare other circle intersection
    t=-r[0]/v[0]
    tc=-2*np.dot(r,v)
    assert 0<t<tc
    z=r+t*v
    assert abs(z[1])<1
    v=np.array([-v[0],v[1]])
    tflat=v[1]
    z[1]+=k*f(-np.arcsin(tflat))/np.sqrt(1-tflat*tflat)
    assert abs(z[1])<1 and v[0]>0
    # flight to circle, specular reflection and positive CCW slide
    d=np.dot(z,v)
    t=-d+np.sqrt(d*d+1-np.dot(z,z))
    assert t>0
    r=z+t*v
    r/=np.linalg.norm(r)
    assert r[0]>0
    tangent=rotate(r,np.pi/2)
    tcurv=np.dot(v,tangent)
    v=v-2*np.dot(v,r)*r
    v/=np.linalg.norm(v)
    delta=2*(np.arcsin(tcurv)+inv(-tcurv))
    # both endpoints on right arc; delta is small and stays on arc
    assert abs(np.arctan2(r[1],r[0])+delta)<np.pi/2
    r,v=rotate(r,delta),rotate(v,delta)
    r/=np.linalg.norm(r); v/=np.linalg.norm(v)
    assert r[0]>0 and np.dot(r,v)<0
    return r,v


def coordinates(r,v):
    return np.array([cross(r,v),np.arctan2(-v[1],-v[0])])


def exact(pq,k,f=identity,inv=identity):
    p,q=pq
    a=k*f(q)-p
    return np.array([a,2*inv(a)-q])

if __name__=='__main__':
    print('NumPy',np.__version__)
    for k in (.2,1.,1.6,1.9):
        maxerr=0.;count=0
        # Invariant positive quadratic form of the exact map, in P=p,Q=q-p.
        for rad in (.005,.02,.05):
            for phi in np.linspace(0,2*np.pi,101,endpoint=False):
                P=rad*np.cos(phi)/np.sqrt(2-k)
                Q=rad*np.sin(phi)/np.sqrt(k)
                pq=np.array([P,P+Q]); r,v=state(*pq)
                expected=pq.copy()
                for _ in range(20):
                    r,v=step(r,v,k);expected=exact(expected,k)
                    maxerr=max(maxerr,np.max(np.abs(coordinates(r,v)-expected)));count+=1
        print('k',k,'iterations',count,'physical collisions',2*count,'max_error',maxerr)
        assert maxerr<1e-11
    r,v=state(.025,.04);r0,v0=r.copy(),v.copy()
    for _ in range(4):r,v=step(r,v,1.)
    print('k=1 four returns: max physical error',max(np.max(np.abs(r-r0)),np.max(np.abs(v-v0))))

    for name,f,inv in [('quadratic',lambda x:x+x*x/2,lambda p:2*p/(1+np.sqrt(1+2*p))),('sine',np.sin,np.arcsin),('log',np.log1p,np.expm1)]:
        maxerr=0.; count=0
        for k in (.6,1.,1.6):
            for phi in np.linspace(0,2*np.pi,101,endpoint=False):
                pq=.01*np.array([np.cos(phi),np.sin(phi)]);r,v=state(*pq)
                for _ in range(10):
                    r,v=step(r,v,k,f,inv);pq=exact(pq,k,f,inv)
                    maxerr=max(maxerr,np.max(np.abs(coordinates(r,v)-pq)));count+=1
        print(name,'iterations',count,'physical collisions',2*count,'max_error',maxerr)
        assert maxerr<1e-11
