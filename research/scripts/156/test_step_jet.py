import numpy as np
from numpy.polynomial import chebyshev as ch
from cycle import Step, unpack, vec, sym
from step_jet import step_jet


def make(n,R):
    # Same reversible degree-four monomial example as Research 155.
    data=[[(2,0,.6),(0,2,.6),(1,1,-1),(1,0,.13),(0,1,-.13),(4,0,.015),(0,4,.015),(2,2,.01)],
          [(2,0,.7),(0,2,.7),(1,1,-.9),(1,0,-.34),(0,1,.34),(4,0,.02),(0,4,.02),(2,2,.02)]]
    c=np.zeros((2,n+1,n+1))
    for k,p in enumerate(data):
        for i,j,v in p:
            a=ch.poly2cheb(np.eye(n+1)[i])*R**i;b=ch.poly2cheb(np.eye(n+1)[j])*R**j
            c[k,:len(a),:len(b)]+=v*np.outer(a,b)
    return c.ravel()


def main():
    n,R,m,sign=8,1.05,3,1
    V=make(n,R);rng=np.random.default_rng(156)
    def perturb(scale):
        c=np.zeros((2,n+1,n+1));c[:,:5,:5]=rng.normal(size=(2,5,5))*scale
        return np.array([sym(a) for a in c]).ravel()
    d,e=perturb(.002),perturb(.0005)
    def state(v):return Step(unpack(v,n,R),m,sign,n,R)
    base=state(V);f0=vec(base.out);j,k=step_jet(base,d,e)
    rel=lambda a,b:np.linalg.norm(a-b)/np.linalg.norm(b)
    print('anchor',base.z,'area',base.area)
    print('matvec',rel(j,base.matvec(d)))
    assert rel(j,base.matvec(d))<1e-10
    _,k0=step_jet(base,d); assert rel(k-k0,base.matvec(e))<1e-9
    print('incoming acceleration',rel(k-k0,base.matvec(e)))
    for h in [.02,.01,.005,.0025,.00125]:
        p=vec(state(V+h*d+h*h*e/2).out);q=vec(state(V-h*d+h*h*e/2).out)
        a,b=rel((p-q)/(2*h),j),rel((p+q-2*f0)/h**2,k)
        print('FD',h,a,b)
    assert a<1e-6 and b<1e-5
    # A second independent audit: differentiate the existing first jet, not residual values.
    h=.0025
    a=state(V+h*d+h*h*e/2).matvec(d+h*e);b=state(V-h*d+h*h*e/2).matvec(d-h*e)
    err=rel((a-b)/(2*h),k);print('tangent FD',err);assert err<1e-6
    print('PASS')


if __name__=='__main__':main()
