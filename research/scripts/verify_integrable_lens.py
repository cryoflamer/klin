"""Vector ray tracing and invariant for the single-delay circular lens (R=1)."""
import numpy as np
import sympy as s

p,q,k,c=s.symbols('p q k c', real=True)
I=lambda p,q:p*p-k*p*s.sin(q)-c*s.cos(q)
assert s.expand(I(k*s.sin(q)-p,q)-I(p,q))==0
# The sine/cosine vector is parallel to (sin beta, cos beta), beta=atan(k*p/c).
x=s.symbols('x',real=True)
ss=2*x/(1+x*x);cc=(1-x*x)/(1+x*x)
assert s.simplify((-k*p*(ss*s.cos(q)-cc*s.sin(q))-c*(cc*s.cos(q)+ss*s.sin(q))+k*p*s.sin(q)+c*s.cos(q)).subs(x,k*p/c))==0
print('Symbolic involution checks passed; SymPy',s.__version__,'NumPy',np.__version__)

def rot(v,a):
    co,si=np.cos(a),np.sin(a)
    return np.array([co*v[0]-si*v[1],si*v[0]+co*v[1]])

def cross(r,v):return r[1]*v[0]-r[0]*v[1]
def state(p,q,k):
    v=np.array([-np.cos(q),-np.sin(q)])
    n=rot(v,np.pi/2)
    return np.array([-k/2,0.])+p*n-np.sqrt(1-p*p)*v,v

def coord(r,v,k):return np.array([cross(r-np.array([-k/2,0.]),v),np.arctan2(-v[1],-v[0])])
def inv(p,q,k,c):return p*p-k*p*np.sin(q)-c*np.cos(q)

def step(r,v,k,c):
    left=np.array([-k/2,0.]);right=-left
    # Test the other-circle intersection is the first exit from the lens.
    d=r-right; b=np.dot(d,v);disc=b*b+1-np.dot(d,d)
    assert disc>0
    t=-b+np.sqrt(disc); t_same=-2*np.dot(r-left,v)
    assert 0<t<t_same
    z=r+t*v; n=z-right;n/=np.linalg.norm(n)
    assert np.linalg.norm(z-left)<1
    tangent=rot(n,np.pi/2); t_inc=np.dot(v,tangent)
    v=v-2*np.dot(v,n)*n
    delta=2*(np.arcsin(t_inc)-np.arctan(k*t_inc/c))
    # The allowed polar arc around the leftmost point of the right circle.
    angle=np.arctan2(-n[1],-n[0]); assert abs(angle+delta)<np.arccos(k/2)
    n=rot(n,delta);v=rot(v,delta);n/=np.linalg.norm(n);v/=np.linalg.norm(v)
    z=right+n
    assert np.linalg.norm(z-left)<1 and np.dot(v,n)<0
    # reflect in y axis to return to the right arc section
    z[0]*=-1;v[0]*=-1
    return z,v

def formula(p,q,k,c):
    a=k*np.sin(q)-p
    return np.array([a,2*np.arctan(k*a/c)-q])

for k,c in ((.6,.5),(1.,1.),(1.6,1.6)):
    n=0;maxmap=0.;maxinv=0.
    for phi in np.linspace(0,2*np.pi,101,endpoint=False):
        for r0 in (.01,.04,.08):
            p0,q0=r0*np.array([np.cos(phi),np.sin(phi)])
            r,v=state(p0,q0,k);initial=inv(p0,q0,k,c)
            for _ in range(100):
                pp,qq=coord(r,v,k);target=formula(pp,qq,k,c)
                r,v=step(r,v,k,c);actual=coord(r,v,k)
                maxmap=max(maxmap,np.max(abs(actual-target)))
                maxinv=max(maxinv,abs(inv(*actual,k,c)-initial));n+=1
    print('k,c',k,c,'hits',n,'max step error',maxmap,'max invariant drift',maxinv)
    assert maxmap<1e-12 and maxinv<1e-12
