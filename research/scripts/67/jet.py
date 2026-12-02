import sympy as s
import numpy as np
from itertools import permutations
x,y,t=s.symbols('x y t', real=True, nonzero=True)
def tr(a):
    p=s.Poly(s.expand(a),x,y)
    return s.Add(*(s.factor(c)*x**i*y**j for (i,j),c in p.terms() if i+j<=3))
def R(X,Y):
    Z=tr(X/t+X**2/(2*t*t)+Y/(2*t**3))
    W=tr(2*t*(Z/2-tr(Z**2)/8+tr(Z**3)/16)-X)
    V=tr(-Y+t*(2*t*(W-X)+W**2-X**2))
    return W,V
X,Y=x,y
for i in range(4):
    X,Y=R(X,Y); print(i+1,s.collect(X,x),s.collect(Y,y))
A=tr(X-x); B=tr(Y-y)
H=s.integrate(A,y); H+=s.integrate(-B-s.diff(H,x),x)
H=s.factor(H)
assert s.expand(s.diff(H,y)-A)==0 and s.expand(-s.diff(H,x)-B)==0
assert s.expand(H-(4*t**4*x*x-y*y)**2/(32*t**8))==0
print('H4=',H)
n=s.symbols('n',integer=True,nonnegative=True)
expectation=0
for (i,j),c in s.Poly(H,x,y).terms():
    if i%2 or j%2: continue
    expectation+=c*(s.Rational(1,4) if i==j==2 else s.Rational(3,4))*(2*n*n+2*n+1)
print('expectation',s.factor(expectation),'relative',s.factor(expectation-expectation.subs(n,0)))
r=(s.sqrt(5)-1)/2
coef=s.simplify((expectation-expectation.subs(n,0)).subs(n,1).subs(t,s.sqrt(r))/2)
assert s.simplify(coef-(93+s.sqrt(5))/128)==0
print('coefficient',coef,s.N(coef,15))
N=16; a=np.diag(np.sqrt(np.arange(1,N)),1); q=(a+a.T)/np.sqrt(2); p=(a-a.T)/(1j*np.sqrt(2)); t0=float(s.sqrt(r))
W=np.zeros((N,N),complex)
for word in sorted(set(permutations('qqpp'))):
    prod=np.eye(N,dtype=complex)
    for l in word: prod=prod@(q if l=='q' else p)
    W+=prod/6
Hmat=q@q@q@q/2-W/(4*t0**4)+p@p@p@p/(32*t0**8)
print('variances',np.sum(abs(Hmat[:,:6])**2,axis=0)-np.diag(Hmat).real[:6]**2)
print('diagonal-relative',np.diag(Hmat).real[:6]-Hmat[0,0].real)
print('max offdiag ground',np.max(abs(Hmat[1:,0])))
if __name__=='__main__':
    from probe import calc
    ag=.5*np.arccos((1-np.sqrt(5))/2); h=.000015625
    for N in [262144,524288]:
        j,res,m=calc(ag,np.pi-ag,h,N,4.,steps=2)
        print(N,'var',(1-res[1][0][:4])/h**2,'phase',np.angle(np.diag(m[1])/m[1][0,0])/h)
    print('SymPy',s.__version__,'NumPy',np.__version__)
