import sympy as S
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from math import comb
N=7
k=S.symbols('k'); R,u,v=ring('u,v',QQ.frac_field(k)); K=R.domain; k=K.gens[0]
def tr(p,n=N): return R.from_dict({ij:c for ij,c in R(p).items() if sum(ij)<=n})
def mul(a,b): return tr(a*b)
def power(a,n):
    p=R.one
    for _ in range(n):p=mul(p,a)
    return p
def root(a):
    a=tr(a); assert a.get((0,0),0)==1
    t=a-1; return tr(sum((power(t,i)*K(S.binomial(S.Rational(1,2),i)) for i in range(N+1)),R.zero))
def swap(p):return R.from_dict({(j,i):c for (i,j),c in p.items()})
def eval1(coef,x):return tr(sum((c*power(x,i) for i,c in enumerate(coef)),R.zero))
# w=(4/3)(B/h X - A L/h), exact to retained degree.
L=root(1-u-v-(u-v)**2/2); B=root(1-u-u*u/2)
A=(1-u)/2; X=(1+v-u)/2
w=tr(K(4)/3*(B*X-A*L))
coef=[0,1,0,K(1)/6,K(1)/16,K(3)/32,K(53)/640]
# Include forced degree-seven terms of the exact invariant.
q=tr(eval1(coef,u)+(u**3/24+109*u**4/576)*power(w,2)+k*u**2*power(w,4),7)
s=q+swap(q); z=s
for _ in range(N):z=tr(s-(eval1(coef,z)-z))
j=tr(q.diff(u)*swap(q.diff(u))-q.diff(v)*swap(q.diff(v)))
e=tr(L*j-root(1-z-z*z/2)*eval1([i*coef[i] for i in range(1,len(coef))],z),6)
print('w linear',tr(w,1));print('lower residual',tr(e,5));print('degree 6',e-tr(e,5))
print('projection 3r33-10r51=',3*e.get((3,3),0)-10*e.get((5,1),0));print('root',S.solve(K.to_sympy(3*e.get((3,3),0)-10*e.get((5,1),0)),S.Symbol('k')))
for n in range(2,41):
    d=n-1; B=[u**(n-2*j)*v**(2*j) for j in range(n//2+1) if n-2*j>=2]
    for g in B:
        dg=g.diff(u); p=dg+swap(dg)-n*g.get((n,0),0)*(u+v)**d
        assert p.get((d,0),0)==0
        if n%2:
            for i in range(1,d,2): assert d*p.get((d-i,i),0)==comb(d,i)*p.get((d-1,1),0)
print('projection identities n=2..40 PASS')
g=K(827)/8960*u**7+K(3599)/5760*u**5*v**2
dg=g.diff(u); correction=dg+swap(dg)-7*K(827)/8960*(u+v)**6
accepted=R.from_dict({ij:K(K.to_sympy(c).subs(S.Symbol('k'),S.Rational(7,64))) for ij,c in e.items()})
assert accepted+correction==0
print('accepted seventh-order correction cancels E/h exactly')
