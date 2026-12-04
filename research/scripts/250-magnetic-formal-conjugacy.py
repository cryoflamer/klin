"""Check the all-degree return-map compatibility reduction (Research 250)."""
from fractions import Fraction as Q
from math import comb
import sympy as s
from sympy.polys.rings import ring
from sympy import QQ


def v2(x):
    x = Q(x)
    assert x
    def order(n):
        n = abs(n)
        return (n & -n).bit_length()-1
    return order(x.numerator)-order(x.denominator)


def weights(D):
    d = D//2
    beta = Q(1-D,3)
    P = [Q(1)]
    for j in range(d):
        P.append(P[-1]*(beta+2*j))
    L = [P[j]*P[d-j]/P[d] for j in range(d+1)]
    assert L == L[::-1] and all(v2(a)==0 for a in L)
    return beta,P,L


def scalar_check(D):
    d = D//2
    beta,P,L = weights(D)
    S = [Q(1),2*beta]
    for j in range(1,d):
        S.append((6*j-2+4*beta)*S[-1]-4*(2*j-1)*(j-1+beta)*S[-2])
    assert all(v2(S[j])==j for j in range(d+1))
    assert S[d] == sum(comb(D,2*j)*P[j]*P[d-j] for j in range(d+1))
    T = (S[d]-(D-2+2*beta)*S[d-1])/2
    assert T == sum(comb(D-2,2*j-1)*P[j]*P[d-j] for j in range(1,d))
    assert not T or v2(T)>=d-1
    full = (D*(D-1)*T-2*(D-2)*S[d])/P[d]
    interior = sum(L[j]*(2*j-2)*(D-2-2*j)*comb(D,2*j) for j in range(2,d-1))
    assert interior == full+4*(D-2)
    assert v2(interior)==2+v2(D-2)
    return interior


def return_response_check(D):
    # Unit quadratic coefficient a=1, unit perturbation of f at degree m.
    x,y=s.symbols('x y');z=s.Matrix([x,y]);J=s.Matrix([[0,1],[-1,0]])
    m=D-2
    P=s.expand((x+y)**m-x**m-y**m)
    b=s.Rational(4*m,m+1)
    Q0=s.expand(b*((x+y)**(m+1)-x**(m+1)-y**(m+1))-2*y*P-2*m*x*y**m)
    T=s.Matrix([0,2*x*y]);d=s.Matrix([P,P])
    e=s.Matrix([Q0,Q0])-d.jacobian(z)*T+T.jacobian(z).subs({x:y,y:-x},simultaneous=True)*d
    def rot(F,k):
        v=J**k*z
        return F.subs({x:v[0],y:v[1]},simultaneous=True)
    Rm=s.expand(sum((J**(3-i)*rot(d,i) for i in range(4)),s.zeros(2,1)))
    assert Rm==s.zeros(2,1)
    R=s.expand(sum((J**(3-i)*rot(e,i) for i in range(4)),s.zeros(2,1)))
    B=sum(s.Rational(8,(D-1)*D)*(i-2)*(D-2-i)*comb(D,i)*x**i*y**(D-i) for i in range(4,D-3,2))
    assert s.expand(R[0]-s.diff(B,y))==s.expand(R[1]+s.diff(B,x))==0
    H=x*x*y*y*(x*x+y*y)/4
    exps=list(range(4,D//2+1,2))
    cols=[]
    for a in range(3,(D-4)//2,2):
        b=D-4-a;K=x**a*y**b-x**b*y**a
        cols.append(s.Poly(s.diff(H,x)*s.diff(K,y)-s.diff(H,y)*s.diff(K,x),x,y))
    pol=s.Poly(B,x,y);cols.append(pol)
    M=s.Matrix([[p.coeff_monomial(x**i*y**(D-i)) for p in cols] for i in exps])
    assert M.rows==M.cols==len(exps) and M.det()!=0
    _,_,L=weights(D)
    for p in cols[:-1]:
        assert sum(s.Rational(L[i//2])*p.coeff_monomial(x**i*y**(D-i)) for i in range(4,D-3,2))==0
    return M.rows


def leading_return():
    # CHM code from 245 in X=x/sqrt(2),Y=y/sqrt(2).
    r,x,y=ring('x,y',QQ);N=5
    cs=[0,1,-QQ(1,4),QQ(1,12),-QQ(5,96),QQ(11,480)]
    def tr(p):return r.from_dict({m:c for m,c in p.items() if sum(m)<=N})
    def ev(a):
        p=r.zero
        for c in reversed(cs):p=tr(p*a)+c
        return p
    X,Y=x,y
    for _ in range(4):
        rhs=ev(X+Y)-ev(X);u=rhs
        for _ in range(N):u=tr(u+rhs-ev(u))
        X,Y=u,tr(u-X-Y)
    assert X-x==x**4*y/8+x**2*y**3/4
    assert Y-y==-x**3*y**2/4-x*y**4/8
    # Unscaled leading Hamiltonian is X²Y²(X²+Y²)/4.


if __name__=='__main__':
    leading_return()
    print('SymPy',s.__version__,'leading return checked')
    for D in range(8,34,2):
        print('D',D,'rank',return_response_check(D),flush=True)
    for D in range(8,258,2):scalar_check(D)
    print('scalar checks D=8..256 even: 125 passed')
