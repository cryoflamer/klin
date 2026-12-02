"""Exact rational complex perturbation of the universal operator, k=8/5.
Weighted f=x+d*eps*x^2+a*eps^2*x^3+e*eps^3*x^4+b*eps^4*x^5.
Formal phases, hbar=1 (restore by weighted homogeneity).
"""
from functools import lru_cache
from math import factorial
from sympy import QQ_I as F, Rational, symbols, interpolate, expand, simplify, I

Z=F(3,-4)/5
K=F(8)/5
im=F(0,1)
zero=F.zero
one=F.one

@lru_cache(None)
def power(n, degree, c):
    v={n:one}
    for _ in range(degree):
        w={}
        for m,x in v.items():
            if m:
                w[m-1]=w.get(m-1,zero)+m*c*x
            w[m+1]=w.get(m+1,zero)+F(c.x,-c.y)*x
        v=w
    return v

def phase(n,d,a,e,b):
    g=[0,-d,2*d*d-a,-5*d**3+5*d*a-e,14*d**4-21*d*d*a+3*a*a+6*d*e-b]
    f=[0,d,a,e,b]
    def exp_poly(coeff,scale):
        # coefficients of exp(i sum eps^r coeff[r]*X^(r+2)*scale/(r+2))
        lin=[{}]+[{r+2:im*scale*F(coeff[r])/(r+2)} for r in range(1,5)]
        result=[{0:one}]+[{} for _ in range(4)]
        for r in range(1,5):
            for s in range(1,r+1):
                for i,x in lin[s].items():
                    for j,y in result[r-s].items():
                        result[r][i+j]=result[r].get(i+j,zero)+s*x*y/r
        return result
    L,R=exp_poly(g,F(2)),exp_poly(f,K)
    @lru_cache(None)
    def z(m):return Z**(m-n)
    def apply(poly,v,c):
        w={}
        for m,x in v.items():
            for degree,y in poly.items():
                if not x or not y:continue
                for l,t in power(m,degree,c).items():
                    w[l]=w.get(l,zero)+x*y*t
        return w
    def add(v,w,scale=one):
        for m,x in w.items():v[m]=v.get(m,zero)+scale*x
    def act(r,v):
        w={}
        for s in range(r+1):
            u=apply(R[s],v,F(1)-im/2)
            u={m:x*z(m) for m,x in u.items()}
            add(w,apply(L[r-s],u,one))
        return w
    V=[{n:one}]; lam=[one]
    for r in range(1,5):
        w={}
        for s in range(1,r+1):add(w,act(s,V[r-s]))
        lam.append(w.get(n,zero))
        for s in range(1,r):add(w,V[r-s],-lam[s])
        V.append({m:x/(one-z(m)) for m,x in w.items() if m!=n and x})
    assert lam[1]==lam[3]==zero
    t2=F.to_sympy(lam[2]/im);t4=F.to_sympy((lam[4]-lam[2]**2/2)/im)
    assert t2.is_Rational and t4.is_Rational
    return t2,t4

if __name__=='__main__':
    j=symbols('j'); results=[]
    # degree <=12 by total ladder operator degree; 13 distinct n determine polynomial
    for par in [(0,1,0,0),(0,0,0,1),(1,0,0,0),(1,1,0,0),(1,0,1,0)]:
        vals=[phase(n,*par) for n in range(13)]
        t2,t4=[expand(interpolate([(Rational(2*n+1,2),v[r]) for n,v in enumerate(vals)],j)) for r in (0,1)]
        assert phase(15,*par)==(t2.subs(j,Rational(31,2)),t4.subs(j,Rational(31,2)))
        print(par,t2,t4,flush=True);results.append((t2,t4))
    a,b,d,e=symbols('a b d e',real=True)
    T2=expand(a*results[0][0]+d*d*results[2][0]);T4=expand(a*a*results[0][1]+b*results[1][1]+d**4*results[2][1]+d*d*a*(results[3][1]-results[0][1]-results[2][1])+d*e*(results[4][1]-results[2][1]))
    print('T2=',T2,'T4=',T4,flush=True)
    assert expand(T2.subs(d,0)-Rational(3,4)*a*(j*j+Rational(1,4)))==0
    assert simplify(T4.subs({d:0,b:Rational(127,80)*a*a})+Rational(363,128)*a*a*j)==0
    from sympy import solve
    print('solve:',solve([T4.coeff(j,3),T4.coeff(j,1)],(b,e)),flush=True)
    sol=solve([T4.coeff(j,3),T4.coeff(j,1)],(b,e))
    assert simplify(T4.subs(sol))==0
    for par in [(2,3,-1,4),(1,Rational(4,5),Rational(613407,1258400),Rational(214,1125))]:
        sub=dict(zip((d,a,e,b),par))
        for n in (0,3,17):
            assert phase(n,*par)==tuple(expand(T.subs(sub)).subs(j,Rational(2*n+1,2)) for T in (T2,T4))
    x=symbols('x',real=True)
    derivative=1+2*x+Rational(12,5)*x*x+4*Rational(613407,1258400)*x**3+5*Rational(214,1125)*x**4
    from sympy import Poly, oo, __version__
    assert Poly(derivative,x).count_roots(-oo,oo)==0
    assert derivative.subs(x,0)==1
    print('Sturm: derivative has no real zeros; positive at zero. SymPy',__version__)
