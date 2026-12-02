import sympy as s
from math import factorial
K=s.QQ.algebraic_field(s.I,s.sqrt(201)); R=K.poly_ring('n'); n=R.gens[0]
I=R.convert(s.I); z=K.from_sympy((3-4*s.I)/5); w=R.convert((8+s.sqrt(201))/16)
q=lambda x:R.convert(x)

def add(*vs):
    out={}
    for v in vs:
        for j,c in v.items():out[j]=out.get(j,R.zero)+c
    return {j:c for j,c in out.items() if c}
def scale(v,c):return {j:a*c for j,a in v.items() if a*c}
def xp(v,d):
    for _ in range(d):
        out={}
        for j,c in v.items():
            out[j+1]=out.get(j+1,R.zero)+c
            out[j-1]=out.get(j-1,R.zero)+c*(n+j)
        v=out
    return scale(v,q(s.Rational(1,2)**(d//2)))
def pot(v,terms,rot=False):
    if rot:v={j:c*R.convert_from(z**(-j//2),K) for j,c in v.items()}
    out=add(*(scale(xp(v,d),c) for d,c in terms.items()))
    if rot:out={j:c*R.convert_from(z**(j//2),K) for j,c in out.items()}
    return out
# polynomial potentials at order 1,2,3. Right moved left of D.
V={4:q(-s.Rational(2,3)),0:q(s.Rational(1,2))}
L={1:{d:c*w for d,c in V.items()},2:{2:q(s.Rational(275,384))}}
B={1:{d:c*(1-w) for d,c in V.items()}}
def exp_apply(v,r,P,rot):
    if r==0:return v
    total={}
    # sum sequences of positive weights
    def rec(v,left,k):
        nonlocal total
        if left==0:
            total=add(total,scale(v,I**k*q(s.Rational(1,factorial(k)))))
            return
        for a,t in P.items():
            if a<=left:rec(pot(v,t,rot),left-a,k+1)
    rec(v,r,0);return total

def U(v,r):
    v={j:c*R.convert_from(z**j,K) for j,c in v.items()}
    return add(*(exp_apply(exp_apply(v,k,B,True),r-k,L,False) for k in range(r+1)))
def solve(N):
    vs=[{0:R.one}]; lam=[R.one]; log=[R.zero]
    for r in range(1,N+1):
        t=add(*(U(vs[r-k],k) for k in range(1,r+1)))
        lam.append(t.get(0,R.zero)); y=add(t,*(scale(vs[r-k],-lam[k]) for k in range(1,r)))
        vs.append({j:c*R.convert_from(K.one/(K.one-z**j),K) for j,c in y.items() if j})
        log.append(lam[r]-sum((q(s.Rational(k,r))*log[k]*lam[r-k] for k in range(1,r)),R.zero))
    return [s.expand(R.to_sympy(l/I)) for l in log[1:]]
if __name__=='__main__':
    print('versions',s.__version__)
    phases=solve(3); j=s.Symbol('j'); nn=s.Symbol('n');
    print('phases',phases)
    p=[s.expand(a.subs(nn,j-s.Rational(1,2))) for a in phases];print('in j',p)
    assert s.expand(phases[0]+nn*(nn+1))==0 and phases[1]==0
    # X^8 and X^4 diagonal moments
    m8=R.to_sympy(xp({0:R.one},8)[0]);m4=R.to_sympy(xp({0:R.one},4)[0]); print('moments',s.expand(m8.subs(nn,j-s.Rational(1,2))),s.expand(m4.subs(nn,j-s.Rational(1,2))))
    a,c,d=s.symbols('a c d');expr=s.Poly(s.expand(p[2]+(a*m8+c*m4+d).subs(nn,j-s.Rational(1,2))),j)
    sol=s.solve(expr.all_coeffs(),(a,c,d)); print('corrections',sol);print('float',{k:float(v) for k,v in sol.items()})
    L[3]={8:q(sol[a]),4:q(sol[c]),0:q(sol[d])}
    ph=solve(3);assert ph[1]==ph[2]==0;print('third order exactly cancelled')
