"""Exact symbolic fourth and fifth order compensations; all n, hbar=1."""
import sympy as s
import third as t
from time import perf_counter
from math import comb, factorial

n=s.Symbol('n'); j=s.Symbol('j'); root=s.sqrt(201)
t.L[3]={8:t.q(s.Rational(503,6048)),4:t.q(s.Rational(7081,3456)-275*root/9216)}

def moment(d):
    return s.expand(sum(s.Rational(factorial(2*d),factorial(d-k)*factorial(k)**2*4**(d-k)*2**k)*s.prod(n-a for a in range(k)) for k in range(d+1)))

def compensate(order):
    start=perf_counter()
    phases=t.solve(order)
    assert s.expand(phases[0]+n*(n+1))==0
    assert all(p==0 for p in phases[1:-1]),phases
    error=s.expand(phases[-1].subs(n,j-s.Rational(1,2)))
    print('order',order,'uncompensated phase',error, 'seconds',perf_counter()-start,flush=True)
    assert s.Poly(error,j).degree()<=order+1
    new={}
    for d in range(order+1,-1,-2):
        m=moment(d)
        assert s.expand(m-t.R.to_sympy(t.xp({0:t.R.one},2*d)[0]))==0
        m=s.expand(m.subs(n,j-s.Rational(1,2)))
        c=s.expand(-error.coeff(j,d)/s.Rational(comb(2*d,d),2**d))
        error=s.expand(error+c*m)
        if c!=0:new[2*d]=c
    assert error==0,error
    t.L[order]={d:t.q(c) for d,c in new.items()}
    print('correction',order,new,flush=True)
    print('float', {d:float(c) for d,c in new.items()},flush=True)
    ph=t.solve(order)
    assert s.expand(ph[0]+n*(n+1))==0 and all(p==0 for p in ph[1:]),ph
    print('VERIFIED',order,'seconds',perf_counter()-start,flush=True)

if __name__=='__main__':
    import sys
    print('SymPy',s.__version__,flush=True)
    for r in range(4,int(sys.argv[1] if len(sys.argv)>1 else 5)+1):compensate(r)
