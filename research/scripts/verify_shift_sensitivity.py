#!/usr/bin/env python3
"""Exact weighted jet and direct modular sensitivity tests (SymPy).
Run: python verify_shift_sensitivity.py
The symbolic test uses Q(a,b); modular tests use GF(1000003).
"""
from math import factorial, comb
import sympy as s
from sympy.polys.fields import field
from sympy import QQ, GF

def calc(N, domain, a, b, n=0, eps=0, jet=False):
    zero, one = domain.zero, domain.one
    P, Q, I = {(1,0):one}, {(0,1):one}, {(0,0):one}

    def add(*ts):
        o = {}
        for t in ts:
            for k,v in t.items():
                o[k] = o.get(k,zero)+v
        return {k:v for k,v in o.items() if v}

    def sc(t,c):
        return {k:v*c for k,v in t.items() if v*c}

    def mul(t,u):
        o = {}
        for (i,j),v in t.items():
            for (k,l),w in u.items():
                if i+j+k+l <= N:
                    ij = i+k,j+l
                    o[ij] = o.get(ij,zero)+v*w
        return {k:v for k,v in o.items() if v}

    def powers(t):
        ps = [I]
        for _ in range(N):
            ps.append(mul(ps[-1],t))
        return ps

    def comp(t,p):
        ps = powers(p)
        return add(*(sc(ps[i],v) for (i,j),v in t.items()))

    def inv(t):
        r = P.copy()
        for i in range(2,N+1):
            r = add(r,{(i,0):-comp(t,r).get((i,0),zero)})
        return r

    A = {(j,0):one*((-1)**((j-1)//2))/factorial(j)
         for j in range(1,N+1,2)}
    h = {(2,0):a,(4,0):b}
    if eps:
        h[n,0] = one*eps
    m = comp(h,inv(add(P,h)))
    C,mn,i = {},P,0
    while mn:
        C = add(C,sc(comp(A,mn),(-1)**i))
        mn = comp(m,mn)
        i += 1
    assert add(C,comp(C,m)) == A
    B,K = inv(C),comp(C,h)
    u = add(P,comp(K,Q))
    p,q = u,add(Q,comp(B,u))
    for _ in range(4):
        p = add(comp(A,q),sc(p,-1))
        q = add(sc(comp(B,p),2),sc(q,-1))
    v = add(q,sc(comp(B,p),-1))
    w = add(p,sc(comp(K,v),-1))
    ps,qs,cache = powers(w),powers(v),{}

    def delta(t):
        o = {}
        for (i,j),v in t.items():
            key = i,j
            if key not in cache:
                cache[key] = add(mul(ps[i],qs[j]),{key:-one})
            o = add(o,sc(cache[key],v))
        return o

    def log(t):
        o,i = {},0
        while t:
            t = delta(t)
            i += 1
            o = add(o,sc(t,one*((-1)**(i+1))/i))
            assert i <= N
        return o

    V,W = log(P),log(Q)
    H = {(i,j+1):v/(j+1) for (i,j),v in V.items()}
    assert W == {(i-1,j):-i*v for (i,j),v in H.items() if i}
    assert all(i>=2 and j>=2 for i,j in H)

    def pois(t,u,limit):
        o = {}
        for (i,j),v in t.items():
            for (k,l),w in u.items():
                c = i*l-j*k
                if c and i+j+k+l-2 <= limit:
                    ij = i+k-1,j+l-1
                    o[ij] = o.get(ij,zero)+c*v*w
        return {k:v for k,v in o.items() if v}

    def lie(t,g,limit):
        o,i = t,0
        while t and g:
            i += 1
            t = sc(pois(t,g,limit),one/i)
            o = add(o,t)
            assert i <= N
        return o

    aa = H[2,2]
    assert aa == 1-4*a*a
    for deg in range(5,N+2):
        g = {(i-1,j-1):-v/(2*aa*(j-i))
             for (i,j),v in H.items() if i+j==deg and i!=j}
        if deg == 5 and jet:
            assert not g
        H = lie(H,g,N+1)
        if jet:
            u = lie(u,g,N)
        assert all(i==j for i,j in H if i+j==deg)
    return H,{ij:v for ij,v in u.items() if 2*ij[0]+ij[1]<=4}

def mu_nu(a,b):
    return ((48*a**4-48*a*b+5)/(16*(4*a*a-1)),
            -(144*a**5-24*a**3-144*a*a*b+5*a+24*b)/(24*(4*a*a-1)))

def slope(m,a,b):
    if m%2:
        return -8*comb(3*m,2*m)*a**m/(3*m)
    n=3*m-2
    mu,nu=mu_nu(a,b)
    return -8*(comb(n,2*m-1)*a**(m-1)*mu
               +comb(n,2*m)*a**(m-2)*nu)

def main():
    F,a,b=field('a,b',QQ)
    H,u=calc(7,F,a,b,jet=True)
    mu,nu=mu_nu(a,b)
    assert u=={(1,0):F.one,(0,2):a,(1,2):mu,(0,4):nu}
    B=(-405504*b*b+166272*b+17059)/55296
    assert s.cancel(H[4,4].as_expr().subs(a.as_expr(),s.Rational(1,4))
                    -B.as_expr())==0
    print('PASS weighted jet and H8 in Q(a,b)',flush=True)
    K=GF(1000003)
    a,b=K(1)/4,K(433)/2112-K(243058)/352
    assert K(243058)**2==K(14133)
    for m,n,target,base,after in [(5,14,354687,939112,293796),
                                  (6,16,32256,651600,683856)]:
        H0,_=calc(4*m-1,K,a,b)
        H1,_=calc(4*m-1,K,a,b,n,1)
        assert all(H0.get(i,K.zero)==H1.get(i,K.zero)
                   for i in set(H0)|set(H1) if sum(i)<4*m)
        assert H0[2*m,2*m]==K(base)
        assert H1[2*m,2*m]==K(after)
        assert H1[2*m,2*m]-H0[2*m,2*m]==slope(m,a,b)==K(target)
        print('PASS m, n, slope:',m,n,target,flush=True)

if __name__=='__main__':
    main()
