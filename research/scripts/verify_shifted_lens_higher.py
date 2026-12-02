#!/usr/bin/env python3
"""Shifted-lens fourth-return Hamiltonian, exact and modular to degree 20.
Python 3.13, SymPy 1.14, mpmath. See research/21-shifted-lens-higher-order.md.
Run --mode exact, modular, numeric, or full20 (potentially slow).
"""
from fractions import Fraction as R
from math import factorial
import argparse
import mpmath as mp
from sympy import QQ, GF, sqrt, Rational

def calc(N, hcoef, typ='lens', num=R):
    z=num(0); one=num(1)
    P={(1,0):one}; Q={(0,1):one}; I={(0,0):one}

    def add(*ts):
        o={}
        for t in ts:
            for k,v in t.items():
                o[k]=o.get(k,z)+v
        return {k:v for k,v in o.items() if v}

    def sc(t,c):
        return {k:v*c for k,v in t.items() if v*c}

    def mul(t,u):
        o={}
        for (i,j),v in t.items():
            for (k,l),w in u.items():
                if i+j+k+l<=N:
                    x=i+k,j+l
                    o[x]=o.get(x,z)+v*w
        return {k:v for k,v in o.items() if v}

    def powers(t):
        ps=[I]
        for _ in range(N):
            ps.append(mul(ps[-1],t))
        return ps

    def comp(t,p):
        ps=powers(p)
        return add(*(sc(ps[i],v) for (i,j),v in t.items()))

    def inv(t):
        r=P.copy()
        for n in range(2,N+1):
            r=add(r,{(n,0):-comp(t,r).get((n,0),z)})
        return r

    A=({(j,0):num((-1)**((j-1)//2))/factorial(j)
        for j in range(1,N+1,2)} if typ=='lens'
       else {(1,0):one,(2,0):one/2})
    h={(2*i,0):v for i,v in enumerate(hcoef,1) if v and 2*i<=N}
    m=comp(h,inv(add(P,h)))
    C={}; mn=P
    for i in range(N):
        if not mn:
            break
        C=add(C,sc(comp(A,mn),(-1)**i))
        mn=comp(m,mn)
    B,K=inv(C),comp(C,h)
    p=add(P,comp(K,Q))
    q=add(Q,comp(B,p))
    for _ in range(4):
        p=add(comp(A,q),sc(p,-1))
        q=add(sc(comp(B,p),2),sc(q,-1))
    v=add(q,sc(comp(B,p),-1))
    u=add(p,sc(comp(K,v),-1))
    tol=mp.mpf('1e-48') if num==mp.mpf else 0

    def clean(t):
        return {k:v for k,v in t.items()
                if (abs(v)>tol if tol else bool(v))}

    u,v=clean(u),clean(v)
    ps,qs=powers(u),powers(v)
    cache={}
    def delta(t):
        o={}
        for (i,j),v in t.items():
            key=i,j
            if key not in cache:
                cache[key]=clean(add(mul(ps[i],qs[j]),{key:-one}))
            o=add(o,sc(cache[key],v))
        return clean(o)
    assert all(sum(k)>=3 for t in (P,Q) for k in delta(t))

    def log(t):
        o={}; i=0
        while t:
            t=delta(t); i+=1
            o=add(o,sc(t,num((-1)**(i+1))/i))
            assert i<=N
        return clean(o)

    V,W=log(P),log(Q)
    H={(i,j+1):v/(j+1) for (i,j),v in V.items()}
    assert not clean(add(W,{(i-1,j):i*v for (i,j),v in H.items() if i}))
    assert all(i>=2 and j>=2 for i,j in H)

    def pois(t,u):
        o={}
        for (i,j),v in t.items():
            for (k,l),w in u.items():
                coef=i*l-j*k
                if coef and i+j+k+l-2<=N+1:
                    x=i+k-1,j+l-1
                    o[x]=o.get(x,z)+v*w*coef
        return clean(o)

    aa=H[2,2]
    for deg in range(5,N+2):
        gen={(i-1,j-1):-v/(2*aa*(j-i))
             for (i,j),v in H.items() if i+j==deg and i!=j}
        term=H; i=0
        while term and gen:
            i+=1
            term=sc(pois(term,gen),one/i)
            H=clean(add(H,term))
            assert i<=N
        assert all(i==j for i,j in H if i+j==deg)
    return H

def parameters(num,s):
    rat=lambda a,b:num(a)/num(b)
    return [rat(1,4),rat(433,2112)-s/352,num(0),
            rat(51611122823987,13601090764800)
            -rat(407566309,11334242304)*s,
            -rat(49609706924178611464372967003,2506401455170820179230720000)
            +rat(162923214437005605504386431,954819601969836258754560000)*s,
            num(0)]

WEDGE={(2,2):R(2),(4,4):R(-25,6),(6,6):R(1729,80),
       (8,8):R(-1875,14),(10,10):R(27816877,36864)}

def target(num,i):
    v=WEDGE[i]
    return num(v.numerator)/num(v.denominator)*(num(3)/num(8))**(sum(i)//2-1)

def exact():
    K=QQ.algebraic_field(sqrt(14133)); num=K.convert
    s=K.from_sympy(sqrt(14133))
    h=parameters(num,s)
    a,b=h[:2]; z=num(0); one=num(1)
    base=calc(11,[a,b],num=num)
    slope=calc(11,[a,b,z,one],num=num)[6,6]-base[6,6]
    assert slope==num(-7)/6
    assert calc(11,[a,b,z,-one],num=num)[6,6]==base[6,6]-slope
    assert h[3]==(target(num,(6,6))-base[6,6])/slope
    h0=h[:4]+[z]
    base=calc(15,h0,num=num)
    h0[-1]=one
    slope=calc(15,h0,num=num)[8,8]-base[8,8]
    assert slope==num(-75)/44+135*s/1408
    h0[-1]=-one
    assert calc(15,h0,num=num)[8,8]==base[8,8]-slope
    assert h[4]==(target(num,(8,8))-base[8,8])/slope
    for val in (z,one):
        h[-1]=val
        out=calc(15,h,num=num)
        assert out=={i:target(num,i) for i in WEDGE if sum(i)<=16}
    print('PASS exact through H16, including lower coefficients at h12=1')

def modular():
    p=1000003
    K=GF(p); num=K.convert; s=num(243058)
    assert s*s==num(14133)
    h=parameters(num,s)
    base=calc(19,h,num=num)
    h[-1]=num(1)
    out=calc(19,h,num=num)
    slope=out[10,10]-base[10,10]
    assert slope==num(403884)
    assert all(out[i]==base[i] for i in base if sum(i)<20)
    print('PASS modular nonzero slope',int(slope),'mod',p)

def numeric():
    mp.mp.dps=85
    num=mp.mpf; h=parameters(num,mp.sqrt(14133))
    base=calc(19,h,num=num)[10,10]
    h[-1]=num(1)
    slope=calc(19,h,num=num)[10,10]-base
    h[-1]=(target(num,(10,10))-base)/slope
    out=calc(19,h,num=num)
    assert all(abs(out[i]-target(num,i))<num('1e-65') for i in WEDGE)
    print('h12',mp.nstr(h[-1],50))
    print('slope',mp.nstr(slope,50))
    print('residual',mp.nstr(out[10,10]-target(num,(10,10)),12))

def full20():
    # Exact expression is well-defined by the finite rational operations.
    K=QQ.algebraic_field(sqrt(14133)); num=K.convert
    h=parameters(num,K.from_sympy(sqrt(14133)))
    base=calc(19,h,num=num)
    h[-1]=num(1)
    out=calc(19,h,num=num)
    slope=out[10,10]-base[10,10]
    assert slope
    h[-1]=(target(num,(10,10))-base[10,10])/slope
    print('exact h12',K.to_sympy(h[-1]),flush=True)
    assert calc(19,h,num=num)=={i:target(num,i) for i in WEDGE}
    print('PASS full exact H20')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--mode',choices=['exact','modular','numeric','full20'],
                        default='modular')
    args=parser.parse_args()
    assert calc(19,[],typ='wedge')==WEDGE
    print('PASS exact wedge',WEDGE,flush=True)
    {'exact':exact,'modular':modular,'numeric':numeric,'full20':full20}[args.mode]()
