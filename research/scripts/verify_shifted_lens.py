#!/usr/bin/env python3
"""Exact formal fourth-return Hamiltonian, through degree 8.
Run: python verify_shifted_lens.py (SymPy).
Phase polynomials are truncated through degree 7.
"""
from sympy import QQ, Rational, sqrt
from sympy.polys.fields import field

N = 7
z, one = QQ(0), QQ(1)
P, Q = {(1, 0): one}, {(0, 1): one}
A = {(1, 0): one, (3, 0): QQ(-1, 6), (5, 0): QQ(1, 120),
     (7, 0): QQ(-1, 5040)}

def add(*ts):
    o = {}
    for t in ts:
        for k, v in t.items():
            o[k] = o.get(k, z) + v
    return {k: v for k, v in o.items() if v}

def sc(t, c):
    return {k: v*c for k, v in t.items() if v*c}

def mul(t, u):
    o = {}
    for (i, j), v in t.items():
        for (k, l), w in u.items():
            if i+j+k+l <= N:
                o[i+k, j+l] = o.get((i+k, j+l), z)+v*w
    return {k: v for k, v in o.items() if v}

def sub(t, p, q):
    ps = [{(0, 0): one}]
    qs = ps.copy()
    for i in range(N):
        ps.append(mul(ps[-1], p))
        qs.append(mul(qs[-1], q))
    return add(*(sc(mul(ps[i], qs[j]), v) for (i, j), v in t.items()))

def comp(t, p):
    return sub(t, p, {})

def inv(t):
    r = P.copy()
    for n in range(2, N+1):
        r = add(r, {(n, 0): -comp(t, r).get((n, 0), z)})
    assert comp(t, r) == P
    return r

def calc(a, b, c):
    h = {(2, 0): a, (4, 0): b, (6, 0): c}
    m = comp(h, inv(add(P, h)))
    C, mn = {}, P
    for n in range(4):
        C = add(C, sc(comp(A, mn), (-1)**n))
        mn = comp(m, mn)
    assert add(C, comp(C, m)) == A
    B, K = inv(C), comp(C, h)
    # Inverse of w=u-C(h(v)), v=q-C^{-1}(u).
    p = add(P, comp(K, Q))
    q = add(Q, comp(B, p))
    for _ in range(4):
        p = add(comp(A, q), sc(p, -1))
        q = add(sc(comp(B, p), 2), sc(q, -1))
    v = add(q, sc(comp(B, p), -1))
    u = add(p, sc(comp(K, v), -1))
    G = u, v

    def delta(t):
        return add(sub(t, *G), sc(t, -1))

    assert all(sum(k) >= 3 for t in (P, Q) for k in delta(t))

    def log(t):
        d = delta(t)
        dd = delta(d)
        return add(d, sc(dd, QQ(-1, 2)), sc(delta(dd), QQ(1, 3)))

    V, W = log(P), log(Q)
    H = {(i, j+1): v/QQ(j+1) for (i, j), v in V.items()}
    assert W == {(i-1, j): -v*i for (i, j), v in H.items() if i}
    assert all(i >= 2 and j >= 2 for i, j in H)

    def pois(t, u):
        o = {}
        for (i, j), v in t.items():
            for (k, l), w in u.items():
                m, n = i+k-1, j+l-1
                coef = i*l-j*k
                if coef and m+n <= 8:
                    o[m, n] = o.get((m, n), z)+v*w*coef
        return {k: v for k, v in o.items() if v}

    aa = H[2, 2]
    for deg in range(5, 9):
        gen = {(i-1, j-1): -v/(2*aa*(j-i))
               for (i, j), v in H.items() if i+j == deg and i != j}
        term = H
        for k in range(1, 5):
            term = sc(pois(term, gen), QQ(1, k))
            H = add(H, term)
    assert set(H) == {(2, 2), (4, 4)}, H
    bb = H[4, 4]
    return aa, bb, bb/aa**3

if __name__ == '__main__':
    lens_A = A.copy()
    assert calc(z, z, z) == (QQ(1), QQ(-17, 96), QQ(-17, 96))
    A = {(1, 0): one, (2, 0): QQ(1, 2)}
    assert calc(z, z, z) == (QQ(2), QQ(-25, 6), QQ(-25, 48))
    F, b = field('b', QQ)
    z, one = F.zero, F.one
    P, Q = {(1, 0): one}, {(0, 1): one}
    A = {k: F(v) for k, v in lens_A.items()}
    aa, bb, kk = calc(F(QQ(1, 4)), b, z)
    assert aa == F(QQ(3, 4))
    assert bb == (-405504*b*b+166272*b+17059)/55296
    assert kk == (-405504*b*b+166272*b+17059)/23328
    print('PASS: ordinary lens and wedge baselines')
    print('PASS: A =', aa, 'B =', bb, 'K =', kk)
    for root in (Rational(433, 2112)-sqrt(14133)/352,
                 Rational(433, 2112)+sqrt(14133)/352):
        from sympy import simplify
        assert simplify((-405504*root**2+166272*root+17059)/23328
                        + Rational(25, 48)) == 0
        print('b =', root, '≈', root.evalf(16))
