#!/usr/bin/env python3
"""Exact eighth-order formal Hamiltonian for F_f^4. Requires SymPy.

Run: python verify_universal_resonance.py
Notation: f(t)=t+a*t**2+b*t**3+c*t**4+d*t**5+e*t**6+g*t**7+...
Canonical coordinates p=f(X), q=Y. Convention X_H=(H_q,-H_p).
All series are truncated in the phase variables, not in their coefficients.
"""
from sympy.polys.rings import ring
from sympy.polys.fields import field
from sympy import QQ, symbols, factor, expand, Rational

R, a, b, c, d, e, g = ring('a,b,c,d,e,g', QQ)
N = 7
zero, one = R.zero, R.one
P, Q = {(1, 0): one}, {(0, 1): one}

def add(*terms):
    out = {}
    for term in terms:
        for k, v in term.items():
            out[k] = out.get(k, zero) + v
    return {k: v for k, v in out.items() if v}

def scale(term, v):
    return {k: w*v for k, w in term.items() if w*v}

def mul(t, u):
    out = {}
    for (i, j), v in t.items():
        for (k, l), w in u.items():
            if i+j+k+l <= N:
                h = i+k, j+l
                out[h] = out.get(h, zero) + v*w
    return {k: v for k, v in out.items() if v}

def comp(co, t):
    out, power = {}, t
    for i, coef in enumerate(co):
        if i:
            power = mul(power, t)
        if coef:
            out = add(out, scale(power, coef))
    return out

f = [one, a, b, c, d, e, g]
inv = [one] + [zero]*6
for k in range(2, 8):
    inv[k-1] = -comp(f, comp(inv, P)).get((k, 0), zero)
assert comp(f, comp(inv, P)) == P
p, q = P, Q
for _ in range(4):
    x = comp(inv, p)
    pp = add(comp(f, add(x, q)), scale(p, -1))
    qq = add(comp(inv, pp), scale(x, -1), scale(q, -1))
    p, q = pp, qq
G = p, q
assert all(sum(k) >= 3 for k in add(p, scale(P, -1)))
assert all(sum(k) >= 3 for k in add(q, scale(Q, -1)))

def subst(t, p, q):
    ps, qs = [{(0, 0): one}, p], [{(0, 0): one}, q]
    for _ in range(2, N+1):
        ps.append(mul(ps[-1], p))
        qs.append(mul(qs[-1], q))
    return add(*(scale(mul(ps[i], qs[j]), v) for (i, j), v in t.items()))

def delta(t):
    return add(subst(t, *G), scale(t, -1))

def log_component(t):
    D = delta(t)
    DD = delta(D)
    DDD = delta(DD)
    return add(D, scale(DD, QQ(-1, 2)), scale(DDD, QQ(1, 3)))

V, W = log_component(P), log_component(Q)
H = {(i, j+1): v/QQ(j+1) for (i, j), v in V.items()}
assert W == {(i-1, j): -v*i for (i, j), v in H.items() if i}
assert all(i >= 2 and j >= 2 for i, j in H)
print('PASS: Hamiltonian gradient and both fixed axes')
print('Raw H coefficients:')
for k, v in sorted(H.items(), key=lambda kv: (sum(kv[0]), kv[0])):
    print(k, factor(v.as_expr()))

# Canonical Lie transformations. Work over the rational-function field
# so that the nonzero quartic coefficient may be divided out.
R, a, b, c, d, e, g = field('a,b,c,d,e,g', QQ)
zero = R.zero
H = {k: R.from_expr(v.as_expr()) for k, v in H.items()}

def poisson(t, u):
    out = {}
    for (i, j), v in t.items():
        for (k, l), w in u.items():
            m, n = i+k-1, j+l-1
            coef = i*l-j*k
            if coef and m+n <= 8:
                out[m, n] = out.get((m, n), zero) + v*w*coef
    return {k: v for k, v in out.items() if v}

A = H[2, 2]
for deg in range(5, 9):
    gen = {(i-1, j-1): -v/(2*A*(j-i))
           for (i, j), v in H.items() if i+j == deg and i != j}
    term = H
    for k in range(1, 5):
        term = scale(poisson(term, gen), QQ(1, k))
        H = add(H, term)
    assert all(i == j for i, j in H if i+j == deg)
assert set(H) == {(2, 2), (4, 4)}
B = H[4, 4]
print('PASS: normal form through degree 8')

# Substitute Taylor coefficients of h=1/f' (constant coefficient 1).
h = symbols('h1:7')
h1, h2, h3, h4, h5, h6 = h
v = [Rational(1)]
for i in range(1, 7):
    v.append(expand(-sum(h[j-1]*v[i-j] for j in range(1, i+1))))
sub = dict(zip([z.as_expr() for z in (a,b,c,d,e,g)],
               [v[i]/(i+1) for i in range(1,7)]))
Ah = factor(A.as_expr().subs(sub, simultaneous=True))
Bh = factor(B.as_expr().subs(sub, simultaneous=True))
expected = (2*h1**2*h2*h4-4*h1*h2**2*h3+20*h1*h2*h5+2*h2**4
            -12*h2**2*h4-33*h2*h3**2+30*h2*h6-30*h4**2)/(6*h2)
assert Ah == 2*h2 and factor(Bh-expected) == 0
print('A =', Ah)
print('B =', Bh)
for name, vals, target in [('wedge', [-1,1,-1,1,-1,1], -Rational(25,48)),
                            ('lens', [0,Rational(1,2),0,Rational(5,24),0,Rational(61,720)], -Rational(17,96))]:
    values = dict(zip(h, vals))
    aa, bb = Ah.subs(values), Bh.subs(values)
    kk = bb/aa**3
    assert kk == target
    print(name, 'A=', aa, 'B=', bb, 'K=', kk)
print('PASS: both billiard specializations')
