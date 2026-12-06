import sympy as s
from math import comb
from fractions import Fraction as F

X, Y, k = s.symbols("X Y k")
H = k*X**2*Y**2/2
for D in range(8, 130, 2):
    I = list(range(4, D//2+1, 2))
    B = {i:F(8*(i-2)*(D-2-i)*comb(D,i), D*(D-1)) for i in I}
    assert B
    for i in I:
        if 2*i == D:
            continue
        a, b = i-1, D-i-1
        p = X**a*Y**b-X**b*Y**a
        assert s.expand(s.diff(H,X)*s.diff(p,Y)-s.diff(H,Y)*s.diff(p,X)
                        -k*(b-a)*(X**i*Y**(D-i)+X**(D-i)*Y**i)) == 0
        assert b-a >= (4 if D%4 == 0 else 2)
    if D%4 == 0:
        assert B[D//2] == max(B.values()) and B[D//2] >= 40
print("bracket basis and central maximum: 61 degrees 8..128 PASS")

a = s.symbols("a")
J = lambda p: p.subs({X:Y,Y:-X}, simultaneous=True)
for D in range(8,22,2):
    m = D-2
    L = (X+Y)**m-X**m-Y**m
    Q = 4*a*s.Rational(m,m+1)*((X+Y)**(m+1)-X**(m+1)-Y**(m+1))-2*a*Y*L-2*a*m*X*Y**m
    e1 = Q-2*a*X*Y*s.diff(L,Y)
    e2 = e1+2*a*(Y-X)*L
    V1 = s.expand(-2*(e2+J(e1)))
    B = 8*a/s.Integer(D*(D-1))*sum((i-2)*(D-2-i)*s.binomial(D,i)*X**i*Y**(D-i) for i in range(4,D-3,2))
    assert s.expand(V1-s.diff(B,Y)) == 0, D
print("boundary column formula D=8..20 PASS")
