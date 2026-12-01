"""Exact Taylor jets using a formal scaling parameter; requires SymPy."""
import sympy as s

x, y, e = s.symbols("x y e")
for k, n, degree, target in [
    (s.Rational(1, 2), 3, 2, (e*x-s.Rational(3,2)*e**2*x*y,
        e*y+e**2*(-s.Rational(9,4)*x*x+s.Rational(3,4)*y*y))),
    (s.Integer(1), 4, 3, (e*x+4*e**3*x*x*y, e*y-4*e**3*x*y*y)),
]:
    a, b = e*x, e*y
    for i in range(n):
        r, q = 1+a, 1+a+b
        U = s.series(s.sqrt(2-k-r*r+k*q*q)-1, e, 0, degree+1).removeO().expand()
        a, b = U, s.expand(U-a-b)
    assert s.expand(a-target[0]) == 0
    assert s.expand(b-target[1]) == 0
    print(k, n, a, b)
