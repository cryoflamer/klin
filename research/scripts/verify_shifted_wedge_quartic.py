#!/usr/bin/env python3
"""Verify the quartic Hamiltonian of the shifted golden wedge."""
import sympy as s

x,y,a,b,e=s.symbols('x y a b e')
def tr(z):
    return s.series(z,e,0,4).removeO().expand()

p,q=e*x,e*y
for _ in range(4):
    X=tr(p-p*p/2+p**3/2)
    pp=tr(q+X*q+q*q/2)
    XX=tr(pp-pp*pp/2+pp**3/2)
    qq=tr(XX-X-q)
    p,q=tr(pp+a*qq**2+b*qq**3),qq

H=(2-a*a)*x*x*y*y+2*a*x*y*(x*x-y*y)+b*(x**4+y**4)/2
assert s.expand(p-e*x-e**3*s.diff(H,y))==0
assert s.expand(q-e*y+e**3*s.diff(H,x))==0
assert s.expand(H.subs(b,a*a)-(a*(x*x-y*y)+2*x*y)**2/2)==0
assert s.expand(H.subs(b,-2)+(x*x-y*y-a*x*y)**2)==0
print('PASS:',s.expand(H))
