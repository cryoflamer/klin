"""Exact check of the quartic chord action and first wall coefficient."""
import sympy as s
from math import factorial
x,y,L,C,b=s.symbols('x y L C b',real=True)
c=(C-1)/(2*L)
D4=b*(x**4+y**4)-c*(x*x+y*y)*(y-x)**2/(2*L**2)-(y-x)**4/(8*L**3)
u,v,S=s.symbols('u v S',real=True)
p=s.Poly(s.expand(D4.subs({x:u,y:C*u+S*v}, simultaneous=True)),u,v)
a=0
for (i,j),q in p.terms():
 if i%2 or j%2:continue
 m,n=i//2,j//2
 a+=q*s.Rational(factorial(2*m)*factorial(2*n),4**(m+n)*factorial(m)*factorial(n)*factorial(m+n))
a=s.factor(a.subs(S**2,1-C*C)); b0=s.factor(s.solve(a,b)[0])
print('average',a,'b0',b0)
assert s.simplify(b0-(1-C)**2*(2*C-1)/(12*L**3))==0
print('resonant',s.expand(D4.subs(C,0)))
assert s.expand(D4.subs(C,0)-(b+1/(8*L**3))*(x**4+y**4)+x*x*y*y/(4*L**3))==0
p4=s.expand(sum(D4.subs({C:0,x:xx,y:yy},simultaneous=True) for xx,yy in [(x,y),(y,-x),(-x,-y),(-y,x)]));print('sum',s.factor(p4))
k,si=s.symbols('k si',positive=True);M=s.Matrix([[k-1,k],[k-2,k-1]]);A=s.diag(s.sqrt((2-k)/si),s.sqrt(k/si));print('scale',s.simplify(A*M*A.inv()))
print('SymPy',s.__version__)
