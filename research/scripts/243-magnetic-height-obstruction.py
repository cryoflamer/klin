# Research 243: exact fixed-height obstruction, SymPy.
import sympy as s
p=s.symbols('p',positive=True)
a=1-s.sqrt(s.Rational(3,4)-2*p)
b=s.sqrt(2*p)
g1=(a*a+b*b)/(a*b**3)
vals=[s.simplify(s.diff(g1,p,i).subs(p,s.Rational(1,4))) for i in range(3)]
A=s.Rational(1,2)
B=1/s.sqrt(2)
S=A*A+B*B
q3=2*S*(B*B+3*A*A)/B**4
p1=-A*B
p2=A*A-B*B
p3=4*A*B
E=s.simplify(q3+vals[2]*p1**3+3*vals[1]*p1*p2+vals[0]*p3)
assert E==1
print(vals,q3,p1,p2,p3,E)
