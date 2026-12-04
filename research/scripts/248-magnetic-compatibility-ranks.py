import sympy as s
x,y=s.symbols('x y');v=y-x;V=x+y
for n in range(5,26):
 P=[x**i*y**(n-i) for i in range(0,n+1,2)]
 Q=[V**i*v**(n-i) for i in range(2,n-2,2)]
 cols=[s.Poly(s.diff(a,x)+s.diff(a,y),x,y) for a in P]+[s.Poly(-s.diff(a,x),x,y) for a in Q]
 M=s.Matrix([[a.coeff_monomial(x**i*y**(n-1-i)) for a in cols] for i in range(n)])
 miss=0 if n%2==0 else (n-3)//4
 assert M.rank()==n-1-miss,(n,M.rank(),miss)
 print(n,M.rank(),miss)
