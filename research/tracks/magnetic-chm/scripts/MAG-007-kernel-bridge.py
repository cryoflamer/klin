from fractions import Fraction as F
from math import comb
import sympy as S
u,v=S.symbols('u v')
H=u**2*v**2*(u**2+v**2)/16
swap=lambda p:p.xreplace({u:v,v:u})
for n in range(3,42,2):
    basis=[u**(n-2*j)*v**(2*j) for j in range(1,(n-3)//2+1)]
    cols=[S.Poly(S.expand(S.diff(g,u)+swap(S.diff(g,u))),u,v) for g in basis]
    M=S.Matrix(n,len(basis),lambda i,j:cols[j].coeff_monomial(u**(n-1-i)*v**i))
    ps=[]
    for a in range(3,(n+1)//2+1,2):
        b=n+1-a
        if a>=b: continue
        P=u**a*v**b-u**b*v**a
        g=S.diff(P,v)
        assert S.expand(S.diff(g,u)+swap(S.diff(g,u)))==0
        ps.append(P)
    assert len(ps)==len(basis)-M.rank()
print('kernel bridge n=3..41 PASS')
P=u**5*v**3-u**3*v**5
print('bracket',S.expand(S.diff(H,u)*S.diff(P,v)-S.diff(H,v)*S.diff(P,u)))
for D in [8,10,12,14,16,18,32,64,128,256,512,1024]:
    l=F(1); a=[]
    for i in range(0,D+1,2):
        if 4<=i<=D-4:a.append(l*(i-2)*(D-2-i)*comb(D,i))
        if i<D:l*=F(3*i+1-D,2*D-3*i-5)
    assert sum(a)!=0
    r=sum(map(abs,a))/abs(sum(a))
    print(D,format(float(r),'.9g'))
