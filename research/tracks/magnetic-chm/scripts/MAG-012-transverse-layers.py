import sympy as s
x=s.symbols('x'); R=s.Rational; N=9
tr=lambda p:s.series(p,x,0,N).removeO().expand()
iv=lambda p:tr(1/p)
C=sum((-1)**j*x**(2*j)/(3**j*s.factorial(2*j)) for j in range(5))
S=sum((-1)**j*x**(2*j+1)/(3**j*s.factorial(2*j+1)) for j in range(5))
T=C-1+S; Tprime=tr(C-S/3); D=1-C-S/3
A=tr(-R(13,1296)*S**4)
H=tr(1-tr(D*iv(Tprime))-2*s.integrate(A,x))
M=tr((T-1)*iv(3*Tprime**2)); NN=tr(-iv(6*Tprime**2)-(T-1)**2*iv(18*Tprime**4))
P=tr(-A*s.diff(H,x)/3-(H*s.diff(H,x,2)-s.diff(H,x)**2)/6-(2*A*M+NN)/3+D*s.diff(A,x)*iv(Tprime))
print('A',A,'H',H,flush=True)
print('P through 6',s.series(P,x,0,7),flush=True)
Fe=tr(3*s.integrate((P-P.subs(x,-x))/2,x)); print('Fe through 6',s.series(Fe,x,0,7),flush=True)
d3=P.coeff(x,2)/2
print('d3',d3,'expected',R(1,36),flush=True)
Fpart=tr(d3*T**3*H); d4=Fe.coeff(x,4)-Fpart.coeff(x,4)
print('d4',d4,'expected',R(1,144),flush=True)
assert d3==R(1,36)
assert d4==R(1,144)
d5=R(347,6480)-R(19,432)*R(4,3)+R(1,36)*R(4,9)
F5=tr((d3*T**3+d4*T**4+d5*T**5)*H).coeff(x,5)
print('d5,F5',d5,F5)
B3=tr((P+P.subs(x,-x))/2-d3*x*x-R(5,3)*F5*x**4)
print('B3',s.series(B3,x,0,7),flush=True)
assert B3.coeff(x,0)==R(1,9)
assert B3.coeff(x,2)==d3
assert B3.coeff(x,4)==tr(R(1,9)+R(1,36)*S**2+R(13,324)*S**4).coeff(x,4)
b=T+T**3/9+T**4/36+T**5/27+R(43,2160)*T**6+R(289,15120)*T**7
assert tr(b-s.integrate(iv(H),x)).coeff(x,7)==0
assert s.series(b-s.integrate(iv(H),x),x,0,8).removeO().expand()==0
print('PASS')
