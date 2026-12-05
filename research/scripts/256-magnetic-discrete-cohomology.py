import sympy as s
x,y,t,z=s.symbols('x y t z'); I=s.I
H=x*x*y*y*(x*x+y*y)/8
A=x**3*y**5-x**5*y**3
L=lambda p:s.expand(s.diff(H,y)*s.diff(p,x)-s.diff(H,x)*s.diff(p,y))
assert s.simplify(s.diff(H,y).subs(x,I*y)-I*(-s.diff(H,x)).subs(x,I*y))==0
assert (-s.diff(H,x)).subs(x,I*y).expand()==I*y**5/4
assert A.subs(x,I*y)==-2*I*y**8
assert s.expand(L(A)).subs({x:y,y:x},simultaneous=True)==L(A)
assert L(A).subs(y,-y)==L(A)
assert L(A).subs(x,I*y).expand()==4*y**12
for k in range(9):
    p=-2*I*y**8
    for _ in range(k):p=s.expand(I*y**5/4*s.diff(p,y))
    assert p==-2*I**(k+1)*s.factorial(k+1)*y**(8+4*k)
N=16
B=s.series(z/(2*s.sinh(z/2)),z,0,N+1).removeO()
assert s.series(B*2*s.sinh(z/2)-z,z,0,N+2).removeO()==0
for j in range(1,N//2+1):
    assert B.coeff(z,2*j)==(s.Rational(2)**(1-2*j)-1)*s.bernoulli(2*j)/s.factorial(2*j)
# Exact finite substitution into centered one-dimensional equation.
p=sum(B.coeff(z,k)*(-2*I**(k+1))*s.factorial(k+1)*t**(8+4*k) for k in range(N+1))
for k in range(1,N+2):
    n=8+4*k
    val=0
    for l in range(min(N,k-1)+1):
        m=k-l
        val+=p.coeff(t,8+4*l)*s.rf(2+l,m)/s.factorial(m)*(I/2)**m*(1-(-1)**m)
    assert s.simplify(val-(4 if n==12 else 0))==0,(n,val)
S=4*(s.cos(x)-1)**2/(3*s.cos(x)**2-1)
sigma=s.series(S/x**4,x,0,8).removeO().expand()
assert sigma.coeff(x,0)==s.Rational(1,2)
W2=s.series(sigma**(-2),x,0,5).removeO(); W3=s.series(sigma**(-s.Rational(5,2)),x,0,5).removeO()
assert W2==4-s.Rational(32,3)*x*x+s.Rational(277,30)*x**4
assert s.expand(W3-4*s.sqrt(2)+40*s.sqrt(2)*x*x/3-1151*s.sqrt(2)*x**4/72)==0
for k in range(2,4):
    a=x*x+2*x**3-3*x**(2*k)+x**(2*k+1)
    g=s.series(S*s.diff(a,x)-s.Rational(k,2)*s.diff(S,x)*a,x,0,2*k+4).removeO()
    W=s.series(sigma**(-s.Rational(k,2)-1),x,0,2*k-1).removeO()
    assert s.expand(g*W).coeff(x,2*k+3)==0
print('SymPy',s.__version__,'symbolic checks passed')
print('sigma:',sigma,'W2:',W2,'W3:',W3)
print('j degree abs coefficient root')
for j in (1,2,4,8,16,32,64,128,256):
    c=abs(2*(s.Rational(2)**(1-2*j)-1)*s.bernoulli(2*j)*(2*j+1))
    print(j,8+8*j,s.N(c,7),s.N(c**s.Rational(1,8+8*j),9))
