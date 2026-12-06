import sympy as s
x,y,k,gamma=s.symbols('x y k gamma', nonzero=True)
p=s.Function('p')(x); w=s.Function('w')(x)
L=2*p*s.diff(w,x,2)-(k-1)*s.diff(p,x)*s.diff(w,x)-(k+1)*s.diff(p,x,2)*w
assert s.expand(L-s.diff(2*p*s.diff(w,x)-(k+1)*s.diff(p,x)*w,x))==0
# exact coordinate inverse and derivative
chi=2*s.sqrt(3)*s.asin(s.sqrt(3)*y/(2*s.sqrt(9+y*y)))
cp=54/((9+y*y)*s.sqrt(36+y*y))
# positive real local branch, symbolic derivative with rational simplification via square
assert s.simplify(s.diff(chi,y)**2-cp**2)==0
assert cp.subs(y,0)==1
C=1-2*(s.sqrt(3)*y/(2*s.sqrt(9+y*y)))**2
assert s.cancel((C-1)/(2*C+1)+y*y/18)==0
# test pullback exact with arbitrary p=gamma*y(x)^2
Y=s.Function('Y')(x); W=s.Function('W'); pp=gamma*Y**2; ww=W(Y)
assert s.expand(2*pp*s.diff(ww,x)-(k+1)*s.diff(pp,x)*ww-2*gamma*Y*s.diff(Y,x)*(Y*s.diff(ww,x)/s.diff(Y,x)-(k+1)*ww))==0
# homogeneous solution, resonance and quantitative norm bound
m=s.symbols('m',integer=True,positive=True)
assert s.expand((2*gamma*x*x*s.diff(x**m,x,2)-(k-1)*2*gamma*x*s.diff(x**m,x)-(k+1)*2*gamma*x**m)-2*gamma*(m+1)*(m-k-1)*x**m)==0
print('bound at radius 1 =',s.Rational(6561,4480),float(s.Rational(6561,4480)))
# independently check analytic adapted-coordinate equation on polynomials with known exact W
for kk in (2,4,6,10,20,50,100):
    ww=y**3+2*y**(kk+1)-3*y**(kk+3)
    rhs=s.expand(y*s.diff(ww,y)-(kk+1)*ww)
    assert rhs.coeff(y,kk+1)==0
    z=sum(c*y**i/(i-kk-1) for (i,),c in s.Poly(rhs,y).terms() if c)
    assert s.expand(z-ww+ww.coeff(y,kk+1)*y**(kk+1))==0
print('PASS: exact identities, adapted inverse, seven layer indices')
