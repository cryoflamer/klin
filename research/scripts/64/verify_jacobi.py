import sympy as s
T,a,m,W0=s.symbols('T a m W0', positive=True)
x,y,b=s.symbols('x y b', real=True)
y=s.Symbol('y', real=True)
f=T**a
K=s.simplify(-s.diff(f,T,2)/f)
assert s.simplify(K-a*(1-a)/T**2)==0
W=1-y
Kj=-s.diff(s.log(W),y,2)/(2*W)
Tj=s.Rational(2,3)*W**s.Rational(3,2)
assert s.simplify(Kj-K.subs({a:s.Rational(1,3),T:Tj}))==0
X=s.symbols('X',real=True)
yT=1-(s.Rational(3,2)*T)**s.Rational(2,3)
xX=(s.Rational(2,3))**s.Rational(1,3)*X
assert s.simplify((1-yT)*s.diff(yT,T)**2-1)==0
assert s.simplify((1-yT)*s.diff(xX,X)**2-T**s.Rational(2,3))==0
Tv=s.Rational(2,3)*(1-b)**s.Rational(3,2)
# Algebraic boundary check using positive depth at the vertex.
w=s.symbols('w',positive=True)
Tv=s.Rational(2,3)*w**s.Rational(3,2)
for sign in (-1,1):
    Xwall=sign*s.Rational(3,2)/m*(Tv**s.Rational(2,3)-T**s.Rational(2,3))
    assert s.simplify(yT-(1-w+sign*m*xX.subs(X,Xwall)))==0
z=s.symbols('z', positive=True); beta=s.symbols('beta',real=True)
Tz=s.sqrt(W0)*z**(1+beta/2)/(1+beta/2)
assert s.simplify(s.diff(Tz,z)**2-W0*z**beta)==0
# general 2D conformal factor: sqrt(det(g))=W, inverse g=W^-1 Id
wxy=s.Function('W')(x,y);psi=s.Function('psi')(x,y)
LB=s.simplify(sum(s.diff(wxy*(1/wxy)*s.diff(psi,q),q) for q in (x,y))/wxy)
assert s.simplify(LB-(s.diff(psi,x,2)+s.diff(psi,y,2))/wxy)==0
alpha=s.symbols('alpha',real=True)
shift=s.trigsimp(-s.tan(alpha)/s.sin(2*alpha))
assert s.simplify(s.expand_trig(shift).rewrite(s.sin)+1/(2*s.cos(alpha)**2))==0
print('SymPy',s.__version__,'K=',K,'K_J=',Kj,'delta_tau0=',shift,'LB=',LB)
print('PASS: curvature, metric, boundary, power scaling, conformal Laplacian, shift')
p,u=s.symbols('p u',positive=True)
J=(u*u-p*p)**s.Rational(3,2)
assert s.simplify(s.diff(J,u)-3*u*s.sqrt(u*u-p*p))==0
assert s.simplify(s.diff(J,p)+3*p*s.sqrt(u*u-p*p))==0
# Differentiate the horizontal displacement along a monotone T leg (T=u**3).
DX=3*p*s.sqrt(u*u-p*p)
assert s.simplify(s.diff(DX,u)/(3*u*u)-p/(u*s.sqrt(u*u-p*p)))==0
print('PASS: gravity geodesic reduced action and horizontal displacement')
