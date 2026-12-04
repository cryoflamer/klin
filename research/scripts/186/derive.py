import sympy as s
from sympy.polys.rings import ring
from sympy import QQ
T=s.symbols('t'); K=QQ.frac_field(T); R,x,y=ring('x,y',K)
t=K.from_sympy(T); D=3*t/(1-4*t); R2=D+t

def tr(p):return R.from_dict({m:c for m,c in p.items() if sum(m)<=3})
def sn(p):return tr(p-p**3/6)
def arc(p):return tr(p+p**3/6)
X,Y=x,y
for i in range(6):
 b=tr(Y-D*sn(X)/2);X=tr(X+(-2 if i%2==0 else 2)*arc(b/(1 if i%2==0 else R2)));Y=tr(b-D*sn(X)/2)
U,V=X-x,Y-y
assert all(sum(m)==3 for p in [U,V] for m in p)
xx,yy=s.symbols('x y'); u,v=U.as_expr(),V.as_expr(); print('D=',K.to_sympy(D),'R2=',K.to_sympy(R2)); print('y^3=',s.factor(u.coeff(yy,3)))
H=s.integrate(u,yy);H+=s.integrate(-v-s.diff(H,xx),xx);H=s.Poly(H,xx,yy);assert s.cancel(s.diff(H.as_expr(),yy)-u)==0 and s.cancel(s.diff(H.as_expr(),xx)+v)==0
# invariant quadratic from L: L12 y²+(L11-L22)xy-L21 x², sign as appropriate
M=lambda h:s.Matrix([[1-h*K.to_sympy(D)/2,h],[-K.to_sympy(D)+h*K.to_sympy(D)**2/4,1-h*K.to_sympy(D)/2]])
L=(M(2/K.to_sympy(R2))*M(-2)).applyfunc(s.factor); print('L=',L);assert (L**3-s.eye(2)).applyfunc(s.cancel)==s.zeros(2)
B=s.factor(L[0,1]*yy**2+(L[0,0]-L[1,1])*xx*yy-L[1,0]*xx**2); print('B=',B); print('det B=',s.factor(-L[1,0]*L[0,1]-(L[0,0]-L[1,1])**2/4)); coeff=s.factor(H.coeff_monomial(yy**4)/L[0,1]**2); print('H4 / B²=',coeff); assert s.cancel(H.as_expr()-coeff*B**2)==0
print('equal root factor=',s.factor(coeff));print('R2=2 y³=',s.simplify(u.coeff(yy,3).subs(T,(3-s.sqrt(7))/2)))
t0=1-s.sqrt(3)/2;dr=s.diff(K.to_sympy(R2),T); cprime=s.simplify((s.diff(coeff,T)/dr).subs(T,t0)); print('d coeff/d R2=',cprime, s.N(cprime)); print('H4 normalized derivative=',s.simplify(cprime*3/4))
print('sympy',s.__version__)
