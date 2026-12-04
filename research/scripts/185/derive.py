import sympy as sp
from sympy.polys.rings import ring
from sympy import QQ

def calc(R2,root,D0,N=5):
    R,x,y,d=ring('x,y,d',QQ.algebraic_field(root)); D=R.ground_new(R.domain.from_sympy(D0))+d
    def tr(p):return R.from_dict({m:c for m,c in p.items() if m[0]+m[1]+4*m[2]<=N})
    def sn(p):return tr(p-tr(p**3)/6+tr(p**5)/120)
    def asin(p):return tr(p+tr(p**3)/6+tr(p**5)*3/40)
    def step(X,Y,i):
        b=tr(Y-D*sn(X)/2); X=tr(X+(-1 if i%2==0 else 1)*2*asin(b/(1 if i%2==0 else R2)));return X,tr(b-D*sn(X)/2)
    X,Y=x,y
    for i in range(6):X,Y=step(X,Y,i)
    U,V=X-x,Y-y
    xx,yy,dd=sp.symbols('x y d')
    def part(p,n):return R.from_dict({m:c for m,c in p.items() if sum(m)==n and m[2]==0}).as_expr()
    print('R2',R2,'D0',D0,'cubic',part(U,3),part(V,3))
    if R2!=1:return
    assert part(U,3)==part(V,3)==0
    # exact symmetry shooting: z in Fix J1, after two full returns w in Fix J2
    X,Y=x,tr((1+D/2)*sn(x))
    for i in range(4): X,Y=step(X,Y,i)
    # J2 condition: asin((wy+D/2 sin wx))=wx => wy+(D/2-1) sin wx=0
    E=tr(Y+(D/2-1)*sn(X)); print('symmetry equation',E.as_expr());
    a=sp.Symbol('a'); c=sp.Symbol('c'); e=sp.expand(E.as_expr().subs({xx:a,dd:c*a**4})); c4=sp.solve(e.coeff(a,5),c)[0];print('d4=',c4,sp.N(c4,18));assert sp.simplify(c4-(sp.Rational(9,32)+21*root/128))==0
    # Hamiltonian of quintic with convention X_H=(H_y,-H_x)
    u5,v5=part(U,5),part(V,5); H=sp.integrate(u5,yy); H+=sp.integrate(-v5-sp.diff(H,xx),xx);H=sp.expand(H);assert sp.expand(sp.diff(H,yy)-u5)==0 and sp.expand(-sp.diff(H,xx)-v5)==0
    print('H6=',sp.factor(H,extension=root))
    J=sp.Matrix([U.as_expr(),V.as_expr()]).jacobian([xx,yy]);J4=J.subs({xx:1,yy:1+root/4,dd:c4}).applyfunc(sp.simplify);print('J4=',J4);det=sp.simplify(J4.det());print('det J4=',det,sp.N(det,18));assert sp.simplify(det-(sp.Rational(70713,256)+5103*root/32))==0
    # linear map and positive invariant quadratic
    g=-D0/2
    M=lambda h:sp.Matrix([[1+h*g,h],[2*g+h*g*g,1+h*g]])
    L=sp.simplify(M(2)*M(-2));print('L=',L); assert sp.simplify(L**3)==sp.eye(2)
    # invariant metric via average
    B=sp.simplify(sum([ (L**i).T*L**i for i in range(3)],sp.zeros(2))); print('metric',B)
    # determinant identity det(J-I)=2-tr J for det J=1
calc(1,sp.sqrt(3),sp.sqrt(3)/2)
calc(2,sp.sqrt(7),(1+sp.sqrt(7))/2)
# Normal form in canonical coordinates Q=x/2, P=2y-x.
Q,P=sp.symbols('Q P');x,y=sp.symbols('x y');rt=sp.sqrt(3)
# Recover H6 directly from the printed exact coefficients of the independently calculated jet.
H=-rt*(1257*x**6-13752*x**5*y+62640*x**4*y**2-148224*x**3*y**3+191232*x**2*y**4-129024*x*y**5+36864*y**6)/8192
Hn=sp.expand(H.subs({x:2*Q,y:Q+P/2},simultaneous=True))
assert sp.expand(Hn-3*rt/128*(6*Q**5*P-20*Q**3*P**3+6*Q*P**5-3*(Q**2+P**2)**3))==0
print('H6 normalized:',Hn)
