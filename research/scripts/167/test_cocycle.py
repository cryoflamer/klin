import sympy as s

# First-order jets in epsilon: multiplication and inversion are exact modulo eps².
def mul(a,b):
    return a[0]*b[0], a[1]*b[0]+a[0]*b[1]
def inv(a):
    b=a[0].inv(); return b,-b*a[1]*b
def prod(*xs):
    z=(s.eye(3),s.zeros(3))
    for x in xs:z=mul(z,x)
    return z
def power(a,n):
    return prod(*([a]*n)) if n>=0 else power(inv(a),-n)
def comm(a,b):return prod(a,b,inv(a),inv(b))
def rg(a,b,d,l,r):
    e=prod(power(a,-l),d)
    ap=prod(inv(d),power(a,l),b,power(a,r),d)
    bp=prod(inv(d),a,d)
    return ap,bp,e

def trans(x):return s.Matrix([[1,0,x],[0,1,0],[0,0,1]])
# Commuting base translations; independent Hamiltonian shear perturbations.
A=(trans(1),s.Matrix([[0,0,0],[1,0,0],[0,0,0]])*trans(1))
B=(trans(-2),s.Matrix([[0,2,0],[0,0,0],[0,0,0]])*trans(-2))
D0=(s.Matrix([[s.Rational(1,3),0,1],[0,s.Rational(1,5),2],[0,0,1]]),s.Matrix([[1,0,2],[0,0,1],[0,0,0]]))
D1=(s.Matrix([[s.Rational(1,4),0,-1],[0,s.Rational(1,7),1],[0,0,1]]),s.Matrix([[0,0,3],[1,0,-2],[0,0,0]]))
C=comm(A,B); assert C[0]==s.eye(3) and C[1]!=s.zeros(3)
a,b,e0=rg(A,B,D0,2,2)
c=comm(a,b);assert c==prod(inv(e0),inv(C),e0)
a,b,e1=rg(a,b,D1,2,2)
E=mul(e0,e1); c2=comm(a,b);assert c2==prod(inv(E),C,E)
assert c2[1]==E[0].inv()*C[1]*E[0]
print('commutator jet',C[1]);print('two-step embedding',E[0]);print('transported jet',c2[1])
# Hamiltonian transformation at conformally symplectic chart.
x,p=s.symbols('x p');r=s.Rational(1,12);t=s.Rational(1,35);L=s.diag(r,t);h=x*x*p+2*x*p+p*p+x
X=lambda H:s.Matrix([s.diff(H,p),-s.diff(H,x)])
sub={x:r*x,p:t*p}
assert s.simplify(L.inv()*X(h).subs(sub,simultaneous=True)-X(h.subs(sub,simultaneous=True)/(r*t)))==s.zeros(2,1)
ha=-x*x/2;hb=p*p
chi=ha+hb.subs(x,x-1)-ha.subs(x,x+2)-hb
assert X(chi)==C[1][:2,:2]*s.Matrix([x,p])+C[1][:2,2]
print('Hamiltonian commutator',s.expand(chi))
print('monomial multipliers',[(i,j,r**i*t**j/(r*t)) for i,j in [(1,0),(0,1),(2,0),(1,1),(0,2),(3,0),(2,1),(1,2),(0,3)]])
print('PASS')
