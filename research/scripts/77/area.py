import sympy as s
q,p,a,b=s.symbols('q p a b',real=True); L=3**(-s.Rational(1,4)); z=s.Matrix([q,p]); k=s.Rational(1,2)
def tr(x,n):
    return s.Add(*(s.simplify(c)*q**i*p**j for (i,j),c in s.Poly(s.expand(x),q,p).terms() if i+j<=n))
def f(x,n):return tr(x+a*x*x+b*x**3,n)
def inv(x,n):return tr(x-a*x*x+(2*a*a-b)*x**3,n)
def jet(n):
    X=inv(L*q,n);Y=p/L;U=tr(k*f(X+Y,n)-L*q,n);F=s.Matrix([U/L,tr(inv(U,n)-X-Y,n)*L]);F=F.applyfunc(lambda x:tr(x,n));G=z
    for j in range(3):G=F.subs({q:G[0],p:G[1]},simultaneous=True).applyfunc(lambda x:tr(x,n))
    return G
G=jet(2);V=G-z;H=s.integrate(V[0],p);H+=s.integrate(-V[1]-s.diff(H,q),q);H=s.simplify(H);assert (s.Matrix([s.diff(H,p),-s.diff(H,q)])-V).applyfunc(s.simplify)==s.zeros(2,1);print('H3',s.factor(H))
G=jet(3).subs(a,0);V=G-z;H=s.integrate(V[0],p);H+=s.integrate(-V[1]-s.diff(H,q),q);H=s.factor(H);assert (s.Matrix([s.diff(H,p),-s.diff(H,q)])-V).applyfunc(s.simplify)==s.zeros(2,1);print('odd H4',H)
k=s.symbols('k',real=True);J=s.Matrix([[k-1,k/L**2],[(k-2)*L**2,k-1]])
assert ((J**3).diff(k).subs(k,s.Rational(1,2))-s.Matrix([[0,-2*s.sqrt(3)],[2*s.sqrt(3),0]])).applyfunc(s.simplify)==s.zeros(2,2)
print('detuning PASS')
