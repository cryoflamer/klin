import sympy as s
q,p=s.symbols('q p', real=True); z=s.Matrix([q,p]); rt=s.sqrt(3)
def tr(expr,n=3):
    P=s.Poly(s.expand(expr),q,p)
    return s.Add(*(s.simplify(c)*q**i*p**j for (i,j),c in P.terms() if i+j<=n))
def hom(expr,n):
    return tr(expr,n)-tr(expr,n-1)
def comp(v,w,n=3):
    return v.applyfunc(lambda e:tr(e.subs({q:w[0],p:w[1]},simultaneous=True),n))
def X(h):return s.Matrix([s.diff(h,p),-s.diff(h,q)])
def ham(v):
    h=s.integrate(v[0],p); h+=s.integrate(-v[1]-s.diff(h,q),q);h=s.expand(h)
    assert (X(h)-v).applyfunc(s.simplify)==s.zeros(2,1)
    return h
for n,c in [(3,-s.Rational(1,2)),(6,s.Rational(1,2))]:
    b=rt/2; R=s.Matrix([[c,b],[-b,c]]); w=(1+c)*q+(1+c)*q*q/2+b*p
    Q=tr(w-w*w/4+w*w*w/8-q); P=tr(-p+(1+c)/(2*b)*(2*(Q-q)+Q*Q-q*q)); F=s.Matrix([Q,P]); assert (F.applyfunc(lambda e:hom(e,1))-R*z).applyfunc(s.simplify)==s.zeros(2,1)
    G=z
    for j in range(n):G=comp(F,G)
    G2=G.applyfunc(lambda e:hom(e,2));G3=G.applyfunc(lambda e:hom(e,3))
    H3=ham(G2);H4=ham((G3-G2.jacobian(z)*G2/2).applyfunc(s.simplify))
    print('n',n,'H3',s.factor(H3),'raw H4',s.factor(H4),flush=True)
    V=F.applyfunc(lambda e:hom(e,2)); Vres=sum((R**(-j-1)*comp(V,R**j*z,2) for j in range(n)),s.zeros(2,1))/n; Vres=(R*Vres).applyfunc(s.simplify)
    ks=s.symbols('k:4');K=sum(ks[i]*q**(3-i)*p**i for i in range(4));eq=(V+R*X(K)-comp(X(K),R*z,2)-Vres).applyfunc(s.expand)
    sol=s.solve([coef for v in eq for coef in s.Poly(v,q,p).coeffs()],ks);K=s.simplify(K.subs(sol));K=K.subs({k:0 for k in ks});print('K',s.factor(K),flush=True)
    HH=s.expand(H4+(s.Matrix([s.diff(H3,q),s.diff(H3,p)]).dot(X(K)))); print('normalized H4',s.factor(HH),flush=True)
    assert s.simplify(HH-HH.coeff(q,4)*(q*q+p*p)**2)==0
    cphys=(1-s.sqrt(5+4*c))/2;alpha=s.acos(cphys)/2;A=1/s.tan(alpha);B=1/s.tan(2*alpha);C=1/(8*s.sin(alpha)**3*s.cos(alpha));u=s.sqrt(A/(4*C+B));L=s.sqrt(1/(4*C*u*b));a=L/u
    print('alpha,u,L,a,lambda,beta',*[s.N(i,16) for i in (alpha*180/s.pi,u,L,a,-H3.coeff(q,3)*a,HH.coeff(q,4)*a*a)],flush=True)
