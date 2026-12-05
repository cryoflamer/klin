import sympy as s
z,w=s.symbols('z w')
I=s.I
for K in [s.Rational(1,4),s.Rational(3,4),s.Rational(5,4),s.Rational(7,4)]:
    for aa,bb in [(s.Rational(1,2),0),(0,-s.Rational(1,6)),(-s.Rational(1,2),s.Rational(1,3)),(s.Rational(2,3),s.Rational(1,7))]:
        C=K-1; S=s.sqrt(1-C*C); l=s.sqrt(2/S); lam=C+I*S
        x=(z+w)/2; y=(z-w)/(2*I); q=l*x; p=y/l+K*q/2
        def trunc(P,n):
            return s.Poly(s.expand(P),z,w).terms()
        def hom(P,n):
            return s.Add(*(v*z**i*w**j for (i,j),v in trunc(P,n) if i+j==n))
        p1=K*(q+aa*q*q+bb*q**3)-p
        q1=2*(p1-aa*p1**2+(2*aa**2-bb)*p1**3)-q
        q1=sum(hom(q1,j) for j in [1,2,3]); p1=s.expand(p1)
        Z=q1/l+I*l*(p1-K*q1/2)
        F2=hom(Z,2); F3=hom(Z,3)
        H2=s.Add(*(s.simplify(v/(lam**i*s.conjugate(lam)**j-lam))*z**i*w**j for (i,j),v in s.Poly(F2,z,w).terms()))
        H2bar=s.conjugate(H2).subs({s.conjugate(z):w,s.conjugate(w):z},simultaneous=True)
        R=s.Poly(s.expand(F3+s.diff(F2,z)*H2+s.diff(F2,w)*H2bar),z,w).coeff_monomial(z*z*w)
        got=s.simplify(2*R/(I*lam)); exp=2*aa**2*K/(2*K-1)-3*bb/2
        assert s.simplify(got-exp)==0,(K,aa,bb,got,exp)
        print(K,aa,bb,got)
