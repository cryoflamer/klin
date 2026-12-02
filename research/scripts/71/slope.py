import sympy as s
q,p,e,f=s.symbols('q p e f',real=True)
z=s.Matrix([q,p]); c=s.Rational(1,2); b=s.sqrt(3)/2
R=s.Matrix([[c,b],[-b,c]])
D=s.Matrix([[e,f],[2*c*e/b-(c*c-1)*f/b**2,e]])
v1=c*q+b*p;dv1=e*q+f*p
v2=(1+c)*q*q/2-(v1+q)**2/4
dv2=e*q*q/2-(v1+q)*dv1/2
k=(1+c)/(2*b);dk=e/(2*b)-k*f/b
V=s.Matrix([v2,k*(2*v2+v1*v1-q*q)])
DV=s.Matrix([dv2,dk*(2*v2+v1*v1-q*q)+k*(2*dv2+2*v1*dv1)])
sub=lambda F,z1:F.subs({q:z1[0],p:z1[1]},simultaneous=True)
simp=lambda M:M.applyfunc(lambda v:s.expand(v).simplify())
L=s.eye(2); DL=s.zeros(2); W=s.zeros(2,1);DW=s.zeros(2,1)
for j in range(6):
    sig=(-1)**j
    DW=simp(R*DW+sig*D*W+sig*sub(DV,L*z)+sub(V.jacobian(z),L*z)*DL*z)
    W=simp(R*W+sub(V,L*z)); DL=simp(R*DL+sig*D*L); L=simp(R*L)
print('L',L,'DL',DL,'W',W,'DW',DW)
H=s.integrate(DW[0],p); H+=s.integrate(-DW[1]-s.diff(H,q),q);print('H=',s.factor(H)); assert simp(s.Matrix([s.diff(H,p),-s.diff(H,q)])-DW)==s.zeros(2,1)
