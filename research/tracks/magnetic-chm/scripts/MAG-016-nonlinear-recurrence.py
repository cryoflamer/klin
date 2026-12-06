import sympy as s
u,x,h=s.symbols('u x h',real=True)
C,S=s.symbols('C S',real=True)
B=s.symbols('B',positive=True)
# R=D=rho=1, h^2=3/4, B^2=(1-u)(1+u/3)
V=(1-u)*(C-1)+B*S
Vx=B*C-(1-u)*S/3
L2=s.Rational(3,4)-(u+V)/2-(u-V)**2/4
expr=s.expand(L2-s.Rational(3,4)*Vx**2)
expr=s.rem(expr,s.Poly(S*S-3+3*C*C,S),S).as_expr()
expr=s.rem(expr,s.Poly(B*B-(1-u)*(1+u/3),B),B).as_expr()
assert s.expand(expr)==0
print('physical angle Jacobian L/h=V_x: PASS')
for n in range(2,12):
 A=[s.Function('A'+str(i))(x) for i in range(2,n+2)]; A=[0,1]+A
 D=[s.Function('D'+str(i))(x) for i in range(n+1)]
 q=sum(u**i*A[i] for i in range(1,n+2));r=sum(u**j*D[j] for j in range(n+1))
 det=s.expand(s.diff(q,u)*s.diff(r,x)-s.diff(q,x)*s.diff(r,u)).coeff(u,n)
 target=(n+1)*A[n+1]*s.diff(D[0],x)+s.diff(D[n],x)+sum(i*A[i]*s.diff(D[n+1-i],x)-(n+1-i)*s.diff(A[i],x)*D[n+1-i] for i in range(2,n+1))
 assert s.expand(det-target)==0
print('actual determinant convolution n=2..11: PASS')
# verify near resonant slope in even A_(k+2) response (MAG-014)
K,m=s.symbols('K m',positive=True,integer=True)
# H'(0)=1/3,M(0)=-1/3,D/B=-x/3+...
lead=s.factor((s.Rational(1,3)/K-s.Rational(1,6))*m+m*(m-1)/(3*K))
assert s.simplify(lead-m*(m/(3*K)-s.Rational(1,6)))==0
print('near resonance leading coefficient:',s.factor(lead.subs(m,K+2)))
for k in [2,4,10,50,100,1000]:
 K0=k+1;m0=K0+2
 print('k',k,'coefficient',lead.subs({K:K0,m:m0}))
# check bounds for multiplier ratios on finite sample, analytic proof in note
for K0 in range(3,202,2):
 for m0 in range(3,602,2):
  if m0==K0:continue
  assert 2<=abs(m0-K0)
  assert 3*(m0-1)<=2*K0*abs(m0-K0)
print('multiplier inequalities finite control: PASS')
