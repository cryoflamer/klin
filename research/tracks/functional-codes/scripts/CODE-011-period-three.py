import sympy as s
import mpmath as m
A,B,C,k=s.symbols('A B C k',nonzero=True)
def M(u,v):return s.Matrix([[2*k*u/v-1,-2/v],[k*u,-1]])
T=s.factor(s.trace(M(A,A)*M(B,C)*M(A,C))-2)
H=s.Matrix([[(A+C)/2-k*A,C/2,A/2],[C/2,C-k*B,C/2],[A/2,C/2,(A+C)/2-k*A]])
expr=2*(2*A*k-C)*(2*A*B*k**2-2*A*B*k-2*A*C*k+2*A*C-B*C*k)/(A*C**2)
assert s.simplify(T-expr)==0
assert s.simplify(T+8*H.det()/(A*C**2))==0
D=k*(4*k-3)**2-2
w=(k-2)/D
r=(3-4*k)/(4*k-1)
a2=(4*k-1)**2*w;b2=(3-4*k)**2*w;c2=w
assert s.simplify(c2-1-(k-1)*(a2-1))==0
assert s.simplify(k*(b2-1)-2*(k-1)*(a2-1))==0
formula=-2*(2*k-1)**2*(4*k+1)*D/(4*k-1)
assert s.simplify(T.subs({B:r*A,C:A/(4*k-1)})-formula)==0
print('SymPy',s.__version__,'symbolic identities PASS')
print('trace at k=17/25:',s.factor((2+formula).subs(k,s.Rational(17,25))))
print('mpmath',m.__version__)
# Rigorous interval check of physical periodic orbit only, not homoclinic tails.
iv=m.iv;iv.dps=50;m.mp.dps=70;I=iv.mpf
lo=lambda x:m.mpf(x._mpi_[0]);hi=lambda x:m.mpf(x._mpi_[1])
def audit(K,q,p):
 c=(1-iv.sqrt(1+4*K))/2;ca=iv.sqrt((1+c)/2);sa=iv.sqrt((1-c)/2);ds=2/(2-c)
 r=iv.sqrt(1+2*p);Y=q-r+1;d=ds*r*r;vt=-iv.sqrt(ds)*Y*sa/ca;h=1-(d+vt*vt)/2
 vx=vt*ca-iv.sqrt(d)*sa;vy=vt*sa+iv.sqrt(d)*ca;b=sa*vx+ca*vy
 T=(b+iv.sqrt(b*b+4*ca*ca*h))/ca;T1=2*iv.sqrt(d)/ca
 return min(lo(h),lo(-vx),lo(T),lo(T1-T),lo(-sa*vx-ca*(vy-T)))
# rational closed subintervals, outward rounded by interval division
minimum=m.inf
for j in range(5100,7400):
 K=I([j,j+1])/10000
 w=iv.sqrt((K-2)/(K*(4*K-3)**2-2));a=(4*K-1)*w-1;b=(3-4*K)*w-1
 f=lambda x:x+x*x/2
 pm=(w*w-1)/2
 for q,p in [(a,f(a)),(b,pm),(a,pm)]:
  margin=audit(K,q,p);assert margin>0,(j,margin);minimum=min(minimum,margin)
print('physical period-three boxes',2300*3,'k=[0.51,0.74]','minimum',m.nstr(minimum,15))
