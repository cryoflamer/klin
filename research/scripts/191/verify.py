import sympy as s
import mpmath as mp
import json,sys
# Symbolic linear detuning in normalized (du,dP/u).
t=s.symbols('t',positive=True); b1,b2,c,e=s.symbols('b1 b2 c e')
M=lambda b,c,sg:s.Matrix([[1+b/(2*c),-sg/(4*c)],[sg*(4*c-(2*b+4*c)**2/(4*c)),1+b/(2*c)]])
L=M(b2,e,-1)*M(b1,c,1); gold={b1:-t,b2:t,c:t/2,e:-t/2};T=s.Matrix([[s.Rational(1,2),s.Rational(1,2)],[-t,t]])
assert L.subs(gold).applyfunc(s.simplify)==-s.eye(2)
for z,mat in zip([b1,b2,c,e],[s.Matrix([[0,2/t],[-2/t,0]]),s.Matrix([[0,-2/t],[2/t,0]]),s.Matrix([[0,8/t],[0,0]]),s.Matrix([[0,0],[8/t,0]])]):
 assert (-2*T.inv()*L.diff(z).subs(gold)*T).applyfunc(s.simplify)==mat
r,w,mu,nu=s.symbols('r w mu nu');H=t*(mu*r*r+nu*w*w)+r*r*w*w/2
assert s.expand(s.diff(H,w)/t**2-(2*nu*w/t+r*r*w/t**2))==0
assert s.expand(-s.diff(H,r)/t**2-(-2*mu*r/t-r*w*w/t**2))==0
print('linear detuning and canonical Hamiltonian: PASS')
# Independent direct physical map with exact square root, using a canonical chart translated to the actual central state.
mp.mp.dps=70
t=mp.sqrt((mp.sqrt(5)-1)/2); alpha0=mp.acos(-t*t)/2; beta0=mp.pi-alpha0

def pars(alpha,beta):
 A=[mp.cot(alpha),mp.cot(beta)]; B=[mp.cot(2*alpha),mp.cot(2*beta)]; C=[1/(8*mp.sin(i)**3*mp.cos(i)) for i in [alpha,beta]];return A,B,C

def mus(alpha,beta):
 A,B,C=pars(alpha,beta);return B[0]-B[1]-4*C[1],B[0]-B[1]+4*C[0]

def setup(lam,a,b):
 mu,nu=-lam**2*a,-lam**2*b
 alpha,beta=mp.findroot(lambda aa,bb:tuple(x-y for x,y in zip(mus(aa,bb),(mu,nu))),(alpha0,beta0),tol=mp.mpf('1e-65'))
 A,B,C=pars(alpha,beta);u=mp.sqrt((A[0]-A[1])/(B[0]-B[1]+4*(C[0]-C[1])));P=-A[0]+(B[0]+4*C[0])*u*u
 r0=lam*mp.sqrt(2*t*b);w0=lam*mp.sqrt(2*t*a)
 def inv(R,W):
  p=r0*R/(2*t);q=w0*W/(2*t);rad=mp.sqrt(1+2*p); U=t*(rad+q); V=t*(U*U+t*t-2*t*t*rad*rad);return u+U-t,P+V
 def chart(U,V):
  U=U-u+t;V=V-P;rad=mp.sqrt((U*U+t*t-V/t)/(2*t*t));p=(rad*rad-1)/2;q=U/t-rad;return mp.matrix([2*t*p/r0,2*t*q/w0])
 def G(R,W):
  U,V=inv(R,W)
  for j in [0,1,0,1]:
   z=V+A[j]-B[j]*U*U; X=U+(-1 if j==0 else 1)*mp.sqrt(z/C[j]);V=z-A[j]+B[j]*X*X;U=X
  return chart(U,V)
 return alpha,beta,G
rows=[]
for a,b in [(mp.mpf(1),mp.mpf(1)),(mp.mpf(1),mp.mpf(2))]:
 for lam in map(mp.mpf,['.01','.003','.001','.0003']):
  alpha,beta,G=setup(lam,a,b);dt=lam**2*mp.sqrt(a*b)/t
  samples=[]
  for R,W in [(mp.mpf('.25'),mp.mpf('.4')),(mp.mpf('.8'),mp.mpf('-.7')),(mp.mpf('1.2'),mp.mpf('.3'))]:
   z=G(R,W);got=(z-mp.matrix([R,W]))/dt;want=mp.matrix([2*W*(R*R-1),-2*R*(W*W-1)]);err=max(abs(x-y) for x,y in zip(got,want));samples.append({'R':str(R),'W':str(W),'scaled_displacement':[mp.nstr(x,60) for x in got],'expected':[mp.nstr(x,60) for x in want],'error':mp.nstr(err,60)})
  mx=max(mp.mpf(x['error']) for x in samples);print('a,b,lambda,max scaled field error',a,b,lam,mp.nstr(mx,12));rows.append({'a':str(a),'b':str(b),'lambda':str(lam),'angles':[mp.nstr(x,60) for x in [alpha,beta]],'samples':samples})
# coefficient and periods: h=e (negative of leading scaled Hamiltonian)
print('area coefficient',mp.nstr(8*t**3,30),'action coefficient',mp.nstr(4*t**3/mp.pi,30),'normalized area coefficient',mp.nstr(2/t,30))
for E in map(mp.mpf,['.1','.5','.9','.99']):
 T=2*mp.ellipk(E);area=4*mp.quad(lambda x:mp.sqrt((E-x*x)/(1-x*x)),[0,mp.sqrt(E)]);print('energy,period,area',E,mp.nstr(T,14),mp.nstr(area.real,14))
print(sys.version.split()[0],s.__version__,mp.__version__)
open('results.json','w').write(json.dumps(rows,indent=2)+'\n')
